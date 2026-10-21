"""Refine the global label-to-CT fit of 18_du_register.py one leg part at a time: each leg is
split into thigh (hip bone, femur, patella), shank (tibia, fibula) and foot (talus and the
bones below), and each part gets its own rigid correction (rotation + translation) on top of
the global fit. A single transform cannot fit the whole leg: the two subjects lie in a
different posture on the CT and in the cryosection volume, and the knee and ankle bend.

Parts are separated by planes of label z at the knee and the ankle, each midway between the
distal end of the upper bones and the proximal end of the lower ones (femur / tibia; tibia
and fibula / talus), from the segment extents; transforms of neighbouring parts are blended
linearly over 20 mm of z across each plane, and the two legs over 40 mm across the midline
as in 18. Each part is fitted on the points that belong to it (weight > 0.5) inside the
bounding box of its bones + 20 mm. Two scores (option score=):
  label  NCC of a bone indicator (1 in bone labels, 0 in the other labels) with CT clipped
         to [-200, 800], at up to 60 000 + 60 000 points; Powell, first on CT smoothed by
         2 voxels, then unsmoothed (as 18);
  mi     Mattes mutual information of the cryosection scan with the CT, as in
         23_du_register_mi.py (option grid=, default 2 mm), with the fixed mask limited to the part.
Corrections are bounded to +-15 mm and +-10 degrees (label score).

Output: <out>/<SUBJ>_msk_to_ct_parts_<score>.json: F, the global A and t, and per leg the
joint planes and, per part, A and t (ct_mm = A @ (F * label_mm) + t); msk_transform.py
evaluates it."""
import csv
import json
import re
import sys
import time
from pathlib import Path

import nibabel as nib
import nrrd
import numpy as np
import SimpleITK as sitk
from scipy import ndimage, optimize
from scipy.linalg import polar
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(Path(__file__).parent))
from msk_transform import PARTS, affine, leg_weight, part_weights

du, hfdir, msk, outdir = (Path(a) for a in sys.argv[1:5])
opts = dict(a.split("=", 1) for a in sys.argv[5:] if "=" in a)      # score= grid= iters=
ONLY = [a for a in sys.argv[5:] if "=" not in a]
SCORE = opts.get("score", "label")
GRID = float(opts.get("grid", 2.0))
ITERS = int(opts.get("iters", 200))
JOINT_BAND, MID_BAND, MARGIN = 20.0, 40.0, 20.0    # mm
NPTS = 60000                                       # bone and other points per part, each
BONES_OF = {"thigh": ["HIP", "FEMUR", "PATELLA"], "shank": ["TIBIA", "FIBULA"],
            "foot": ["TALUS", "CALCANEUS", "NAVICULAR", "CUBOID", "MEDIAL_CUNEIFORM", "INTERMEDIATE_CUNEIFORM",
                     "LATERAL_CUNEIFORM", "FOREFOOT_BONES"]}
labels = list(csv.DictReader(open(msk / "msk_labels.csv")))
BONE = np.array([int(r["label"]) for r in labels if r["tissue"] == "BONE"])
SLICER = "Original Segmentation Masks and Aligned Scans-Slicer"
SUBJECTS = {"VHP-F": ("02_Female", du / "F" / SLICER / "Combined" / "VHF_combined_Full_VHF_Scan.nrrd"),
            "VHP-M": ("01_Male", du / "M" / SLICER / "Full" / "VHM_Full_FULL_VHM_Scan.nrrd")}
rng = np.random.default_rng(0)


def ncc(a, b):
    a = a - a.mean(); b = b - b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))


def binned(a, spacing, grid):
    """As in 23: block-average to about `grid` mm; array, new spacing, offset of bin 0's centre."""
    b = [max(1, int(round(grid / v))) for v in spacing]
    n = [s // k for s, k in zip(a.shape, b)]
    out = a[:n[0] * b[0], :n[1] * b[1], :n[2] * b[2]].reshape(n[0], b[0], n[1], b[1], n[2], b[2]) \
        .mean((1, 3, 5), dtype=np.float32)
    return out, np.array(b) * spacing, (np.array(b) - 1) / 2 * spacing


def image(a, spacing, origin, flip=(1, 1, 1)):
    im = sitk.GetImageFromArray(np.ascontiguousarray(a.transpose(2, 1, 0)))
    im.SetSpacing([float(v) for v in spacing]); im.SetOrigin([float(v) for v in origin])
    im.SetDirection(np.diag(np.asarray(flip, float)).ravel().tolist())
    return im


def read_ct(im, k0=None, k1=None):
    a = np.asarray(im.dataobj if k0 is None else im.dataobj[k0[0]:k1[0] + 1, k0[1]:k1[1] + 1, k0[2]:k1[2] + 1])
    return (a.view(np.int16) if a.max() > 32767 else a).astype(np.float32) - 1024


for tag, (hfname, scan_path) in SUBJECTS.items():
    if ONLY and tag not in ONLY:
        continue
    t_start = time.time()
    g = json.load(open(msk / f"{tag}_msk_to_ct_global.json"))
    F = np.array(g["F"])
    A0, t0 = affine(g)
    p = np.array(g["p"])
    Rot, S = Rotation.from_euler("xyz", p[3:6], degrees=True).as_matrix(), np.exp(p[6:9])

    lab, h = nrrd.read(str(msk / f"{tag}_msk_native.seg.nrrd"))
    sp = np.diag(np.asarray(h["space directions"], float)[-3:])
    ext = {h[k]: np.array([int(v) for v in h[k.replace("Name", "Extent")].split()]).reshape(3, 2)
           for k in h if re.fullmatch(r"Segment\d+_Name", k)}
    im = nib.load(hfdir / f"{hfname}.nii.gz")
    sp_ct = np.abs(np.diag(im.affine)[:3])
    if SCORE == "label":
        ctc = np.clip(read_ct(im), -200, 800)
    else:
        scan, sh = nrrd.read(str(scan_path))
        lo = (np.asarray(h["space origin"], float) - np.asarray(sh["space origin"], float)) / sp
        assert np.allclose(lo, np.rint(lo), atol=1e-3)
        lo = np.rint(lo).astype(int)
    print(f"{tag}: read ({time.time() - t_start:.0f} s)", flush=True)

    def glob(x):
        return (A0 @ (F * x).T).T + t0

    centre = {k: glob((v.mean(1) * sp)[None])[0] for k, v in ext.items()}
    tr = dict(model="ct_mm = sum over legs and parts of w_leg * w_part * (A_part @ (F * label_mm) + t_part); "
                    "label_mm = native index * spacing; ct_mm = CT/Image index * spacing; w_leg from the CT x of "
                    "the global fit (A, t) as in 18; w_part from label z, see msk_transform.part_weights",
              F=F.tolist(), A=A0.tolist(), t=t0.tolist(), native_spacing=sp.tolist(), ct_spacing=sp_ct.tolist(),
              midline_x_mm=(centre["FEMUR_LEFT"][0] + centre["FEMUR_RIGHT"][0]) / 2, band_mm=MID_BAND,
              score=SCORE, legs={})
    for side in ("LEFT", "RIGHT"):
        zr = {b: ext[f"{b}_{side}"][2] * sp[2] for b in ("FEMUR", "TIBIA", "FIBULA", "TALUS")}
        up = 1 if zr["FEMUR"].mean() > zr["TIBIA"].mean() else -1

        def joint(upper, lower):
            """Midway between the distal end of `upper` and the proximal end of `lower`, label z."""
            a = min(zr[b][0] for b in upper) if up > 0 else max(zr[b][1] for b in upper)
            c = max(zr[b][1] for b in lower) if up > 0 else min(zr[b][0] for b in lower)
            return float((a + c) / 2)

        leg = dict(up=up, knee_z_mm=joint(["FEMUR"], ["TIBIA"]), ankle_z_mm=joint(["TIBIA", "FIBULA"], ["TALUS"]),
                   joint_band_mm=JOINT_BAND)
        tr["legs"][side] = leg
        print(f"  {side}: knee at label z {leg['knee_z_mm']:.0f} mm, ankle at {leg['ankle_z_mm']:.0f} mm", flush=True)
        for j, part in enumerate(PARTS):
            e = np.array([ext[f"{b}_{side}"] for b in BONES_OF[part]])
            m = np.rint(MARGIN / sp).astype(int)
            i0 = np.maximum(0, e[:, :, 0].min(0) - m)
            i1 = np.minimum(np.array(lab.shape[1:]) - 1, e[:, :, 1].max(0) + m)
            box = tuple(slice(a, b + 1) for a, b in zip(i0, i1))

            def mine(x):
                """Points x (n, 3) label mm that belong to this leg and part."""
                wl = leg_weight(tr, glob(x))
                return ((wl > 0.5) if side == "LEFT" else (wl <= 0.5)) & (part_weights(leg, x[:, 2])[:, j] > 0.5)

            sub = lab[(slice(None),) + box]
            bone = np.isin(sub, BONE).any(0)
            sets = [np.argwhere(bone), np.argwhere((sub > 0).any(0) & ~bone)]
            del sub, bone
            for k, s in enumerate(sets):
                s = (s + i0) * sp
                s = s[mine(s)]
                sets[k] = s[rng.choice(len(s), min(NPTS, len(s)), replace=False)]
            pts, ind = np.vstack(sets), np.r_[np.ones(len(sets[0])), np.zeros(len(sets[1]))]
            q0 = glob(pts)
            c = q0[ind == 1].mean(0)

            if SCORE == "label":
                k0 = np.maximum(0, np.floor((q0.min(0) - 30) / sp_ct).astype(int))
                k1 = np.minimum(np.array(ctc.shape) - 1, np.ceil((q0.max(0) + 30) / sp_ct).astype(int))
                cc = ctc[k0[0]:k1[0] + 1, k0[1]:k1[1] + 1, k0[2]:k1[2] + 1]
                ccs = ndimage.gaussian_filter(cc, 2.0)
                few = rng.choice(len(pts), min(30000, len(pts)), replace=False)

                def score(x, vol, sel):
                    R = Rotation.from_rotvec(np.deg2rad(x[3:])).as_matrix()
                    q = (q0[sel] - c) @ R.T + c + x[:3]
                    return ncc(ndimage.map_coordinates(vol, ((q - k0 * sp_ct) / sp_ct).T, order=1, mode="constant",
                                                       cval=-200), ind[sel])

                bounds = [(-15, 15)] * 3 + [(-10, 10)] * 3
                x = optimize.minimize(lambda x: -score(x, ccs, few), np.zeros(6), method="Powell", bounds=bounds,
                                      options=dict(xtol=1e-3, ftol=1e-7)).x
                x = optimize.minimize(lambda x: -score(x, cc, slice(None)), x, method="Powell", bounds=bounds,
                                      options=dict(xtol=1e-4, ftol=1e-8)).x
                R = Rotation.from_rotvec(np.deg2rad(x[3:])).as_matrix()
                Ap, tp = R @ A0, R @ (t0 - c) + c + x[:3]
                res = dict(ncc_global=score(np.zeros(6), cc, slice(None)), ncc_part=score(x, cc, slice(None)))
            else:
                fx, fsp, c0 = binned(scan[tuple(slice(a + o, b + o + 1) for a, b, o in zip(i0, i1, lo))], sp, GRID)
                K = S                                     # as in 23: u = K F label_mm, rigid u -> ct_mm
                org = K * F * (i0 * sp + c0)
                fixed = image(fx, K * fsp, org, F)
                cf = np.array(fixed.TransformContinuousIndexToPhysicalPoint([(s - 1) / 2 for s in fixed.GetSize()]))
                qq = Rotation.from_matrix(Rot).as_quat()
                tx = sitk.VersorRigid3DTransform()
                tx.SetCenter(cf.tolist()); tx.SetRotation((qq if qq[3] >= 0 else -qq).tolist())
                M0 = np.array(tx.GetMatrix()).reshape(3, 3)
                tx.SetTranslation((t0 + M0 @ cf - cf).tolist())
                corners = np.array([[a, b_, c_] for a in (i0[0], i1[0]) for b_ in (i0[1], i1[1])
                                    for c_ in (i0[2], i1[2])]) * sp
                q_ct = glob(corners)
                k0 = np.maximum(0, np.floor((q_ct.min(0) - MARGIN) / sp_ct).astype(int))
                k1 = np.minimum(np.array(im.shape) - 1, np.ceil((q_ct.max(0) + MARGIN) / sp_ct).astype(int))
                mv, msp, m0c = binned(np.clip(read_ct(im, k0, k1), -1000, 1500), sp_ct, GRID)
                moving = image(mv, msp, k0 * sp_ct + m0c)
                body = sitk.Resample(image((mv > -500).astype(np.uint8), msp, k0 * sp_ct + m0c), fixed, tx,
                                     sitk.sitkNearestNeighbor, 0)
                body = sitk.BinaryDilate(body, [max(1, int(round(5 / v))) for v in fixed.GetSpacing()])
                gx = [i0[a] * sp[a] + c0[a] + np.arange(fx.shape[a]) * fsp[a] for a in range(3)]
                xx = np.stack(np.meshgrid(*gx, indexing="ij"), -1).reshape(-1, 3)
                region = (mine(xx).reshape(fx.shape) & (fx > 5)).astype(np.uint8)
                fixed_mask = sitk.And(body, image(region, K * fsp, org, F))
                reg = sitk.ImageRegistrationMethod()
                reg.SetMetricAsMattesMutualInformation(numberOfHistogramBins=50)
                reg.SetMetricSamplingStrategy(reg.RANDOM)
                reg.SetMetricSamplingPercentage(float(opts.get("sampling", 0.5)), seed=1)
                reg.SetMetricFixedMask(fixed_mask)
                reg.SetInterpolator(sitk.sitkLinear)
                reg.SetOptimizerAsRegularStepGradientDescent(learningRate=float(opts.get("step", 0.5)), minStep=1e-3,
                                                             numberOfIterations=ITERS, relaxationFactor=0.5,
                                                             gradientMagnitudeTolerance=1e-8)
                reg.SetOptimizerScalesFromPhysicalShift()
                reg.SetShrinkFactorsPerLevel([2, 1])
                reg.SetSmoothingSigmasPerLevel([2 * GRID, GRID])
                reg.SmoothingSigmasAreSpecifiedInPhysicalUnitsOn()
                reg.SetInitialTransform(tx, inPlace=True)
                m_init = reg.MetricEvaluate(fixed, moving)
                reg.Execute(fixed, moving)
                M = np.array(tx.GetMatrix()).reshape(3, 3)
                Ap, tp = M @ np.diag(K), np.array(tx.GetTranslation()) + cf - M @ cf
                res = dict(mi_global=m_init, mi_part=reg.MetricEvaluate(fixed, moving),
                           iterations=reg.GetOptimizerIteration(), stop=reg.GetOptimizerStopConditionDescription())
            qb = (Ap @ (F * pts[ind == 1]).T).T + tp - q0[ind == 1]
            dd = np.linalg.norm(qb, axis=1)
            rot = np.rad2deg(Rotation.from_matrix(polar(Ap @ np.linalg.inv(A0))[0]).magnitude())
            leg[part] = dict(A=Ap.tolist(), t=tp.tolist(), points_bone=int(ind.sum()), points_other=int(len(ind) - ind.sum()),
                             shift_vs_global_mm=dict(mean=float(dd.mean()), max=float(dd.max()),
                                                     mean_vector=qb.mean(0).tolist()),
                             rotation_vs_global_deg=float(rot), **res)
            print(f"  {side} {part:5s}: {int(ind.sum())} bone points, bone shifted {dd.mean():.1f} mm on average "
                  f"(max {dd.max():.1f}, mean vector {np.round(qb.mean(0), 1)}), rotated {rot:.1f} deg; "
                  + ", ".join(f"{k} {v:.4f}" for k, v in res.items() if isinstance(v, float))
                  + f" ({time.time() - t_start:.0f} s)", flush=True)
    json.dump(tr, open(outdir / f"{tag}_msk_to_ct_parts_{SCORE}.json", "w"), indent=1)
    del lab
