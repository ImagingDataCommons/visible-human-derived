"""Register the DU aligned cryosection volume (the image the DU labels were drawn on) to the
DU CT (BoneHub CT/Image) by mutual information. The labels are not used, so their fit
to the CT stays an independent check.

Fixed image: the cryosection scan, in the coordinates of <SUBJ>_msk_native.seg.nrrd
(label_mm = native label index * spacing), cropped to the bounding box of the bone labels
+ 20 mm (toes to the top of the hip bones; the abdomen is left out). Moving image: the
CT, in CT/Image index * spacing (origin 0), HU clipped to [-1000, 1500], cropped to that
box mapped by the initial transform + 20 mm. Both are block-averaged to about 2 mm
first (option grid=<mm>). Mask, on the fixed side only: the CT body (HU > -500) mapped
by the initial transform, dilated 5 mm. Option export=<dir> writes the two cropped volumes and the
initial transform (ITK .tfm, CT -> cryosection resampling direction) and stops.
Transform (label_mm -> ct_mm), initialised by the global fit of 18_du_register.py: rigid,
rotation + translation with the per-axis scale fixed at that fit's (default), or with
rigid=0 rotation + per-axis scale + translation (ITK ScaleVersor3D; it drifted, see REPORT).
The axis reversal F found there is put in the fixed image's direction cosines, so the
optimised rotation is small; the 3x3 matrix ITK applies is reported as A. Mattes mutual information, 2 resolution levels, regular-step gradient descent.

Output: <out>/<SUBJ>_msk_to_ct_mi.json with F, A, t in the convention of
<SUBJ>_msk_to_ct.json (ct_mm = A @ (F * label_mm) + t), plus the optimiser log."""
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
from scipy.linalg import polar
from scipy.spatial.transform import Rotation

du, hfdir, msk, outdir = (Path(a) for a in sys.argv[1:5])
opts = dict(a.split("=", 1) for a in sys.argv[5:] if "=" in a)      # grid= iters= levels= sampling= export=
ONLY = [a for a in sys.argv[5:] if "=" not in a]
GRID = float(opts.get("grid", 2.0))        # mm, both volumes are block-averaged to about this size
ITERS = int(opts.get("iters", 200))
LEVELS = int(opts.get("levels", 2))        # 2: a level at twice GRID, then GRID
RIGID = opts.get("rigid", "1") == "1"      # 1: rotation + translation, scale fixed at the label fit's
MARGIN = 20.0  # mm around the bone labels' bounding box
BONES = {r["name"] for r in csv.DictReader(open(msk / "msk_labels.csv")) if r["tissue"] == "BONE"}
SLICER = "Original Segmentation Masks and Aligned Scans-Slicer"
SUBJECTS = {"VHP-F": ("02_Female", du / "F" / SLICER / "Combined" / "VHF_combined_Full_VHF_Scan.nrrd"),
            "VHP-M": ("01_Male", du / "M" / SLICER / "Full" / "VHM_Full_FULL_VHM_Scan.nrrd")}


def binned(a, spacing, grid):
    """Block-average a (x, y, z) to about `grid` mm; returns array, new spacing, offset of bin 0's centre."""
    b = [max(1, int(round(grid / v))) for v in spacing]
    n = [s // k for s, k in zip(a.shape, b)]
    out = a[:n[0] * b[0], :n[1] * b[1], :n[2] * b[2]].reshape(n[0], b[0], n[1], b[1], n[2], b[2]) \
        .mean((1, 3, 5), dtype=np.float32)
    return out, np.array(b) * spacing, (np.array(b) - 1) / 2 * spacing


def image(a, spacing, origin, flip=(1, 1, 1)):
    """numpy (x, y, z) -> SimpleITK image; flip gives diagonal direction cosines."""
    im = sitk.GetImageFromArray(np.ascontiguousarray(a.transpose(2, 1, 0)))
    im.SetSpacing([float(v) for v in spacing]); im.SetOrigin([float(v) for v in origin])
    im.SetDirection(np.diag(np.asarray(flip, float)).ravel().tolist())
    return im


for tag, (hfname, scan_path) in SUBJECTS.items():
    if ONLY and tag not in ONLY:
        continue
    g = json.load(open(msk / f"{tag}_msk_to_ct_global.json"))
    F, p = np.array(g["F"]), np.array(g["p"])
    Rot = Rotation.from_euler("xyz", p[3:6], degrees=True).as_matrix()
    S, t = np.exp(p[6:9]), p[:3]                          # label fit: ct = Rot @ diag(S) @ (F * x) + t

    # ---- crop: bounding box of the bone labels + MARGIN (toes to the top of the hip bones) ----
    lh = nrrd.read_header(str(msk / f"{tag}_msk_native.seg.nrrd"))
    ext = np.array([[int(v) for v in lh[k].split()] for k in lh if re.fullmatch(r"Segment\d+_Extent", k)
                    and lh[k.replace("Extent", "Name")] in BONES])
    sp = np.diag(np.asarray(lh["space directions"], float)[-3:])
    m = np.rint(MARGIN / sp).astype(int)
    i0 = np.maximum(0, ext[:, 0::2].min(0) - m)                         # native label index
    i1 = np.minimum(np.array(lh["sizes"][-3:]) - 1, ext[:, 1::2].max(0) + m)

    # ---- fixed: the scan in label coordinates, cropped and binned ----
    scan, sh = nrrd.read(str(scan_path))
    assert np.allclose(np.diag(np.asarray(sh["space directions"], float)), sp)
    lo = (np.asarray(lh["space origin"], float) - np.asarray(sh["space origin"], float)) / sp
    assert np.allclose(lo, np.rint(lo), atol=1e-3)
    j0 = i0 + np.rint(lo).astype(int)                                   # scan index of the crop start
    fx, fsp, c0 = binned(scan[j0[0]:j0[0] + i1[0] - i0[0] + 1, j0[1]:j0[1] + i1[1] - i0[1] + 1,
                              j0[2]:j0[2] + i1[2] - i0[2] + 1], sp, GRID)
    del scan
    # physical space of the fixed image: u = diag(K) F label_mm, with K = S (the label fit's scale)
    # for a rigid fit, so that the transform u -> ct_mm is a small rotation + translation;
    # K = 1 for the scaled fit (ITK's ScaleVersor3D matrix is R + diag(S - 1), not R diag(S))
    K = S if RIGID else np.ones(3)
    org = K * F * (i0 * sp + c0)                                        # bin centre
    fixed = image(fx, K * fsp, org, F)

    # ---- initial transform from the label fit: ct = Rot diag(S) F label_mm + t ----
    c = np.array(fixed.TransformContinuousIndexToPhysicalPoint([(s - 1) / 2 for s in fixed.GetSize()]))
    q = Rotation.from_matrix(Rot).as_quat()               # x, y, z, w
    q = q if q[3] >= 0 else -q
    if RIGID:
        tx = sitk.VersorRigid3DTransform()
        tx.SetCenter(c.tolist()); tx.SetRotation(q.tolist())
    else:
        tx = sitk.ScaleVersor3DTransform()
        tx.SetCenter(c.tolist()); tx.SetRotation(q.tolist()); tx.SetScale(S.tolist())
    M0 = np.array(tx.GetMatrix()).reshape(3, 3)
    tx.SetTranslation((t + M0 @ c - c).tolist())

    # ---- moving: the CT, cropped to the fixed box mapped by the initial transform + MARGIN ----
    im = nib.load(hfdir / f"{hfname}.nii.gz")
    sp_ct = np.abs(np.diag(im.affine)[:3])
    box = np.array([[a, b_, c_] for a in (i0[0], i1[0]) for b_ in (i0[1], i1[1]) for c_ in (i0[2], i1[2])]) * sp
    q_ct = np.array([tx.TransformPoint((K * F * x).tolist()) for x in box])
    k0 = np.maximum(0, np.floor((q_ct.min(0) - MARGIN) / sp_ct).astype(int))
    k1 = np.minimum(np.array(im.shape) - 1, np.ceil((q_ct.max(0) + MARGIN) / sp_ct).astype(int))
    ct = np.asarray(im.dataobj[k0[0]:k1[0] + 1, k0[1]:k1[1] + 1, k0[2]:k1[2] + 1])
    ct = (ct.view(np.int16) if ct.max() > 32767 else ct).astype(np.float32) - 1024
    mv, msp, m0c = binned(np.clip(ct, -1000, 1500), sp_ct, GRID)
    del ct
    moving = image(mv, msp, k0 * sp_ct + m0c)
    # mask on the fixed side only (a moving mask lets samples drift in and out as the transform
    # changes): the CT body (HU > -500) mapped by the initial transform, dilated 5 mm, inside the scan
    body = sitk.Resample(image((mv > -500).astype(np.uint8), msp, k0 * sp_ct + m0c), fixed, tx,
                         sitk.sitkNearestNeighbor, 0)
    body = sitk.BinaryDilate(body, [max(1, int(round(5 / v))) for v in fixed.GetSpacing()])
    fixed_mask = sitk.And(body, image((fx > 5).astype(np.uint8), K * fsp, org, F))
    print(f"{tag}: crop label index {i0}-{i1} ({np.round((i1 - i0 + 1) * sp)} mm); "
          f"fixed {fixed.GetSize()} at {np.round(fsp, 3)} mm, moving {moving.GetSize()} at {np.round(msp, 3)} mm",
          flush=True)
    if "export" in opts:                                  # the registration inputs, for review in Slicer
        ex = Path(opts["export"]); ex.mkdir(parents=True, exist_ok=True)
        sitk.WriteImage(sitk.Cast(fixed, sitk.sitkUInt8), str(ex / f"{tag}_cryo_crop_{GRID:g}mm.nrrd"), True)
        sitk.WriteImage(sitk.Cast(moving, sitk.sitkInt16), str(ex / f"{tag}_ct_crop_{GRID:g}mm.nrrd"), True)
        sitk.WriteTransform(sitk.AffineTransform(M0.ravel().tolist(), list(tx.GetTranslation()), c.tolist()),
                            str(ex / f"{tag}_init_ct_to_cryo.tfm"))
        print(f"  exported to {ex}", flush=True)
        continue

    reg = sitk.ImageRegistrationMethod()
    reg.SetMetricAsMattesMutualInformation(numberOfHistogramBins=50)
    reg.SetMetricSamplingStrategy(reg.RANDOM)
    reg.SetMetricSamplingPercentage(float(opts.get("sampling", 0.2)), seed=1)
    reg.SetMetricFixedMask(fixed_mask)
    reg.SetInterpolator(sitk.sitkLinear)
    reg.SetOptimizerAsRegularStepGradientDescent(learningRate=float(opts.get("step", 0.5)), minStep=1e-3,
                                                 numberOfIterations=ITERS, relaxationFactor=0.5,
                                                 gradientMagnitudeTolerance=1e-8)
    reg.SetOptimizerScalesFromPhysicalShift()
    reg.SetShrinkFactorsPerLevel([2, 1][-LEVELS:])
    reg.SetSmoothingSigmasPerLevel([2 * GRID, GRID][-LEVELS:])
    reg.SmoothingSigmasAreSpecifiedInPhysicalUnitsOn()
    reg.SetInitialTransform(tx, inPlace=True)
    log = []

    t_start = time.time()

    def it():
        log.append((reg.GetCurrentLevel(), reg.GetOptimizerIteration(), reg.GetMetricValue(),
                    reg.GetOptimizerLearningRate()))
        print(f"   {time.time() - t_start:6.1f} s  level {reg.GetCurrentLevel()} iter {reg.GetOptimizerIteration()}: "
              f"MI {reg.GetMetricValue():.5f}, step {reg.GetOptimizerLearningRate():.4f}", flush=True)

    reg.AddCommand(sitk.sitkIterationEvent, it)
    m0 = reg.MetricEvaluate(fixed, moving)
    print(f"  MI at the label fit {m0:.5f} ({time.time() - t_start:.1f} s)", flush=True)
    reg.Execute(fixed, moving)
    m1 = reg.MetricEvaluate(fixed, moving)
    print(f"{tag}: MI at the label fit {m0:.5f} -> after {m1:.5f} ({reg.GetOptimizerStopConditionDescription()})",
          flush=True)

    # ---- back to ct = A @ (F * x) + t: ct = M (K F x - c) + c + T ----
    M = np.array(tx.GetMatrix()).reshape(3, 3)
    A = M @ np.diag(K)
    tm = np.array(tx.GetTranslation()) + c - M @ c
    Rp, P = polar(A)                                      # A = Rp @ P, P ~ diagonal scale
    rot_deg = Rotation.from_matrix(Rp).as_euler("xyz", degrees=True)
    Sm = np.diag(P)
    print(f"  rotation {np.round(rot_deg, 3)} deg, scale {np.round(Sm, 4)}, t {np.round(tm, 2)}; "
          f"label fit: {np.round(p[3:6], 3)}, {np.round(S, 4)}, {np.round(t, 2)}", flush=True)
    # displacement between the two fits over the labelled region
    lab_ext = np.array(lh["sizes"][-3:]) * sp
    corners = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 0.5, 1)]) * lab_ext
    q_mi = (A @ (F * corners).T).T + tm
    q_lab = (Rot @ np.diag(S) @ (F * corners).T).T + t
    dd = np.linalg.norm(q_mi - q_lab, axis=1)
    print(f"  MI fit vs label fit at the corners of the label box: {dd.min():.1f}-{dd.max():.1f} mm", flush=True)
    json.dump(dict(model="ct_mm = A @ (F * label_mm) + t; label_mm = native index * spacing; "
                         "ct_mm = CT/Image index * spacing (mutual information, scan to CT)",
                   F=F.tolist(), A=A.tolist(), t=tm.tolist(), rotation_deg=rot_deg.tolist(), scale=Sm.tolist(),
                   native_spacing=sp.tolist(), ct_spacing=sp_ct.tolist(), mi_initial=m0, mi_final=m1,
                   stop=reg.GetOptimizerStopConditionDescription(), log=log,
                   corner_shift_vs_label_fit_mm=[float(dd.min()), float(dd.max())]),
              open(outdir / f"{tag}_msk_to_ct_mi.json", "w"), indent=1)
