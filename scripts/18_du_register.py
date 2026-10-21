"""Find where the DU musculoskeletal labels (16_du_merge.py, cryosection grid) lie on the
DU aligned CT, i.e. on the grid of BoneHub CT/Image/<subject>.nii.gz that 10/12 already
map to IDC.

The DU "Aligned CT-DICOM" slices are the CT/Image volume voxel for voxel (checked here on
the first and last slice). The DU packages give the CT and the labels origins that do
not overlap, and no transform, so the relation is fitted to the images. The label axes
do not point the way their header says, and not the same way in both subjects: all 8
combinations of reversed axes are scored at 2 mm (FFT cross-correlation of bone labels
with bone in the CT, NCC at the peak), the best two are refined, and the winner is kept
only if it beats the other by at least 0.05 NCC. Laterality is checked independently:
the labels named left must lie on the patient-left side of the CT, which is +x, LPS.
(Swapping the x and y axes was also tried, for VHP-M, and scored no better than 0.24.)

Model: ct_mm = R(angles) @ diag(scale) @ (F * label_mm) + t, with label_mm = index *
spacing of the native grid, F the axis reversal, and ct_mm = CT index * CT spacing
(the BoneHub/DU grid, origin 0). Score: NCC between a bone indicator (1 inside bone
labels, 0 inside the other labels) and CT clipped to [-200, 800] HU, at 300 000
labelled voxels. Initialised by FFT cross-correlation at 2 mm, refined by Powell.
One such transform leaves residual shifts of a few mm that change along the leg and
differ between the legs (the body was sectioned in blocks, and the feet are separate
CT series), so a translation is added on top, separately for each leg: at nodes every
50 mm of label z, (dx, dy, dz) is refitted on that leg's points within +-50 mm, and d is
interpolated linearly between nodes. Across the midline the two legs' translations are
blended over 40 mm, so midline structures (sacrum, coccyx) are not cut. Along the shaft of a long bone the image does not
determine z, so a node's dz is kept only where moving it by 3 mm lowers its NCC by at
least 0.01; elsewhere dz is interpolated from the neighbouring nodes and (dx, dy) is
refitted with that dz. Node shifts are bounded to +-10 mm.

Output: <out>/<SUBJ>_msk_to_ct.json (transform) and <out>/<SUBJ>_msk_to_ct_nodes.csv;
<out>/<SUBJ>_msk_to_ct_global.json caches the orientation search and global fit, and is
reused when present (delete it to redo them)."""
import csv
import itertools
import json
import sys
from pathlib import Path

import nibabel as nib
import nrrd
import numpy as np
import pydicom
from scipy import ndimage, optimize
from scipy.spatial.transform import Rotation

du, hfdir, msk, outdir = (Path(a) for a in sys.argv[1:5])
ONLY = sys.argv[5:]                 # optional subset of subjects
SUBJECTS = {"VHP-F": ("02_Female", "F", ["VHF_FullBody_CT0000.dcm", "VHF_FullBody_CT1726.dcm"]),
            "VHP-M": ("01_Male", "M", ["VHM_FullBody_CT_0000.dcm", "VHM_FullBody_CT_1872.dcm"])}
FLIPS = [np.array(f, float) for f in itertools.product((1, -1), repeat=3)]
labels = list(csv.DictReader(open(msk / "msk_labels.csv")))
BONE = np.array([int(r["label"]) for r in labels if r["tissue"] == "BONE"])
rng = np.random.default_rng(0)
NODE = 50.0     # mm between nodes of the z-dependent translation; each is fitted on +-NODE
ZTEST, ZCONF = 3.0, 0.01   # a node's z shift is used only if moving it 3 mm costs >= 0.01 NCC
DMAX = 10.0     # mm, bound on each node's shift
BAND = 40.0     # mm across the midline over which the left and right legs' translations are blended


def ncc(a, b):
    a = a - a.mean(); b = b - b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))


def matrix(p):
    return Rotation.from_euler("xyz", p[3:6], degrees=True).as_matrix() @ np.diag(np.exp(p[6:9]))


def xcorr(a, b):
    """Integer d such that a[x] ~ b[x - d], and the NCC of the overlap at d."""
    shape = [x + y for x, y in zip(a.shape, b.shape)]
    ax = (0, 1, 2)
    r = np.fft.irfftn(np.fft.rfftn(a - a.mean(), shape, axes=ax) * np.conj(np.fft.rfftn(b - b.mean(), shape, axes=ax)),
                      shape, axes=ax)
    d = np.array(np.unravel_index(np.argmax(r), r.shape))
    d = np.where(d > np.array(shape) // 2, d - np.array(shape), d)
    sa = tuple(slice(max(0, k), min(n, m + k)) for n, m, k in zip(a.shape, b.shape, d))
    sb = tuple(slice(max(0, k) - k, min(n, m + k) - k) for n, m, k in zip(a.shape, b.shape, d))
    return d, ncc(a[sa], b[sb])


def name(F):
    r = [a for a, f in zip("xyz", F) if f < 0]
    return (" and ".join(r) + " reversed") if r else "as stored"


for tag, (hfname, s, dcms) in SUBJECTS.items():
    if ONLY and tag not in ONLY:
        continue
    im = nib.load(hfdir / f"{hfname}.nii.gz")
    ct_raw = np.asarray(im.dataobj)
    for f in dcms:
        ds = pydicom.dcmread(du / s / "Aligned CT-DICOM" / f)
        assert np.array_equal(ds.pixel_array, ct_raw[:, :, int(ds.InstanceNumber)].T), f
    ct = (ct_raw.view(np.int16) if ct_raw.max() > 32767 else ct_raw).astype(np.float32) - 1024
    del ct_raw
    sp_ct = np.abs(np.diag(im.affine)[:3])
    ctc = np.clip(ct, -200, 800)
    ctc_s = ndimage.gaussian_filter(ctc, 2.0)

    lab, h = nrrd.read(str(msk / f"{tag}_msk_native.seg.nrrd"))
    sp = np.diag(np.asarray(h["space directions"], float)[-3:])
    bone = np.zeros(lab.shape[1:], bool)
    anyl = np.zeros(lab.shape[1:], bool)
    femur = {}
    for k in range(lab.shape[0]):
        bone |= np.isin(lab[k], BONE)
        anyl |= lab[k] > 0
        for side in ("LEFT", "RIGHT"):
            v = next(int(r["label"]) for r in labels if r["name"] == f"FEMUR_{side}")
            if (lab[k] == v).any():
                femur[side] = np.argwhere(lab[k] == v)[::50]
    del lab
    ib, io = np.argwhere(bone), np.argwhere(anyl & ~bone)
    ib = ib[rng.choice(len(ib), 150000, replace=False)]
    io = io[rng.choice(len(io), 150000, replace=False)]
    pts = np.vstack([ib, io]) * sp
    ind = np.r_[np.ones(len(ib)), np.zeros(len(io))]
    sub = rng.choice(len(pts), 40000, replace=False)

    # 2 mm grids for the FFT initialisation
    f2 = [max(1, int(round(2.0 / v))) for v in sp]
    sh2 = [n // k for n, k in zip(bone.shape, f2)]
    b2 = bone[:sh2[0] * f2[0], :sh2[1] * f2[1], :sh2[2] * f2[2]].reshape(
        sh2[0], f2[0], sh2[1], f2[1], sh2[2], f2[2]).mean((1, 3, 5)).astype(np.float32)
    g2 = np.array(f2) * sp
    ct2 = np.clip((ndimage.zoom(ctc, sp_ct / g2, order=1) - 150) / 600, 0, 1)
    gct = (np.array(ct.shape) - 1) * sp_ct / (np.array(ct2.shape) - 1)
    del bone, anyl

    cache = outdir / f"{tag}_msk_to_ct_global.json"
    if cache.exists():                   # the orientation search and global fit are slow; reuse them
        g = json.load(open(cache))
        F, p, best = np.array(g["F"]), np.array(g["p"]), g["axes"]
        ncc_coarse, ncc_refined = g["ncc_coarse"], g["ncc_refined"]
        print(f"{tag}: global fit read from {cache.name}: label axes {best}", flush=True)
    else:
        coarse = {}
        for F in FLIPS:
            d, v = xcorr(ct2, b2[::int(F[0]), ::int(F[1]), ::int(F[2])])
            coarse[name(F)] = dict(F=F, d=d, ncc=v)
            print(f"{tag}: 2 mm, label axes {name(F)}: NCC {v:.4f}", flush=True)
        fits = {}
        for fname in sorted(coarse, key=lambda k: -coarse[k]["ncc"])[:2]:
            F, d = coarse[fname]["F"], coarse[fname]["d"]
            c = (np.array(f2) - 1) / 2 * sp                     # block centre within a 2 mm block
            t0 = np.where(F > 0, d * gct - c, (np.array(sh2) - 1 + d) * gct + c)

            def score(p, vol, sel, F=F):
                q = (matrix(p) @ (F * pts[sel]).T).T + p[:3]
                return ncc(ndimage.map_coordinates(vol, (q / sp_ct).T, order=1, mode="constant", cval=-200), ind[sel])

            p = np.r_[t0, np.zeros(6)]
            p = optimize.minimize(lambda x: -score(x, ctc_s, sub), p, method="Powell",
                                  options=dict(xtol=1e-3, ftol=1e-7)).x
            r = optimize.minimize(lambda x: -score(x, ctc, slice(None)), p, method="Powell",
                                  options=dict(xtol=1e-4, ftol=1e-8))
            fits[fname] = dict(F=F, p=r.x, ncc=-r.fun, score=score)
            print(f"{tag}: refined, label axes {fname}: NCC {-r.fun:.4f}", flush=True)
        best = max(fits, key=lambda k: fits[k]["ncc"])
        other = min(fits, key=lambda k: fits[k]["ncc"])
        assert fits[best]["ncc"] > fits[other]["ncc"] + 0.05, fits
        F, p, score = fits[best]["F"], fits[best]["p"], fits[best]["score"]
        print(f"  kept: label axes {best}", flush=True)
        ncc_coarse = {k: v["ncc"] for k, v in coarse.items()}
        ncc_refined = {k: v["ncc"] for k, v in fits.items()}
        json.dump(dict(F=F.tolist(), p=p.tolist(), axes=best, ncc_coarse=ncc_coarse, ncc_refined=ncc_refined),
                  open(cache, "w"), indent=1)
    A = matrix(p)

    # laterality: FEMUR_LEFT must land on the CT's +x (patient left) side of FEMUR_RIGHT
    cx = {k: ((A @ (F * (v * sp)).T).T + p[:3]).mean(0)[0] for k, v in femur.items()}
    assert cx["LEFT"] > cx["RIGHT"], cx
    print(f"  femur centroids, CT x: left {cx['LEFT']:.1f} mm, right {cx['RIGHT']:.1f} mm "
          f"(CT width {ct.shape[0] * sp_ct[0]:.0f} mm)")
    print(f"  t = {np.round(p[:3], 2)} mm, rotation = {np.round(p[3:6], 3)} deg, "
          f"scale = {np.round(np.exp(p[6:9]), 4)}", flush=True)

    # ---- z-dependent translation, per leg: nodes every 50 mm of label z, each fitted on +-50 mm ----
    base = (A @ (F * pts).T).T + p[:3]                    # CT mm of every sample point, global fit
    xmid = (cx["LEFT"] + cx["RIGHT"]) / 2
    wl = np.clip((base[:, 0] - xmid) / BAND + 0.5, 0, 1)  # weight of the left leg's d (left = +x)

    def score_d(d, sel):
        """NCC at points sel shifted by d (3,) or (n, 3) mm on top of the global fit."""
        q = base[sel] + d
        return ncc(ndimage.map_coordinates(ctc, (q / sp_ct).T, order=1, mode="constant", cval=-200), ind[sel])

    zmm = pts[:, 2]
    zb = zmm[ind == 1]
    nodes = np.arange(np.floor(zb.min() / NODE) * NODE, zb.max() + NODE, NODE)
    rows, d_nodes = [], {}
    for side, on_side in (("LEFT", wl > 0.5), ("RIGHT", wl <= 0.5)):
        sels = [np.flatnonzero((np.abs(zmm - zn) <= NODE) & on_side) for zn in nodes]
        nbs = [int((ind[sel] == 1).sum()) for sel in sels]
        dn, conf = np.full((len(nodes), 3), np.nan), np.zeros(len(nodes))
        for i, sel in enumerate(sels):                   # pass 1: (dx, dy, dz) at every node
            if nbs[i] >= 1000:
                dn[i] = optimize.minimize(lambda x: -score_d(x, sel), np.zeros(3), method="Powell",
                                          bounds=[(-DMAX, DMAX)] * 3, options=dict(xtol=1e-3, ftol=1e-8)).x
                conf[i] = score_d(dn[i], sel) - max(score_d(dn[i] + [0, 0, ZTEST], sel),
                                                    score_d(dn[i] - [0, 0, ZTEST], sel))
        z_ok = conf >= ZCONF                             # dz is not determined along a long bone shaft
        dz = np.interp(nodes, nodes[z_ok], dn[z_ok, 2])
        for i, sel in enumerate(sels):                   # pass 2: there, (dx, dy) with dz interpolated
            if nbs[i] >= 1000 and not z_ok[i]:
                xy = optimize.minimize(lambda x: -score_d(np.r_[x, dz[i]], sel), np.zeros(2), method="Powell",
                                       bounds=[(-DMAX, DMAX)] * 2, options=dict(xtol=1e-3, ftol=1e-8)).x
                dn[i] = np.r_[xy, dz[i]]
            rows.append(dict(side=side, label_z_mm=f"{nodes[i]:.0f}",
                             ct_z_mm=f"{(A @ (F * [0, 0, nodes[i]]) + p[:3])[2]:.0f}", bone_points=nbs[i],
                             ncc_global=f"{score_d(np.zeros(3), sel):.4f}" if len(sel) else "",
                             ncc_node=f"{score_d(dn[i], sel):.4f}" if nbs[i] >= 1000 else "",
                             dx=f"{dn[i, 0]:.2f}", dy=f"{dn[i, 1]:.2f}", dz=f"{dn[i, 2]:.2f}",
                             dz_drop_at_3mm=f"{conf[i]:.4f}", dz_fitted=int(z_ok[i])))
            print("   node", rows[-1], flush=True)
        for k in range(3):                               # nodes with too few points; constant beyond the ends
            ok = ~np.isnan(dn[:, k])
            dn[:, k] = np.interp(nodes, nodes[ok], dn[ok, k])
        d_nodes[side] = dn
    d_all = sum(wgt[:, None] * np.stack([np.interp(zmm, nodes, d_nodes[sd][:, k]) for k in range(3)], 1)
                for sd, wgt in (("LEFT", wl), ("RIGHT", 1 - wl)))
    n_g, n_d = score_d(np.zeros(3), slice(None)), score_d(d_all, slice(None))
    big = np.abs(np.vstack(list(d_nodes.values()))).max(0)
    print(f"  NCC, all points: global {n_g:.4f}, with per-leg z-dependent translation {n_d:.4f}; "
          f"node shifts up to |dx| {big[0]:.1f}, |dy| {big[1]:.1f}, |dz| {big[2]:.1f} mm", flush=True)
    with open(outdir / f"{tag}_msk_to_ct_nodes.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    json.dump(dict(model="ct_mm = A @ (F * label_mm) + t + w * d_left(z) + (1 - w) * d_right(z); "
                         "label_mm = native index * spacing; ct_mm = CT/Image index * spacing; "
                         "z = label_mm z; d_left/d_right interpolated linearly between the nodes, constant "
                         "beyond them; w = clip((x - midline_x) / band + 0.5, 0, 1) with x the CT x of the "
                         "global fit (A @ (F * label_mm) + t)",
                   F=F.tolist(), A=A.tolist(), t=p[:3].tolist(), rotation_deg=p[3:6].tolist(),
                   scale=np.exp(p[6:9]).tolist(), native_spacing=sp.tolist(), ct_spacing=sp_ct.tolist(),
                   midline_x_mm=xmid, band_mm=BAND, z_nodes_label_mm=nodes.tolist(),
                   d_nodes_left_mm=d_nodes["LEFT"].tolist(), d_nodes_right_mm=d_nodes["RIGHT"].tolist(),
                   axes=best, ncc_coarse=ncc_coarse, ncc_refined=ncc_refined,
                   ncc_global=n_g, ncc_with_d=n_d),
              open(outdir / f"{tag}_msk_to_ct.json", "w"), indent=1)
