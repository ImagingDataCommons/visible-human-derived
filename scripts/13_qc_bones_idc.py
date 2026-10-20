"""QC of the bone labels on the IDC whole-body CT (12_seg_to_idc_grid.py).

Per bone, HU inside the label on the IDC stitch (<SUBJ>_bones_idc.seg.nrrd on
work/out/<SUBJ>_wholebody_ct.nii.gz) is compared with HU inside the original
label on the DU CT (<SUBJ>_bones.seg.nrrd on CT/Image, value - 1024). If the
labels follow the anatomy, median HU and the fraction of voxels >= 150 HU
agree bone by bone. Voxel counts are compared too (the DU female grid is finer).
Figure: coronal and sagittal slices of the IDC CT with label outlines."""
import csv
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import nrrd
import numpy as np
from scipy import ndimage

bones, stitched, hfdir, outdir = (Path(a) for a in sys.argv[1:5])


def stats(lab, h, ct):
    """{name: (voxels, median HU, fraction >= 150 HU)}; lab is (layers, x, y, z)."""
    out = {}
    n = sum(1 for k in h if re.fullmatch(r"Segment\d+_Name", k))
    objs = [ndimage.find_objects(lab[k]) for k in range(lab.shape[0])]
    for i in range(n):
        ly, lv = int(h[f"Segment{i}_Layer"]), int(h[f"Segment{i}_LabelValue"])
        sl = objs[ly][lv - 1] if lv <= len(objs[ly]) else None
        if sl is None:
            out[h[f"Segment{i}_Name"]] = (0, np.nan, np.nan)
            continue
        a = ct[sl][lab[ly][sl] == lv]
        out[h[f"Segment{i}_Name"]] = (a.size, float(np.median(a)), float((a >= 150).mean()))
    return out


def load_seg(p):
    lab, h = nrrd.read(str(p))
    return (lab if lab.ndim == 4 else lab[None]), h


rows = []
fig, ax = plt.subplots(1, 4, figsize=(16, 12))
for n_s, (tag, hfname) in enumerate({"VHP-M": "01_Male", "VHP-F": "02_Female"}.items()):
    ct_im = nib.load(stitched / f"{tag}_wholebody_ct.nii.gz")
    ct = np.asarray(ct_im.dataobj)
    lab_i, h_i = load_seg(bones / f"{tag}_bones_idc.seg.nrrd")
    assert lab_i.shape[1:] == ct.shape
    s_idc = stats(lab_i, h_i, ct)

    du_im = nib.load(hfdir / f"{hfname}.nii.gz")
    du = np.asarray(du_im.dataobj)
    du = (du.view(np.int16) if du.max() > 32767 else du).astype(np.int16) - 1024
    lab_d, h_d = load_seg(bones / f"{tag}_bones.seg.nrrd")
    s_du = stats(lab_d, h_d, du)
    vol_ratio = float(np.prod(ct_im.header.get_zooms()) / np.prod(du_im.header.get_zooms()))

    for name in s_du:
        a, b = s_idc[name], s_du[name]
        rows.append(dict(subject=tag, bone=name, voxels_idc=a[0], voxels_du=b[0],
                         volume_ratio=round(a[0] * vol_ratio / b[0], 4) if b[0] else "",
                         median_hu_idc=a[1], median_hu_du=b[1],
                         frac_ge150_idc=round(a[2], 4), frac_ge150_du=round(b[2], 4)))
    r = [x for x in rows if x["subject"] == tag]
    dv = np.array([x["volume_ratio"] for x in r], float)
    dm = np.array([x["median_hu_idc"] - x["median_hu_du"] for x in r])
    df = np.array([x["frac_ge150_idc"] - x["frac_ge150_du"] for x in r])
    worst = r[int(np.nanargmax(np.abs(df)))]["bone"]
    print(f"{tag}: {len(r)} bones; volume IDC/DU median {np.nanmedian(dv):.3f} "
          f"(range {np.nanmin(dv):.3f}-{np.nanmax(dv):.3f}); median-HU diff median {np.median(dm):+.0f}, "
          f"max |.| {np.abs(dm).max():.0f}; >=150 HU fraction diff median {np.median(df):+.3f}, "
          f"max |.| {np.abs(df).max():.3f} ({worst})", flush=True)

    anylab = lab_i.max(0)
    cy = int(np.median(np.nonzero(anylab.any(axis=(0, 2)))[0]))
    cx = int(np.median(np.nonzero(anylab.any(axis=(1, 2)))[0]))
    for k, (img, lb, t) in enumerate([(ct[:, cy, :], anylab[:, cy, :], "coronal"),
                                      (ct[cx, :, :], anylab[cx, :, :], "sagittal")]):
        a_ = ax[2 * n_s + k]
        a_.imshow(img.T, cmap="gray", vmin=-400, vmax=1200, aspect=1 / 0.9375)
        edge = (lb > 0) & ~ndimage.binary_erosion(lb > 0)
        a_.contour(edge.T.astype(float), levels=[0.5], colors="r", linewidths=0.3)
        a_.set_title(f"{tag} IDC CT, {t}, bone outlines", fontsize=9)
        a_.axis("off")
fig.tight_layout()
fig.savefig(outdir / "bones_idc_overlay.png", dpi=80)
with open(outdir / "bones_idc_vs_du.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
