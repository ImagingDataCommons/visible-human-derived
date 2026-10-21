"""QC of the DU musculoskeletal labels on the DU CT grid and on the IDC whole-body CT.

1. Independent check of the fitted alignment (18_du_register.py), on the DU CT grid:
   the DU and BoneHub bone segmentations were drawn separately (DU on the cryosections,
   BoneHub on the CT), so Dice between a DU bone and the BoneHub bone of the same name
   measures registration and laterality together. DU FOREFOOT_BONES is compared with the
   union of BoneHub METATARSAL_* and PHALANGE_FOOT_* of that side.
2. Per structure, HU inside the label on the DU CT (CT/Image - 1024) and on the IDC stitch
   (<SUBJ>_msk_idc.seg.nrrd on work/out/<SUBJ>_wholebody_ct.nii.gz): median HU and voxel
   volume should agree; tissue classes should have the HU expected of them.
Outputs: reports/msk_vs_bonehub_dice.csv, reports/msk_idc_vs_du.csv, reports/msk_idc_overlay.png."""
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

msk, bones, stitched, hfdir, outdir = (Path(a) for a in sys.argv[1:6])
labels = {r["name"]: r for r in csv.DictReader(open(msk / "msk_labels.csv"))}
TISSUE_COLOR = {"BONE": "yellow", "CARTILAGE": "cyan", "LIGAMENT": "magenta", "MUSCLE": "red", "FAT": "lime"}


def load_seg(p):
    lab, h = nrrd.read(str(p))
    lab = lab if lab.ndim == 4 else lab[None]
    n = sum(1 for k in h if re.fullmatch(r"Segment\d+_Name", k))
    segs = {h[f"Segment{i}_Name"]: (int(h[f"Segment{i}_Layer"]), int(h[f"Segment{i}_LabelValue"])) for i in range(n)}
    return lab, segs


def masks(lab, segs):
    """{name: (bounding slices, bool mask within them)}"""
    objs = [ndimage.find_objects(lab[k]) for k in range(lab.shape[0])]
    out = {}
    for name, (ly, lv) in segs.items():
        sl = objs[ly][lv - 1] if lv <= len(objs[ly]) else None
        if sl is not None:
            out[name] = (sl, lab[ly][sl] == lv)
    return out


def dice(a, b, shape):
    A = np.zeros(shape, bool); B = np.zeros(shape, bool)
    for sl, m in a: A[sl] |= m
    for sl, m in b: B[sl] |= m
    return 2 * np.count_nonzero(A & B) / (A.sum() + B.sum()), int(A.sum()), int(B.sum())


dice_rows, hu_rows = [], []
fig, ax = plt.subplots(1, 4, figsize=(16, 10))
for n_s, (tag, hfname) in enumerate({"VHP-M": "01_Male", "VHP-F": "02_Female"}.items()):
    # ---- 1. DU vs BoneHub bones on the DU CT grid ----
    lab_d, segs_d = load_seg(msk / f"{tag}_msk.seg.nrrd")
    md = masks(lab_d, segs_d)
    lab_b, segs_b = load_seg(bones / f"{tag}_bones.seg.nrrd")
    mb = masks(lab_b, segs_b)
    del lab_b
    shape = lab_d.shape[1:]
    for name in (n for n in md if labels[n]["tissue"] == "BONE"):
        base = re.sub(r"_RIGHT_MODEL$", "", name)
        if base.startswith("FOREFOOT_BONES_"):
            side = base.rsplit("_", 1)[1]
            ref = [mb[n] for n in mb if re.fullmatch(rf"(METATARSAL_\d|PHALANGE_FOOT_\d)_{side}", n)]
        else:
            ref = [mb[base]] if base in mb else []
        if not ref:
            continue
        d, va, vb = dice([md[name]], ref, shape)
        # the same bone on the other side, as the laterality contrast
        swap = base.replace("_LEFT", "_TMP").replace("_RIGHT", "_LEFT").replace("_TMP", "_RIGHT")
        ref_x = [mb[n] for n in mb if n == swap or (base.startswith("FOREFOOT") and re.fullmatch(
            rf"(METATARSAL_\d|PHALANGE_FOOT_\d)_{swap.rsplit('_', 1)[1]}", n))]
        dx = dice([md[name]], ref_x, shape)[0] if ref_x and swap != base else np.nan
        dice_rows.append(dict(subject=tag, du_structure=name, dice_same_name=round(d, 4),
                              dice_other_side=round(dx, 4) if dx == dx else "",
                              voxels_du=va, voxels_bonehub=vb))
    r = [x for x in dice_rows if x["subject"] == tag]
    dd = np.array([x["dice_same_name"] for x in r])
    dx = [x["dice_other_side"] for x in r if x["dice_other_side"] != ""]
    print(f"{tag}: {len(r)} DU bones vs BoneHub, Dice median {np.median(dd):.3f} "
          f"(range {dd.min():.3f}-{dd.max():.3f}); Dice with the other side's bone max {max(dx):.3f}",
          flush=True)

    # ---- 2. HU per structure, DU CT vs IDC stitch ----
    du_im = nib.load(hfdir / f"{hfname}.nii.gz")
    du = np.asarray(du_im.dataobj)
    du = (du.view(np.int16) if du.max() > 32767 else du).astype(np.int16) - 1024
    s_du = {n: (m.sum(), float(np.median(du[sl][m]))) for n, (sl, m) in md.items()}
    del du, lab_d, md
    ct_im = nib.load(stitched / f"{tag}_wholebody_ct.nii.gz")
    ct = np.asarray(ct_im.dataobj)
    lab_i, segs_i = load_seg(msk / f"{tag}_msk_idc.seg.nrrd")
    assert lab_i.shape[1:] == ct.shape
    mi = masks(lab_i, segs_i)
    vr = float(np.prod(ct_im.header.get_zooms()) / np.prod(du_im.header.get_zooms()))
    for name in segs_i:
        a = (mi[name][1].sum(), float(np.median(ct[mi[name][0]][mi[name][1]]))) if name in mi else (0, np.nan)
        b = s_du.get(name, (0, np.nan))
        hu_rows.append(dict(subject=tag, structure=name, tissue=labels[name]["tissue"],
                            voxels_idc=int(a[0]), voxels_du=int(b[0]),
                            volume_ratio=round(a[0] * vr / b[0], 4) if b[0] else "",
                            median_hu_idc=a[1], median_hu_du=b[1]))
    r = [x for x in hu_rows if x["subject"] == tag]
    v = np.array([x["volume_ratio"] for x in r], float)
    dm = np.array([x["median_hu_idc"] - x["median_hu_du"] for x in r])
    print(f"{tag}: {len(r)} structures on the IDC grid; volume IDC/DU median {np.nanmedian(v):.3f} "
          f"(range {np.nanmin(v):.3f}-{np.nanmax(v):.3f}); median-HU diff max |.| {np.nanmax(np.abs(dm)):.0f}")
    for t in TISSUE_COLOR:
        hu = [x["median_hu_idc"] for x in r if x["tissue"] == t]
        print(f"   {t:9s} {len(hu):3d} structures, median HU on IDC CT: median {np.median(hu):.0f} "
              f"(range {min(hu):.0f} to {max(hu):.0f})", flush=True)

    # ---- figure: coronal and sagittal IDC CT slices with outlines by tissue class ----
    tis = np.zeros(ct.shape, np.uint8)
    names_t = list(TISSUE_COLOR)
    # fat first, bone last, so that bone outlines are drawn where tissues overlap
    for name, (sl, m) in sorted(mi.items(), key=lambda x: names_t.index(labels[x[0]]["tissue"]), reverse=True):
        tis[sl][m] = names_t.index(labels[name]["tissue"]) + 1
    leg = tis > 0
    cy = int(np.median(np.nonzero(np.isin(tis, [1]).any(axis=(0, 2)))[0]))
    cx = int(np.median(np.nonzero((tis == 1)[:ct.shape[0] // 2].any(axis=(1, 2)))[0]))
    zz = np.nonzero(leg.any(axis=(0, 1)))[0]
    for k, (img, lb, t) in enumerate([(ct[:, cy, zz[0]:zz[-1]], tis[:, cy, zz[0]:zz[-1]], "coronal"),
                                      (ct[cx, :, zz[0]:zz[-1]], tis[cx, :, zz[0]:zz[-1]], f"sagittal x={cx}")]):
        a_ = ax[2 * n_s + k]
        a_.imshow(img.T, cmap="gray", vmin=-300, vmax=900, aspect=1 / 0.9375)
        for i, (tn, col) in enumerate(TISSUE_COLOR.items()):
            mm = lb == i + 1
            if mm.any():
                a_.contour(mm.T.astype(float), levels=[0.5], colors=col, linewidths=0.3)
        a_.set_title(f"{tag} IDC CT, {t}", fontsize=9)
        a_.axis("off")
ax[0].legend([plt.Line2D([], [], color=c) for c in TISSUE_COLOR.values()], list(TISSUE_COLOR),
             loc="lower left", fontsize=7)
fig.tight_layout()
fig.savefig(outdir / "msk_idc_overlay.png", dpi=80)
for name, rows in (("msk_vs_bonehub_dice.csv", dice_rows), ("msk_idc_vs_du.csv", hu_rows)):
    with open(outdir / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
