"""Compare transforms from the DU label grid to the DU CT by data no fit uses: the BoneHub
bones were drawn on the CT, independently of the DU labels, so Dice between each DU bone
(mapped to the DU CT grid) and the BoneHub bone of the same name measures the alignment.

Transforms compared, those whose file exists in <msk> (named in VARIANTS):
  label_global   <SUBJ>_msk_to_ct_global.json   label-to-CT global fit (18_du_register.py)
  label_dz       <SUBJ>_msk_to_ct.json          the same plus the per-leg d(z) (18)
  mi_global      <SUBJ>_msk_to_ct_mi.json       scan-to-CT mutual information (23_du_register_mi.py)
  parts_label    <SUBJ>_msk_to_ct_parts_label.json  per leg part, label score (24_du_register_parts.py)
  parts_mi       <SUBJ>_msk_to_ct_parts_mi.json     per leg part, mutual information (24)
Pass variant names and/or subjects (VHP-F, VHP-M) to compare only those. Bone voxels are mapped forward (native grid ->
nearest CT voxel), then a one-voxel closing fills the holes this leaves; the same for all.
All of it within a box around the bone (3 voxels margin).

Output: reports/msk_fit_comparison.csv (one row per bone, one Dice column per transform)."""
import csv
import json
import re
import sys
from pathlib import Path

import nrrd
import numpy as np
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).parent))
from msk_transform import forward

msk, bones, outdir = (Path(a) for a in sys.argv[1:4])
VARIANTS = {"label_global": "_msk_to_ct_global.json", "label_dz": "_msk_to_ct.json", "mi_global": "_msk_to_ct_mi.json",
            "parts_label": "_msk_to_ct_parts_label.json", "parts_mi": "_msk_to_ct_parts_mi.json"}
ARGS = sys.argv[4:]
SUBJ = [a for a in ARGS if a.startswith("VHP-")] or ["VHP-F", "VHP-M"]
ONLY = [a for a in ARGS if a in VARIANTS] or list(VARIANTS)
NAMES = [f"{b}_{s}" for b in ("HIP", "FEMUR", "PATELLA", "TIBIA", "FIBULA", "TALUS", "CALCANEUS", "NAVICULAR",
                               "CUBOID", "MEDIAL_CUNEIFORM", "INTERMEDIATE_CUNEIFORM", "LATERAL_CUNEIFORM")
         for s in ("LEFT", "RIGHT")]


def segments(h):
    n = sum(1 for k in h if re.fullmatch(r"Segment\d+_Name", k))
    return {h[f"Segment{i}_Name"]: (int(h[f"Segment{i}_Layer"]), int(h[f"Segment{i}_LabelValue"])) for i in range(n)}


rows = []
for tag in SUBJ:
    fits = {v: forward(json.load(open(msk / f"{tag}{VARIANTS[v]}"))) for v in ONLY
            if (msk / f"{tag}{VARIANTS[v]}").exists()}
    lab, h = nrrd.read(str(msk / f"{tag}_msk_native.seg.nrrd"))
    sp = np.diag(np.asarray(h["space directions"], float)[-3:])
    seg = segments(h)
    sp_ct = np.array(json.load(open(msk / f"{tag}_msk_to_ct.json"))["ct_spacing"])
    bl, bh = nrrd.read(str(bones / f"{tag}_bones.seg.nrrd"))
    bl = bl if bl.ndim == 4 else bl[None]
    bseg = segments(bh)
    nobj = [ndimage.find_objects(lab[k]) for k in range(lab.shape[0])]
    bobj = [ndimage.find_objects(bl[k]) for k in range(bl.shape[0])]
    for name in NAMES:
        ly, lv = seg[name]
        sl = nobj[ly][lv - 1]
        pts = (np.argwhere(lab[ly][sl] == lv) + [s.start for s in sl]) * sp
        bly, blv = bseg[name]
        bs = bobj[bly][blv - 1]
        row = dict(subject=tag, bone=name)
        for v, f in fits.items():
            ii = np.rint(f(pts) / sp_ct).astype(int)
            lo = np.maximum(0, np.minimum(ii.min(0), [s.start for s in bs]) - 3)
            hi = np.minimum(bl.shape[1:], np.maximum(ii.max(0) + 1, [s.stop for s in bs]) + 3)
            box = tuple(slice(a, b) for a, b in zip(lo, hi))
            ref = bl[bly][box] == blv
            m = np.zeros(ref.shape, bool)
            jj = ii - lo
            ok = np.all((jj >= 0) & (jj < ref.shape), 1)
            m[tuple(jj[ok].T)] = True
            m = ndimage.binary_closing(m, iterations=1)
            row[f"dice_{v}"] = round(2 * np.count_nonzero(m & ref) / (m.sum() + ref.sum()), 4)
        rows.append(row)
        print(tag, f"{name:28s}", "  ".join(f"{k[5:]} {v:.3f}" for k, v in row.items() if k.startswith("dice_")),
              flush=True)
    for v in fits:
        d = np.array([r[f"dice_{v}"] for r in rows if r["subject"] == tag])
        print(f"{tag} {v}: Dice median {np.median(d):.3f}, min {d.min():.3f}", flush=True)
with open(outdir / "msk_fit_comparison.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
