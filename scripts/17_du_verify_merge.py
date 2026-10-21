"""Check that <SUBJ>_msk_native.seg.nrrd (16_du_merge.py) reproduces every input segment
exactly, as 07_verify_merge.py does for the bones: for each DU segment of the Left,
Right and Both files, the voxels with its label on its layer equal the input voxels
(equal inside the input bounding box and equal in total count).

Also compares the merge with the combined file that DU ships beside the per-side ones
(VHF_Total.seg.nrrd, VHM_Full_Segmentation.seg.nrrd), matching segments by DU name."""
import csv
import re
import sys
from pathlib import Path

import nrrd
import numpy as np
from scipy import ndimage

du, msk = Path(sys.argv[1]), Path(sys.argv[2])
SLICER = "Original Segmentation Masks and Aligned Scans-Slicer"
FILES = {"VHP-F": (du / "F" / SLICER / "Combined", "VHF_{}_Segmentation.seg.nrrd", "VHF_Total.seg.nrrd"),
         "VHP-M": (du / "M" / SLICER / "Full", "VHM_{}_Segmentation.seg.nrrd", "VHM_Full_Segmentation.seg.nrrd")}
labels = list(csv.DictReader(open(msk / "msk_labels.csv")))


def segments(h):
    n = sum(1 for k in h if re.fullmatch(r"Segment\d+_Name", k))
    return {h[f"Segment{i}_Name"]: (int(h[f"Segment{i}_Layer"]), int(h[f"Segment{i}_LabelValue"])) for i in range(n)}


for tag, (d, pattern, combined) in FILES.items():
    out, oh = nrrd.read(str(msk / f"{tag}_msk_native.seg.nrrd"))
    omap = segments(oh)
    o_org = np.asarray(oh["space origin"], float)
    sp = np.diag(np.asarray(oh["space directions"], float)[-3:])
    counts = [np.bincount(out[k].ravel(), minlength=256) for k in range(out.shape[0])]
    name_of = {r[f"du_name_{tag}"]: r["name"] for r in labels if r[f"du_name_{tag}"]}

    def compare(path, only=None):
        dd, h = nrrd.read(str(path))
        dd = dd if dd.ndim == 4 else dd[None]
        off = np.rint((np.asarray(h["space origin"], float) - o_org) / sp).astype(int)
        objs = [ndimage.find_objects(dd[k]) for k in range(dd.shape[0])]
        seen, bad, unmatched = 0, [], []
        for du_name, (l, v) in segments(h).items():
            if du_name not in name_of:
                unmatched.append(du_name)
                continue
            sl = objs[l][v - 1]
            osl = tuple(slice(s.start + o, s.stop + o) for s, o in zip(sl, off))
            ol, ov = omap[name_of[du_name]]
            a = dd[l][sl] == v
            ok = np.array_equal(a, out[ol][osl] == ov) and a.sum() == counts[ol][ov]
            seen += 1
            if not ok:
                bad.append((du_name, int(a.sum()), int(counts[ol][ov]),
                            int(np.count_nonzero(a ^ (out[ol][osl] == ov)))))
        return seen, bad, unmatched

    seen = 0
    for part in ("Left", "Right", "Both"):
        n, bad, un = compare(d / pattern.format(part))
        seen += n
        print(f"{tag} {part}: {n} segments compared, {len(bad)} mismatched {bad[:5]}; "
              f"not in the merge: {un}", flush=True)
    assert seen == len(omap), (seen, len(omap))
    n, bad, un = compare(d / combined)
    print(f"{tag} {combined}: {n} segments compared, {len(bad)} differ from the per-side files "
          f"(name, voxels there, voxels in merge, differing voxels): {bad[:8]}; unmatched names: {un}", flush=True)
