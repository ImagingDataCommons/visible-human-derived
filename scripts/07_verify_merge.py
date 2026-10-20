"""Check that the merged labelmaps reproduce every input segment exactly:
for each bone, the voxels with its label on its layer in <SUBJ>_bones.seg.nrrd
equal the voxels of that segment in the original BoneHub .seg.nrrd.
(Equal inside the input bounding box, and equal total voxel count, together
mean equal everywhere.)"""
import re
import sys
from pathlib import Path

import nrrd
import numpy as np
from scipy import ndimage

hf, bones = Path(sys.argv[1]), Path(sys.argv[2])
SEGDIR = hf / "visible_human_3d_models/CT/Segmentation"


def segments(h):
    n = sum(1 for k in h if re.fullmatch(r"Segment\d+_Name", k))
    return {h[f"Segment{i}_Name"]: (int(h[f"Segment{i}_Layer"]), int(h[f"Segment{i}_LabelValue"]))
            for i in range(n)}


for sdir, tag in {"01_Male": "VHP-M", "02_Female": "VHP-F"}.items():
    out, oh = nrrd.read(str(bones / f"{tag}_bones.seg.nrrd"))
    out = out if out.ndim == 4 else out[None]
    omap = segments(oh)
    counts = [np.bincount(out[k].ravel(), minlength=256) for k in range(out.shape[0])]
    seen, bad = 0, []
    for f in sorted((SEGDIR / sdir).glob("*.seg.nrrd")):
        d, h = nrrd.read(str(f))
        d = d if d.ndim == 4 else d[None]
        assert d.shape[1:] == out.shape[1:]
        objs = [ndimage.find_objects(d[k]) for k in range(d.shape[0])]
        for name, (l, v) in segments(h).items():
            sl = objs[l][v - 1]
            ol, ov = omap[name]
            a = d[l][sl] == v
            ok = np.array_equal(a, out[ol][sl] == ov) and a.sum() == counts[ol][ov]
            seen += 1
            if not ok:
                bad.append((name, int(a.sum()), int(counts[ol][ov])))
    assert seen == len(omap), (seen, len(omap))
    print(f"{tag}: {seen} segments compared, {len(bad)} mismatched", bad[:5], flush=True)
