"""Anterior-view preview of the merged bone labelmaps: for each (x, z) the
first labelled voxel seen from the front (all layers), in the segment colours."""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nrrd
import numpy as np

bones, outdir = Path(sys.argv[1]), Path(sys.argv[2])
fig, ax = plt.subplots(1, 2, figsize=(10, 12))
for k, tag in enumerate(["VHP-M", "VHP-F"]):
    data, h = nrrd.read(str(bones / f"{tag}_bones.seg.nrrd"))
    data = data if data.ndim == 4 else data[None]
    n = sum(1 for key in h if re.fullmatch(r"Segment\d+_Name", key))
    lut = np.ones((256, 3))
    for i in range(n):
        lut[int(h[f"Segment{i}_LabelValue"])] = [float(c) for c in h[f"Segment{i}_Color"].split()]
    lab = data.max(0)                                  # x, y (anterior->posterior), z
    first = np.argmax(lab > 0, axis=1)
    view = np.take_along_axis(lab, first[:, None, :], 1)[:, 0, :]
    depth = np.where(view > 0, first, lab.shape[1])
    shade = 1 - 0.6 * (depth - depth[view > 0].min()) / np.ptp(depth[view > 0])
    rgb = lut[view] * np.where(view > 0, shade, 1)[..., None]
    sx, sz = float(h["space directions"][-3][0]), float(h["space directions"][-1][2])
    ax[k].imshow(np.transpose(rgb, (1, 0, 2))[::-1], aspect=sz / sx)
    ax[k].set_title(f"{tag}: {n} bones, {data.shape[0]} layer(s)")
    ax[k].axis("off")
fig.tight_layout()
fig.savefig(outdir / "bones_preview.png", dpi=90)
