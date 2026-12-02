"""Detail figures of the realignment (41_xc_realign.py): coronal and sagittal reformats, as acquired and
realigned, through the parts of the 1 mm colour volume where the events are (dotted lines).

Output: <reports>/xc_realign_detail_<SUBJ>.png

Usage: python -I scripts/42_xc_realign_detail.py work/cryo <VHP-F|VHP-M> reports"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

cryo, SUBJ, reports = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
# (first mm, last mm, coronal row, sagittal column, column range of the coronal cut, row range of the sagittal cut)
VIEWS = {"VHP-M": [(1181, 1460, 200, 340, (150, 530), (60, 360))],
         "VHP-F": [(1470, 1525, 150, 355, (60, 640), (40, 330)),
                   (1950, 2005, 144, 448, (170, 530), (75, 235)),
                   (2302, 2357, 120, 402, (210, 480), (55, 205))]}[SUBJ]
meta = json.loads((cryo / f"{SUBJ}_xc_rgb_1mm.json").read_text())
shape = tuple(meta["shape"])
vols = {lab: np.memmap(cryo / f"{SUBJ}_xc_rgb_1mm{suf}.u8", dtype=np.uint8, mode="r", shape=shape)
        for lab, suf in (("as acquired", ""), ("realigned", "_aligned"))}
k_of = {int(np.floor(s + 1e-6)): i for i, s in enumerate(meta["slice_location"])}
events = pd.read_csv(reports / f"xc_boundaries_{SUBJ}.csv")

# One row per cut (coronal, then sagittal, for each view), as acquired on the left and realigned on the right.
# Each row's height follows the shape of its cut, so the panels fill the width instead of floating in margins.
cuts = []
for (m0, m1, row, col, (c0, c1), (r0, r1)) in VIEWS:
    cuts.append(("coronal", "row", row, m0, m1, c0, c1))
    cuts.append(("sagittal", "column", col, m0, m1, r0, r1))
ratios = [(m1 - m0 + 1) / (hi - lo) for (_, _, _, m0, m1, lo, hi) in cuts]
W = 14.0                                                   # inches; two panels per row
fig, ax = plt.subplots(len(cuts), 2, figsize=(W, sum(W / 2 * r for r in ratios) + 0.5 * len(cuts)),
                       gridspec_kw=dict(height_ratios=ratios), squeeze=False)
for i, (kind, axis, idx, m0, m1, lo, hi) in enumerate(cuts):
    k0, k1 = k_of[m0], k_of[m1] + 1
    for j, (lab, vol) in enumerate(vols.items()):
        img = vol[k0:k1, idx, lo:hi] if kind == "coronal" else vol[k0:k1, lo:hi, idx]
        a = ax[i, j]
        a.imshow(np.asarray(img), interpolation="nearest", extent=(lo - .5, hi - .5, m1 + 0.5, m0 - 0.5))
        a.set_title(f"{SUBJ} {kind}, {axis} {idx}, NLM mm {m0}-{m1}: {lab}", fontsize=12)
        a.tick_params(labelsize=9)
        for x in events.last_a:
            if m0 <= x < m1:
                a.axhline(x + 0.5, color="w", lw=0.6, ls=":")
fig.tight_layout()
reports.mkdir(parents=True, exist_ok=True)
fig.savefig(reports / f"xc_realign_detail_{SUBJ}.png", dpi=100)
print(f"wrote {reports / f'xc_realign_detail_{SUBJ}.png'}")
