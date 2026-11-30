"""Realign the 1 mm colour cryosection volume (33_xc_downsample.py) piecewise rigidly, with the event
transforms of 40_xc_boundaries.py.

The events split the stack into segments. Inside a segment nothing is changed, so the slow change of the
anatomy from slice to slice is kept. Each segment gets one 2D rigid transform G (rotation about C plus
translation; scale 1) that maps the reference frame onto that segment as acquired: aligned(p) = raw(G p),
p = (row, column) in pixels of the same grid. The reference segment is the one holding the middle slice of
the stack, and its G is the identity (for VHP-F it is also the frame of DU's aligned stack). For an event
S (b(p) = a(S^-1 p), 40) between segments A and B: G_B = S G_A.

Each slice is resampled bilinearly, per RGB channel, on the same grid; the reference segment is copied as
is. Pixels that come from outside the source image are set to 0 (black).

Output: <cryo>/<SUBJ>_xc_rgb_1mm_aligned.u8         (slices, rows, columns, 3) uint8, as 33
        <cryo>/<SUBJ>_xc_rgb_1mm_aligned.json       the metadata of 33, plus "alignment": the events and the
                                                    per-segment transforms
        <cryo>/<SUBJ>_xc_rgb_1mm_aligned_slices.csv per slice: segment, theta, dy, dx (G about C), matrix
        <reports>/xc_realign_<SUBJ>.csv             gradient NCC of the nearest clean pair across each
                                                    event, as acquired and realigned
        <reports>/xc_realign_<SUBJ>.png             coronal and sagittal reformats, as acquired and realigned

Usage: python -I scripts/41_xc_realign.py work/cryo <VHP-F|VHP-M> reports"""
import json
import sys
import time
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy import ndimage

matplotlib.use("Agg")
import matplotlib.pyplot as plt

cryo, SUBJ, reports = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
stem = cryo / f"{SUBJ}_xc_rgb_1mm"
meta = json.loads(stem.with_suffix(".json").read_text())
vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
NS, NR, NC = vol.shape[:3]
sl = np.array(meta["slice_location"])
mm = np.floor(sl + 1e-6).astype(int)
ev = pd.read_csv(reports / f"xc_boundaries_{SUBJ}.csv").sort_values("last_a").reset_index(drop=True)
C = np.array([ev.c_row.iloc[0], ev.c_col.iloc[0]])
LUMA709 = np.array([0.2126, 0.7152, 0.0722], np.float32)


def mat(theta, dy, dx):
    t = np.deg2rad(theta)
    R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    M = np.eye(3)
    M[:2, :2] = R
    M[:2, 2] = C - R @ C + [dy, dx]
    return M


def params(M):
    t = np.arctan2(M[1, 0], M[0, 0])
    d = M[:2, 2] - (C - M[:2, :2] @ C)
    return float(np.rad2deg(t)), float(d[0]), float(d[1])


# segments: segment i ends at event i's last_a; slices between last_a and first_b (black) go with B
seg = np.searchsorted(ev.last_a.values, mm, side="left")
ref = int(seg[NS // 2])
nseg = len(ev) + 1
G = [None] * nseg
G[ref] = np.eye(3)
for i in range(ref, nseg - 1):                         # event i lies between segments i and i+1
    G[i + 1] = mat(ev.theta[i], ev.dy[i], ev.dx[i]) @ G[i]
for i in range(ref - 1, -1, -1):
    G[i] = np.linalg.inv(mat(ev.theta[i], ev.dy[i], ev.dx[i])) @ G[i + 1]

seg_rows = []
for i in range(nseg):
    ks = np.flatnonzero(seg == i)
    p = params(G[i])
    seg_rows.append(dict(segment=i, first_mm=int(mm[ks[0]]), last_mm=int(mm[ks[-1]]), slices=len(ks),
                         theta=p[0], dy=p[1], dx=p[2], reference=i == ref))
    print(f"{SUBJ} segment {i}: mm {mm[ks[0]]}-{mm[ks[-1]]} ({len(ks)} slices)  theta {p[0]:+.3f} deg  "
          f"dy {p[1]:+.3f}  dx {p[2]:+.3f} px{'  (reference)' if i == ref else ''}", flush=True)

out_stem = cryo / f"{SUBJ}_xc_rgb_1mm_aligned"
out = np.memmap(out_stem.with_suffix(".u8"), dtype=np.uint8, mode="w+", shape=vol.shape)
t0 = time.time()
rows = []
for k in range(NS):
    Gk = G[seg[k]]
    if seg[k] == ref:
        out[k] = vol[k]
    else:
        src = np.asarray(vol[k], dtype=np.float32)
        for ch in range(3):
            o = ndimage.affine_transform(src[..., ch], Gk[:2, :2], offset=Gk[:2, 2], order=1,
                                         mode="constant", cval=0.0)
            out[k, ..., ch] = np.clip(np.rint(o), 0, 255).astype(np.uint8)
    p = params(Gk)
    rows.append(dict(slice=k, mm=int(mm[k]), slice_location=sl[k], segment=int(seg[k]), theta=p[0], dy=p[1],
                     dx=p[2], m00=Gk[0, 0], m01=Gk[0, 1], m02=Gk[0, 2], m10=Gk[1, 0], m11=Gk[1, 1],
                     m12=Gk[1, 2]))
    if k % 500 == 0:
        print(f"  slice {k} of {NS}, {time.time() - t0:.0f} s", flush=True)
out.flush()
pd.DataFrame(rows).to_csv(out_stem.parent / f"{out_stem.name}_slices.csv", index=False, float_format="%.6f")

meta2 = dict(meta)
meta2["alignment"] = dict(
    method="piecewise rigid: one 2D rigid transform (rotation about C, translation; scale 1) per segment "
           "between events; aligned(p) = raw(G p), p = (row, column) in pixels; bilinear per RGB channel; "
           "pixels from outside the source image are 0",
    scripts=["37_xc_slice_shifts.py", "38_xc_align.py", "39_xc_du_offsets.py", "40_xc_boundaries.py",
             "41_xc_realign.py"],
    centre_row_col=C.tolist(), reference_segment=ref,
    events=ev[["event", "kind", "source", "theta", "dy", "dx"]].to_dict("records"),
    segments=seg_rows)
out_stem.with_suffix(".json").write_text(json.dumps(meta2, indent=1))
print(f"wrote {out_stem}.u8/.json/_slices.csv, {time.time() - t0:.0f} s", flush=True)


# ---- QC: gradient NCC of the nearest clean pair across each event, before and after
def grad_tissue(v, k):
    s = np.asarray(v[k], dtype=np.float32)
    luma = s @ LUMA709
    t = ndimage.binary_opening((s[..., 0] > s[..., 2] + 15) & (luma > 30), iterations=2)
    return np.hypot(ndimage.sobel(luma, 0), ndimage.sobel(luma, 1)), ndimage.binary_dilation(t, iterations=4)


def ncc(a, b, m):
    a, b = a[m] - a[m].mean(), b[m] - b[m].mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-9))


k_of = {int(m): i for i, m in enumerate(mm)}
qc = []
for _, e in ev.iterrows():
    a = int(e.clean_a.split("-")[1])
    b = int(e.clean_b.split("-")[0])
    r = dict(event=e.event, kind=e.kind, source=e.source, a=a, b=b)
    for lab, v in (("acquired", vol), ("realigned", out)):
        ga, ta = grad_tissue(v, k_of[a])
        gb, tb = grad_tissue(v, k_of[b])
        r[f"ncc_{lab}"] = ncc(ga, gb, ta & tb)
    qc.append(r)
    print(f"  {e.event} ({e.kind}, {e.source}): mm {a} vs {b}: gradient NCC {r['ncc_acquired']:.3f} -> "
          f"{r['ncc_realigned']:.3f}", flush=True)
pd.DataFrame(qc).to_csv(reports / f"xc_realign_{SUBJ}.csv", index=False, float_format="%.4f")

# reformats through the middle of the body: coronal (one row), sagittal (one column)
lum0 = np.asarray(vol[NS // 2], dtype=np.float32) @ LUMA709
s0 = np.asarray(vol[NS // 2], dtype=np.float32)
body = (s0[..., 0] > s0[..., 2] + 15) & (lum0 > 30)
rc, cc = [int(round(x)) for x in ndimage.center_of_mass(body)]
fig, ax = plt.subplots(2, 2, figsize=(16, 2 * NS / NC * 8 + 2))
for j, (lab, v) in enumerate((("as acquired", vol), ("realigned", out))):
    ax[0, j].imshow(np.asarray(v[:, rc, :, :]), aspect=1, interpolation="nearest")
    ax[0, j].set_title(f"{SUBJ} coronal, row {rc}: {lab}")
    ax[1, j].imshow(np.asarray(v[:, :, cc, :]), aspect=1, interpolation="nearest")
    ax[1, j].set_title(f"{SUBJ} sagittal, column {cc}: {lab}")
    for a_ in ax[:, j]:
        for x in ev.last_a:
            a_.axhline(k_of[int(x)] + 0.5, color="w", lw=0.3, ls=":")
fig.tight_layout()
fig.savefig(reports / f"xc_realign_{SUBJ}.png", dpi=60)
print(f"wrote {reports / f'xc_realign_{SUBJ}.csv'} and .png")
