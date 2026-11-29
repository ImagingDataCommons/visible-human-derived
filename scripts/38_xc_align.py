"""Estimate a piecewise-rigid realignment of the 1 mm colour cryosection stack (33_xc_downsample.py), from the
neighbour shifts of 37_xc_slice_shifts.py.

1. Events, inside the well-imaged range (rolling median of neighbour NCC > 0.7; the ends of the stack,
   above the head and below the feet, belong to the first and last segment):
     jump   |shift| > 1.5 px with a clear NCC gain (> 0.2) and phase-correlation peak > 0.15: the picture
            moved relative to the camera between two slices;
     break  the tissue match fails (NCC after the shift < 0.6) or a slice is black: block boundaries
            (frost on the first slices of a block, mounting holes on the last), black photos.
   Slow drifts (e.g. the feet, about 0.8-1 px per slice, which is anatomy) are not events.
2. Segments are the runs of slices between events. A segment of fewer than 4 slices (frosted or end-of-
   block slices, black slices) joins the neighbour it matches better by the ice-block phase-correlation peak.
3. Between neighbouring segments A and B, a rigid transform (rotation, translation) of B relative to A is
   fitted on the tissue gradient, by NCC, for up to 4 pairs of "clear" slices nearest to the boundary
   (clear: neighbour NCC >= 0.7); the parameters are the medians over the pairs. No scale: a first version
   fitted scale too and got 0.6-0.9 % at a camera jump and across 12 black slices, where the anatomy itself
   tapers along the body, so a scale estimate from anatomy is biased.
4. The segment transforms are chained to a reference segment (the one holding the middle slice of the
   stack, so that chained errors stay small), and every slice gets one transform G (reference pixel
   coordinates -> its own pixel coordinates).
NCC across a block boundary stays low even when the outlines line up, because the new block is lit and
coloured differently and the saw cut removed some tissue; the checkerboards are the check there.

Output: <reports>/xc_align_events_<SUBJ>.csv   one row per boundary: type, slices used, the fitted transform,
                                               NCC of the nearest pair before and after
        <cryo>/<SUBJ>_xc_align.csv            per slice: segment, global transform (theta deg, scale, ty, tx
                                               about the image centre, pixels)
        <reports>/xc_align_events_<SUBJ>.png   per boundary: slice A, slice B before, B after, checkerboard

Usage: python -I scripts/38_xc_align.py work/cryo VHP-M reports"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy import ndimage, optimize

matplotlib.use("Agg")
import matplotlib.pyplot as plt

cryo, subj, reports = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
stem = cryo / f"{subj}_xc_rgb_1mm"
meta = json.loads(stem.with_suffix(".json").read_text())
vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
NS, NR, NC = vol.shape[:3]
SL = np.array(meta["slice_location"])
C = np.array([(NR - 1) / 2, (NC - 1) / 2])
sh = pd.read_csv(reports / f"xc_slice_shifts_{subj}.csv")       # pair k: slice k -> k+1
sh["shift"] = np.hypot(sh.dx_body, sh.dy_body)
sh["gain"] = sh.ncc_after - sh.ncc_before

# ---- 1. events
roll = sh.ncc_before.rolling(41, center=True, min_periods=5).median()
inside = (roll > 0.7)
lo, hi = sh.k[inside].min(), sh.k[inside].max()
jump = (sh["shift"] > 1.5) & (sh.gain > 0.2) & (sh.peak_body > 0.15)
brk = (sh.ncc_after < 0.6) | sh.ncc_after.isna()
event = (jump | brk) & (sh.k >= lo) & (sh.k <= hi)
kind = {int(r.k): ("jump" if j else "break") for r, j in zip(sh.itertuples(), jump) if event[r.Index]}

# ---- 2. segments
bounds = [0] + [k + 1 for k in sorted(kind)] + [NS]
segs = [list(range(a, b)) for a, b in zip(bounds, bounds[1:]) if b > a]
black = np.array([vol[k].max() < 8 for k in range(NS)])
peak_ice = dict(zip(sh.k, sh.peak_ice.fillna(0)))


def merge_small(segs):
    while True:
        small = [i for i, s in enumerate(segs) if len(s) < 4 or black[s].all()]
        if not small or len(segs) == 1:
            return segs
        i = small[0]
        s = segs[i]
        left = peak_ice.get(s[0] - 1, -1) if i > 0 else -1          # pair (s[0]-1, s[0])
        right = peak_ice.get(s[-1], -1) if i < len(segs) - 1 else -1  # pair (s[-1], s[-1]+1)
        if black[s].all():   # black slices: their transform does not matter; join the previous segment
            left, right = (1, 0) if i > 0 else (0, 1)
        j = i - 1 if left >= right else i + 1
        a, b = sorted([i, j])
        segs = segs[:a] + [segs[a] + segs[b]] + segs[b + 1:]


segs = merge_small(segs)
ncc_nb = dict(zip(sh.k, sh.ncc_after))


def clear(k):
    """Slice k is clear if it is not black and matches at least one neighbour well."""
    return (not black[k]) and max(ncc_nb.get(k - 1, 0) or 0, ncc_nb.get(k, 0) or 0) >= 0.7


def tissue_grad(k):
    s = vol[k].astype(np.float32)
    r, g, b = s[..., 0], s[..., 1], s[..., 2]
    luma = 0.299 * r + 0.587 * g + 0.114 * b
    ice = (b > r + 10) & (b > 60)
    rows = np.flatnonzero(ice.mean(axis=1) > 0.2)
    cols = np.flatnonzero(ice.mean(axis=0) > 0.2)
    box = np.zeros_like(ice)
    if len(rows) and len(cols):
        box[rows.min():rows.max() + 1, cols.min():cols.max() + 1] = True
    body = (r > b + 15) & (luma > 30) & box
    body = ndimage.binary_dilation(ndimage.binary_opening(body, iterations=1), iterations=3)
    return np.hypot(ndimage.sobel(luma, 0), ndimage.sobel(luma, 1)) * body, body


def H(theta, scale, ty, tx):
    """3x3 map from A pixel (row, col) to B pixel: B = s R (A - c) + c + t."""
    t = np.radians(theta)
    M = scale * np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    out = np.eye(3)
    out[:2, :2] = M
    out[:2, 2] = C - M @ C + [ty, tx]
    return out


def warp(img, Hm, order=1, box=None):
    """img sampled at Hm (output pixel -> img pixel); box = (y0, y1, x0, x1) limits the output to a crop."""
    if box is None:
        return ndimage.affine_transform(img, Hm[:2, :2], offset=Hm[:2, 2], order=order, mode="constant", cval=0)
    y0, y1, x0, x1 = box
    off = Hm[:2, :2] @ [y0, x0] + Hm[:2, 2]
    return ndimage.affine_transform(img, Hm[:2, :2], offset=off, output_shape=(y1 - y0, x1 - x0), order=order,
                                    mode="constant", cval=0)


def ncc_m(a, b, m):
    a, b = a[m], b[m]
    a = a - a.mean(); b = b - b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-9))


def fit_pair(ka, kb):
    ga, ma = tissue_grad(ka)
    gb, _ = tissue_grad(kb)
    m = ndimage.binary_erosion(ma, iterations=2)
    ys, xs = np.nonzero(ma)
    box = (max(ys.min() - 20, 0), min(ys.max() + 21, NR), max(xs.min() - 20, 0), min(xs.max() + 21, NC))
    gac, mc = ga[box[0]:box[1], box[2]:box[3]], m[box[0]:box[1], box[2]:box[3]]
    best = None
    for th in np.arange(-3, 3.01, 0.5):       # coarse rotation grid, translation by phase correlation
        gbr = warp(gb, H(th, 1, 0, 0))
        A, B = np.fft.rfft2(ga), np.fft.rfft2(gbr)
        R = A.conj() * B
        c = np.fft.irfft2(R / (np.abs(R) + 1e-6), s=ga.shape)
        y, x = np.unravel_index(np.argmax(c), c.shape)
        y = y - NR if y > NR / 2 else y
        x = x - NC if x > NC / 2 else x
        p = [th, 0.0, float(y), float(x)]
        v = ncc_m(ga, warp(gb, H(p[0], 1, p[2], p[3])), m)
        if best is None or v > best[0]:
            best = (v, p)

    def cost(q):
        th, ty, tx = q
        return -ncc_m(gac, warp(gb, H(th, 1, ty, tx), box=box), mc)
    q0 = np.array([best[1][0], best[1][2], best[1][3]])
    res = optimize.minimize(cost, q0, method="Powell", options=dict(xtol=1e-2, ftol=1e-5, maxfev=600))
    th, ty, tx = res.x
    return dict(theta=th, scale=1.0, ty=ty, tx=tx, ncc=-res.fun, ncc_before=ncc_m(ga, gb, m))


def fit_boundary(A, B):
    ea = [k for k in reversed(A) if clear(k)][:2]
    eb = [k for k in B if clear(k)][:2]
    pairs = sorted(((a, b) for a in ea for b in eb), key=lambda p: p[1] - p[0])[:4]
    fits = [fit_pair(a, b) for a, b in pairs]
    med = {k: float(np.median([f[k] for f in fits])) for k in ("theta", "scale", "ty", "tx")}
    return med, pairs, fits


rows = []
Hs = []                     # H between segment i and i+1 (A coords -> B coords)
for i in range(len(segs) - 1):
    A, B = segs[i], segs[i + 1]
    k_ev = A[-1]
    typ = kind.get(k_ev, "merged")
    med, pairs, fits = fit_boundary(A, B)
    Hab = H(med["theta"], med["scale"], med["ty"], med["tx"])
    Hs.append(Hab)
    a0, b0 = pairs[0]
    ga, ma = tissue_grad(a0)
    gb, _ = tissue_grad(b0)
    m = ndimage.binary_erosion(ma, iterations=2)
    rows.append(dict(boundary=i, type=typ, last_A=A[-1], first_B=B[0], sl_A=SL[A[-1]], sl_B=SL[B[0]],
                     pairs=";".join(f"{a}-{b}" for a, b in pairs), theta=med["theta"], ty=med["ty"], tx=med["tx"],
                     theta_spread=np.ptp([f["theta"] for f in fits]), t_spread=np.ptp([f["tx"] for f in fits]) +
                     np.ptp([f["ty"] for f in fits]),
                     ncc_before=ncc_m(ga, gb, m), ncc_after=ncc_m(ga, warp(gb, Hab), m)))
    print(f"  boundary {i}: {typ:6s} SL {SL[A[-1]]:.2f} | {SL[B[0]]:.2f}  theta {med['theta']:+.2f} deg  "
          f"ty {med['ty']:+.2f} tx {med['tx']:+.2f} px  "
          f"NCC {rows[-1]['ncc_before']:.3f} -> {rows[-1]['ncc_after']:.3f}  pairs {len(pairs)}", flush=True)

# ---- 4. chain to the reference segment
ref = next(j for j, s in enumerate(segs) if NS // 2 in s)
G = [None] * len(segs)
G[ref] = np.eye(3)
for j in range(ref + 1, len(segs)):
    G[j] = Hs[j - 1] @ G[j - 1]
for j in range(ref - 1, -1, -1):
    G[j] = np.linalg.inv(Hs[j]) @ G[j + 1]
per = []
for j, s in enumerate(segs):
    g = G[j]
    sc = float(np.sqrt(abs(np.linalg.det(g[:2, :2]))))
    th = float(np.degrees(np.arctan2(g[1, 0], g[0, 0])))
    t = g[:2, 2] - (C - g[:2, :2] @ C)
    for k in s:
        per.append(dict(slice=k, slice_location=SL[k], segment=j, reference=int(j == ref), theta=th, scale=sc,
                        ty=t[0], tx=t[1], **{f"h{r}{c}": g[r, c] for r in range(2) for c in range(3)}))
pd.DataFrame(per).to_csv(cryo / f"{subj}_xc_align.csv", index=False, float_format="%.6f")
ev = pd.DataFrame(rows)
ev.to_csv(reports / f"xc_align_events_{subj}.csv", index=False, float_format="%.4f")
print(f"{subj}: {len(segs)} segments (reference {ref}: SL {SL[segs[ref][0]]:.2f}-{SL[segs[ref][-1]]:.2f}), "
      f"{len(rows)} boundaries")
for j, s in enumerate(segs):
    g = per[[p["slice"] for p in per].index(s[0])]
    print(f"  segment {j}: SL {SL[s[0]]:.2f}-{SL[s[-1]]:.2f} ({len(s)} slices)  theta {g['theta']:+.2f}  "
          f"scale {g['scale']:.4f}  ty {g['ty']:+.2f}  tx {g['tx']:+.2f}")

# ---- QC figure
n = len(rows)
fig, ax = plt.subplots(n, 4, figsize=(16, 2.9 * n), squeeze=False)
for i, r in enumerate(rows):
    a0, b0 = (int(x) for x in r["pairs"].split(";")[0].split("-"))
    Hab = Hs[i]
    sa, sb = vol[a0], vol[b0]
    sbw = np.stack([warp(sb[..., c].astype(np.float32), Hab) for c in range(3)], -1).clip(0, 255).astype(np.uint8)
    yy, xx = np.mgrid[0:NR, 0:NC]
    chk = ((yy // 40 + xx // 40) % 2).astype(bool)
    cb = np.where(chk[..., None], sa, sbw)
    for a_, img, t in zip(ax[i], [sa, sb, sbw, cb],
                          [f"A: SL {SL[a0]:.2f}", f"B: SL {SL[b0]:.2f}", "B aligned to A", "checkerboard A / B aligned"]):
        a_.imshow(img); a_.set_title(f"{r['type']} {i}: {t}", fontsize=8); a_.axis("off")
fig.tight_layout(); fig.savefig(reports / f"xc_align_events_{subj}.png", dpi=55)
