"""Check DU's VHP-F block offsets (39_xc_du_offsets.py) independently, by registering clean slices across each
block boundary of the 1 mm colour volume (33_xc_downsample.py).

The first slices of a new block are frosted, and the last slices of an old block are stained or damaged, so
only slices a few mm from the boundary are used (chosen by eye, PLAN.md). Over that distance the anatomy
itself changes; its change is estimated from pairs at the same separation inside the blocks on either side,
and subtracted.

Model, as in 39: b(p) = a(S^-1 p), S(q) = R(theta) (q - C) + C + d, p = (row, column) in 1 mm pixels,
C = (173, 353), i.e. the anatomy of slice b is that of slice a rotated by theta about C and moved by d.
S is fitted by Powell on the NCC of the luma gradient inside the tissue of slice a, from a rotation grid with
phase correlation. If DU's offsets are right, S across the boundary = S_drift (inside the blocks)
+ T_B T_A^-1, where T_X is DU's transform of block X (aligned -> as acquired).

Output: <reports>/xc_boundary_check_VHP-F.csv

Usage: python -I scripts/40_xc_boundary_check.py work/cryo reports"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import fft, ndimage, optimize

cryo, reports = Path(sys.argv[1]), Path(sys.argv[2])
SUBJ = "VHP-F"
C = np.array([173.0, 353.0])
LUMA709 = np.array([0.2126, 0.7152, 0.0722], np.float32)
# DU's per-block transforms from 39 (Powell medians): theta (deg), dy, dx
DU_T = {0: (0.0, 0.0, 0.0), 1: (0.0, -1.335, -2.000), 2: (-1.560, 0.606, -4.842)}
# boundary: (block A, block B, cross pairs, within-block pairs); slices named by NLM mm
CASES = {
    "1977|1978": (0, 1,
                  [(1975, 1981), (1974, 1981), (1975, 1982), (1973, 1982), (1972, 1981), (1974, 1983)],
                  [(1960, 1966), (1963, 1969), (1966, 1972), (1969, 1975), (1966, 1973), (1964, 1973),
                   (1981, 1987), (1984, 1990), (1987, 1993), (1981, 1988), (1983, 1992), (1984, 1993)]),
    "2328|2330": (1, 2,
                  [(2326, 2333), (2327, 2333), (2326, 2334), (2325, 2333), (2325, 2334), (2324, 2334)],
                  [(2312, 2319), (2315, 2322), (2318, 2325), (2320, 2327), (2316, 2324), (2315, 2325),
                   (2333, 2340), (2336, 2343), (2339, 2346), (2333, 2341), (2334, 2343), (2336, 2346)]),
}

stem = cryo / f"{SUBJ}_xc_rgb_1mm"
meta = json.loads(stem.with_suffix(".json").read_text())
vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
NS, NR, NC = vol.shape[:3]
idx = {int(np.floor(s)): i for i, s in enumerate(meta["slice_location"])}


def mat(theta, dy, dx):
    """S as a 3x3 matrix on (row, column, 1)."""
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


def prep(mm):
    s = vol[idx[mm]].astype(np.float32)
    luma = s @ LUMA709
    tissue = (s[..., 0] > s[..., 2] + 15) & (luma > 30)
    tissue = ndimage.binary_opening(tissue, iterations=2)
    lab, n = ndimage.label(tissue)
    if n:
        sizes = ndimage.sum(tissue, lab, range(1, n + 1))
        tissue = np.isin(lab, 1 + np.flatnonzero(sizes > 2000))
    g = np.hypot(ndimage.sobel(luma, 0), ndimage.sobel(luma, 1))
    return g, ndimage.binary_dilation(tissue, iterations=4)


def warp(img, M, box):
    """img(S^-1 p) for p in box (r0, r1, c0, c1)."""
    Mi = np.linalg.inv(M)
    r, c = np.mgrid[box[0]:box[1], box[2]:box[3]].astype(np.float64)
    rq = Mi[0, 0] * r + Mi[0, 1] * c + Mi[0, 2]
    cq = Mi[1, 0] * r + Mi[1, 1] * c + Mi[1, 2]
    return ndimage.map_coordinates(img, [rq, cq], order=1, mode="nearest")


def ncc(a, b, m):
    a, b = a[m] - a[m].mean(), b[m] - b[m].mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-9))


def fit(ma, mb):
    """S of slice mb relative to slice ma, NCC at identity and at the fit, and the cost function."""
    ga, ta = prep(ma)
    gb, tb = prep(mb)
    m_full = ta & tb
    ys, xs = np.nonzero(ta)
    box = (max(ys.min() - 15, 0), min(ys.max() + 16, NR), max(xs.min() - 15, 0), min(xs.max() + 16, NC))
    gac = ga[box[0]:box[1], box[2]:box[3]]
    mc = ta[box[0]:box[1], box[2]:box[3]]
    cost = lambda q: -ncc(warp(ga, mat(*q), box), gb[box[0]:box[1], box[2]:box[3]], mc)
    best = None
    for th in np.arange(-3, 3.01, 0.5):
        A = fft.rfft2(warp(ga, mat(th, 0, 0), (0, NR, 0, NC)) * ta)
        B = fft.rfft2(gb * tb)
        R = A.conj() * B
        c = fft.irfft2(R / (np.abs(R) + 1e-6), s=(NR, NC))
        y, x = np.unravel_index(np.argmax(c), c.shape)
        y = y - NR if y > NR / 2 else y
        x = x - NC if x > NC / 2 else x
        v = cost((th, y, x))
        if best is None or v < best[0]:
            best = (v, (th, float(y), float(x)))
    o = optimize.minimize(cost, best[1], method="Powell", options=dict(xtol=1e-3, ftol=1e-6, maxfev=800))
    return o.x, -o.fun, -cost((0, 0, 0)), cost


rows = []
for name, (ba, bb, cross, within) in CASES.items():
    TA, TB = mat(*DU_T[ba]), mat(*DU_T[bb])
    du_rel = TB @ np.linalg.inv(TA)
    drift = []
    for a, b in within:
        q, v, v0, _ = fit(a, b)
        drift.append((b - a, *q))
        rows.append(dict(boundary=name, kind="within", a=a, b=b, sep=b - a, theta=q[0], dy=q[1], dx=q[2],
                         ncc_fit=v, ncc_identity=v0))
    drift = np.array(drift)
    # anatomical change per mm (least squares through the origin, per parameter)
    rate = (drift[:, 1:] * drift[:, :1]).sum(0) / (drift[:, :1] ** 2).sum()
    for a, b in cross:
        q, v, v0, cost = fit(a, b)
        exp_drift = rate * (b - a)
        # S_fit = S_drift S_boundary: remove the anatomical change
        bt = params(np.linalg.inv(mat(*exp_drift)) @ mat(*q))
        du_pred = params(mat(*exp_drift) @ du_rel)
        rows.append(dict(boundary=name, kind="cross", a=a, b=b, sep=b - a, theta=q[0], dy=q[1], dx=q[2],
                         ncc_fit=v, ncc_identity=v0, ncc_du=-cost(du_pred),
                         b_theta=bt[0], b_dy=bt[1], b_dx=bt[2]))
    du_p = params(du_rel)
    print(f"{name}: anatomy per mm: theta {rate[0]:+.3f} deg, dy {rate[1]:+.3f}, dx {rate[2]:+.3f} px; "
          f"DU's boundary transform: theta {du_p[0]:+.3f} dy {du_p[1]:+.3f} dx {du_p[2]:+.3f}")

df = pd.DataFrame(rows)
reports.mkdir(parents=True, exist_ok=True)
df.to_csv(reports / f"xc_boundary_check_{SUBJ}.csv", index=False, float_format="%.4f")
pd.set_option("display.width", 200)
print(df.round(3).to_string(index=False))
for name, g in df[df.kind == "cross"].groupby("boundary", sort=False):
    print(f"{name}: boundary transform from the slices, median: theta {g.b_theta.median():+.3f} "
          f"dy {g.b_dy.median():+.3f} dx {g.b_dx.median():+.3f}  (spread theta {g.b_theta.std():.3f}, "
          f"dy {g.b_dy.std():.3f}, dx {g.b_dx.std():.3f}); NCC identity {g.ncc_identity.median():.3f}, "
          f"DU {g.ncc_du.median():.3f}, fit {g.ncc_fit.median():.3f}")
