"""Estimate the in-plane rigid transform at every event of the 1 mm colour cryosection stack
(33_xc_downsample.py) from clean slices on either side, and compare it with DU's alignment where DU has one.

Events (from 37_xc_slice_shifts.py and 38_xc_align.py, checked by eye, PLAN.md "Realigned colour series"):
  jump   the picture moved relative to the camera inside a block (VHP-M only); neighbours are clean
  block  the body was sawn into blocks; a new block starts with frosted slices, an old one ends with
         stained or damaged slices or mounting holes, and black photos may lie between. Only clean slices
         are used: the clean ranges below were chosen by eye (work/cryo/qc/*boundary*.png).

Model: b(p) = a(S^-1 p), S(q) = R(theta) (q - C) + C + d, p = (row, column) in pixels of the 1 mm grid:
the anatomy of slice b is that of slice a rotated by theta about C and moved by d = (dy, dx). Scale is 1:
nothing in the acquisition changes the scale, and a fitted scale picks up the tapering of the anatomy.

For each event, S is fitted for pairs across it, from the 3 clean slices nearest to it on each side (all 9
at a block boundary; at a jump only the 6 that are at most 3 mm apart, because where the anatomy changes
fast, e.g. the neck, pairs 4-5 mm apart no longer match), and for pairs at the same separations inside the
clean ranges on either side (4 per separation at a block boundary, 2 at a jump), which measure how the
anatomy itself changes with distance. The fit: a grid of rotations with phase correlation, then Powell on
the NCC of the luma gradient inside the tissue of slice a. The anatomical change per mm is the median, per
parameter, of (parameter / separation) over the pairs inside the blocks, and is removed from each pair
across the event: S_pair = S_anatomy S_event. The event transform is the median over the pairs across it.

DU (VHP-F only): DU's VHP-F stack applies one rigid transform per block (39_xc_du_offsets.py), here as
DU_T (aligned frame -> as acquired). Across an event between DU blocks A and B, DU's transform is
T_B T_A^-1. Where DU has a transform it is used; elsewhere the slice estimate is used.

Output: <reports>/xc_boundary_pairs_<SUBJ>.csv  every pair fit
        <reports>/xc_boundaries_<SUBJ>.csv      one row per event: slice estimate (median, sd), anatomical
                                                change per mm, NCC, DU's transform (VHP-F), and the one used
                                                (source, theta, dy, dx, about C)

Usage: python -I scripts/40_xc_boundaries.py work/cryo <VHP-F|VHP-M> reports"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import fft, ndimage, optimize

cryo, SUBJ, reports = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
LUMA709 = np.array([0.2126, 0.7152, 0.0722], np.float32)
# (last mm of block A, first mm of block B, kind, clean range A, clean range B), NLM mm
EVENTS = {
    "VHP-F": [(1496, 1497, "block", (1460, 1488), (1500, 1528)),
              (1977, 1978, "block", (1950, 1975), (1981, 2005)),
              (2328, 2330, "block", (2300, 2326), (2333, 2358))],
    "VHP-M": [(1230, 1231, "jump", (1221, 1230), (1231, 1240)),
              (1252, 1253, "jump", (1243, 1252), (1253, 1262)),
              (1360, 1361, "jump", (1351, 1360), (1361, 1370)),
              (1390, 1391, "jump", (1381, 1390), (1391, 1400)),
              (1416, 1417, "jump", (1407, 1416), (1417, 1426)),
              (1505, 1506, "block", (1480, 1504), (1508, 1532)),
              (1729, 1730, "jump", (1720, 1729), (1730, 1739)),
              (2016, 2017, "block", (1990, 2016), (2022, 2046)),
              (2435, 2436, "block", (2395, 2423), (2437, 2462))],
}[SUBJ]
# DU's VHP-F block transforms (39_xc_du_offsets.py, Powell medians): first mm of the block -> theta, dy, dx
DU_BLOCKS = {"VHP-F": [(1554, (0.0, 0.0, 0.0)), (1978, (0.0, -1.335, -2.000)), (2330, (-1.560, 0.606, -4.842))],
             "VHP-M": []}[SUBJ]
DU_FIRST_MM = 1554

stem = cryo / f"{SUBJ}_xc_rgb_1mm"
meta = json.loads(stem.with_suffix(".json").read_text())
vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
NS, NR, NC = vol.shape[:3]
idx = {int(np.floor(s + 1e-6)): i for i, s in enumerate(meta["slice_location"])}
# rotation centre: VHP-F the centre of DU's footprint (as in 39), VHP-M the centre of the grid
C = np.array([173.0, 353.0]) if SUBJ == "VHP-F" else np.array([(NR - 1) / 2, (NC - 1) / 2])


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


def du_mat(mm):
    """DU's transform (aligned -> as acquired) of the block holding mm, or None outside DU's range."""
    if not DU_BLOCKS or mm < DU_FIRST_MM:
        return None
    return mat(*[t for first, t in DU_BLOCKS if mm >= first][-1])


_cache = {}


def prep(mm):
    """(luma gradient, dilated tissue mask) of the slice at mm."""
    if mm not in _cache:
        s = vol[idx[mm]].astype(np.float32)
        luma = s @ LUMA709
        tissue = (s[..., 0] > s[..., 2] + 15) & (luma > 30)
        tissue = ndimage.binary_opening(tissue, iterations=2)
        lab, n = ndimage.label(tissue)
        if n:
            sizes = ndimage.sum(tissue, lab, range(1, n + 1))
            tissue = np.isin(lab, 1 + np.flatnonzero(sizes > 2000))
        g = np.hypot(ndimage.sobel(luma, 0), ndimage.sobel(luma, 1))
        _cache[mm] = (g, ndimage.binary_dilation(tissue, iterations=4))
    return _cache[mm]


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
    """S of slice mb relative to slice ma; NCC at the fit and at identity; the cost function."""
    ga, ta = prep(ma)
    gb, tb = prep(mb)
    ys, xs = np.nonzero(ta)
    box = (max(ys.min() - 15, 0), min(ys.max() + 16, NR), max(xs.min() - 15, 0), min(xs.max() + 16, NC))
    gbc = gb[box[0]:box[1], box[2]:box[3]]
    mc = ta[box[0]:box[1], box[2]:box[3]]
    cost = lambda q: -ncc(warp(ga, mat(*q), box), gbc, mc)
    B = fft.rfft2(gb * tb)
    best = None
    for th in np.arange(-3, 3.01, 0.5):
        A = fft.rfft2(warp(ga, mat(th, 0, 0), (0, NR, 0, NC)) * ta)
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


pairs, events = [], []
t0 = time.time()
for lastA, firstB, kind, (a0, a1), (b0, b1) in EVENTS:
    name = f"{lastA}|{firstB}"
    cross = [(a, b) for a in (a1, a1 - 1, a1 - 2) for b in (b0, b0 + 1, b0 + 2)]
    if kind == "jump":
        cross = [(a, b) for a, b in cross if b - a <= 3]
    seps = sorted({b - a for a, b in cross})
    offs = (0, 2) if kind == "block" else (0,)
    within = []
    for s in seps:
        for j in offs:
            if a1 - j - s >= a0:
                within.append((a1 - j - s, a1 - j))
            if b0 + j + s <= b1:
                within.append((b0 + j, b0 + j + s))
    drift = []
    for a, b in within:
        q, v, v0, _ = fit(a, b)
        drift.append((b - a, *q))
        pairs.append(dict(event=name, kind="within", a=a, b=b, sep=b - a, theta=q[0], dy=q[1], dx=q[2],
                          ncc_fit=v, ncc_identity=v0))
    drift = np.array(drift)
    rate = np.median(drift[:, 1:] / drift[:, :1], axis=0)
    TA, TB = du_mat(lastA), du_mat(firstB)
    du_rel = TB @ np.linalg.inv(TA) if TA is not None and TB is not None else None
    est = []
    for a, b in cross:
        q, v, v0, cost = fit(a, b)
        anat = mat(*(rate * (b - a)))
        e = params(np.linalg.inv(anat) @ mat(*q))
        est.append(e)
        row = dict(event=name, kind="cross", a=a, b=b, sep=b - a, theta=q[0], dy=q[1], dx=q[2],
                   ncc_fit=v, ncc_identity=v0, e_theta=e[0], e_dy=e[1], e_dx=e[2])
        if du_rel is not None:
            row["ncc_du"] = -cost(params(anat @ du_rel))
        pairs.append(row)
    est = np.array(est)
    cr = pd.DataFrame([p for p in pairs if p["event"] == name and p["kind"] == "cross"])
    ev = dict(event=name, last_a=lastA, first_b=firstB, kind=kind, clean_a=f"{a0}-{a1}", clean_b=f"{b0}-{b1}",
              n_cross=len(cross), n_within=len(within),
              anat_theta_per_mm=rate[0], anat_dy_per_mm=rate[1], anat_dx_per_mm=rate[2],
              s_theta=np.median(est[:, 0]), s_dy=np.median(est[:, 1]), s_dx=np.median(est[:, 2]),
              sd_theta=est[:, 0].std(ddof=1), sd_dy=est[:, 1].std(ddof=1), sd_dx=est[:, 2].std(ddof=1),
              ncc_identity=cr.ncc_identity.median(), ncc_fit=cr.ncc_fit.median())
    if du_rel is not None:
        dp = params(du_rel)
        ev.update(du_theta=dp[0], du_dy=dp[1], du_dx=dp[2], ncc_du=cr.ncc_du.median(),
                  source="DU", theta=dp[0], dy=dp[1], dx=dp[2])
    else:
        ev.update(source="slices", theta=ev["s_theta"], dy=ev["s_dy"], dx=ev["s_dx"])
    ev.update(c_row=C[0], c_col=C[1])
    events.append(ev)
    print(f"{SUBJ} {name} ({kind}): slices theta {ev['s_theta']:+.3f} (sd {ev['sd_theta']:.3f}) "
          f"dy {ev['s_dy']:+.3f} (sd {ev['sd_dy']:.3f}) dx {ev['s_dx']:+.3f} (sd {ev['sd_dx']:.3f}); "
          f"anatomy/mm {rate[0]:+.3f} {rate[1]:+.3f} {rate[2]:+.3f}; NCC identity {ev['ncc_identity']:.3f} "
          f"fit {ev['ncc_fit']:.3f}"
          + (f"; DU {ev['du_theta']:+.3f} {ev['du_dy']:+.3f} {ev['du_dx']:+.3f} NCC {ev['ncc_du']:.3f}"
             if du_rel is not None else "")
          + f"  -> {ev['source']}  [{time.time() - t0:.0f} s]", flush=True)

reports.mkdir(parents=True, exist_ok=True)
pd.DataFrame(pairs).to_csv(reports / f"xc_boundary_pairs_{SUBJ}.csv", index=False, float_format="%.4f")
pd.DataFrame(events).to_csv(reports / f"xc_boundaries_{SUBJ}.csv", index=False, float_format="%.4f")
print(f"wrote {reports / f'xc_boundaries_{SUBJ}.csv'} and the pair fits; {time.time() - t0:.0f} s")
