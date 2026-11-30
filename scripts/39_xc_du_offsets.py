"""Read DU's in-plane alignment of the VHP-F cryosection stack off its aligned gray volume, in the frame of
the 1 mm colour volume (33_xc_downsample.py), slice by slice.

DU's VHP-F stack (VHF_combined_Full_VHF_Scan.nrrd, 666 x 434 x 3533, 0.666 x 0.666 x 0.333 mm) is the
IDC full-colour series reduced to gray, x-flipped and block-averaged 2 x 2, with DU k = 5192 - rank (rank =
0-based position of the photo in the IDC series ordered by SliceLocation; 32_xc_match.py, PLAN.md B.2).
DU moved its crop window between blocks, and resampled the block below the full-colour gap, so DU's
offsets tell where DU put each block.

For every 1 mm slice in DU's range, the DU slices of its non-black photos are averaged and mapped into the
1 mm grid with the crop of the upper block, (y0, x0) = (43, 197) DU pixels. A 2D rigid transform of the
anatomy of the 1 mm slice relative to that DU image is then estimated:
    our(p) = DU(R(-theta) (p - C - d) + C)       p = (row, column) in 1 mm pixels, C = DU footprint centre
theta from a grid of rotations (phase-correlation peak, refined by a parabola), d by phase correlation of the
luma gradient at that theta. NCC of the luma over the DU footprint is reported before (identity) and
after. Every STEP-th slice (and all within 8 mm of a block boundary) is also refined by Powell on luma NCC, with and
without a scale, to check the phase-correlation estimate and whether DU changed scale.

d = (dy, dx) > 0: the anatomy of our slice lies down / right of DU's aligned position. To align a slice the
way DU did, move it by -d and rotate it by -theta about C.

Output: <cryo>/VHP-F_du_offsets.csv, <reports>/xc_du_offsets_VHP-F.png

Usage: python -I scripts/39_xc_du_offsets.py work/cryo reports"""
import json
import sys
import time
from pathlib import Path

import matplotlib
import nrrd
import numpy as np
import pandas as pd
from scipy import fft, ndimage, optimize

matplotlib.use("Agg")
import matplotlib.pyplot as plt

cryo, reports = Path(sys.argv[1]), Path(sys.argv[2])
SUBJ = "VHP-F"
DU = "work/du/F/Original Segmentation Masks and Aligned Scans-Slicer/Combined/VHF_combined_Full_VHF_Scan.nrrd"
K_OF_RANK = 5192                      # DU k = K_OF_RANK - rank
Y0, X0 = 43, 197                      # DU crop of the upper block, in 2x2-averaged IDC pixels
THETAS = np.arange(-2.5, 2.51, 0.5)   # degrees
STEP = 10                             # Powell refinement every STEP-th slice
BOUNDARIES = [1977.5, 2329.0]         # VHP-F block boundaries inside DU's range (NLM mm)
LUMA709 = np.array([0.2126, 0.7152, 0.0722], np.float32)

stem = cryo / f"{SUBJ}_xc_rgb_1mm"
meta = json.loads(stem.with_suffix(".json").read_text())
vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
NS, NR, NC = vol.shape[:3]
slices = pd.read_csv(stem.parent / f"{stem.name}_slices.csv")

hdr = pd.read_csv(cryo / "xc_headers.csv", usecols=["SeriesInstanceUID", "InstanceNumber", "SliceLocation"])
hdr = hdr[hdr.SeriesInstanceUID == meta["source_series_uid"]].sort_values("SliceLocation").reset_index(drop=True)
rank_of = dict(zip(hdr.InstanceNumber, hdr.index))

du, _ = nrrd.read(DU)                 # (i, j, k)
NI, NJ, NK = du.shape
print(f"{SUBJ}: 1 mm volume {vol.shape[:3]}, DU {du.shape}", flush=True)

# DU footprint in the 1 mm grid: our pixel r covers source rows 3r..3r+2 (centre 3r+1); DU-flipped row j
# covers source rows 2(Y0+j), +1 (centre 2(Y0+j)+0.5). So j = (3r+0.5)/2 - Y0, i = (3c+0.5)/2 - X0.
MARGIN = 12
r0 = int(np.ceil((2 * Y0 - 0.5) / 3)) + MARGIN
r1 = int(np.floor((2 * (Y0 + NJ - 1) - 0.5) / 3)) - MARGIN
c0 = int(np.ceil((2 * X0 - 0.5) / 3)) + MARGIN
c1 = int(np.floor((2 * (X0 + NI - 1) - 0.5) / 3)) - MARGIN
H, W = r1 - r0 + 1, c1 - c0 + 1
C = np.array([(H - 1) / 2, (W - 1) / 2])          # rotation centre, crop pixels
rr, cc = np.mgrid[0:H, 0:W].astype(np.float64)
win = np.outer(np.hanning(H), np.hanning(W)).astype(np.float32)
print(f"  DU footprint in the 1 mm grid: rows {r0}-{r1}, columns {c0}-{c1} ({H} x {W}); "
      f"centre row {r0 + C[0]:.1f}, column {c0 + C[1]:.1f}", flush=True)


def du_image(ks):
    """Mean of the DU slices ks, flipped in x to the IDC orientation: (NJ, NI) float32."""
    return np.mean([du[::-1, :, k].T for k in ks], axis=0).astype(np.float32)


def render(D, theta, scale=1.0, dy=0.0, dx=0.0):
    """D (flipped DU) seen in the crop of the 1 mm grid, rotated by theta (deg) and scaled about C, then
    shifted by (dy, dx): out(p) = D_1mm(R(-theta) (p - C - d) / scale + C)."""
    t = np.deg2rad(theta)
    y, x = rr - C[0] - dy, cc - C[1] - dx
    yq = (np.cos(t) * y + np.sin(t) * x) / scale + C[0]
    xq = (-np.sin(t) * y + np.cos(t) * x) / scale + C[1]
    j = (3 * (yq + r0) + 0.5) / 2 - Y0
    i = (3 * (xq + c0) + 0.5) / 2 - X0
    return ndimage.map_coordinates(D, [j, i], order=1, mode="constant", cval=np.nan)


def grad(a):
    a = np.nan_to_num(a, nan=float(np.nanmean(a)))
    return np.hypot(ndimage.sobel(a, 0), ndimage.sobel(a, 1)) * win


def phase_corr(a, b):
    """(dy, dx, peak): sub-pixel translation of b relative to a."""
    R = fft.rfft2(a).conj() * fft.rfft2(b)
    R /= np.abs(R) + 1e-6
    c = fft.irfft2(R, s=a.shape)
    y, x = np.unravel_index(np.argmax(c), c.shape)
    def sub(cm, c0_, cp):
        d = cm - 2 * c0_ + cp
        return 0.0 if d == 0 else 0.5 * (cm - cp) / d
    dy = y + sub(c[y - 1, x], c[y, x], c[(y + 1) % c.shape[0], x])
    dx = x + sub(c[y, x - 1], c[y, x], c[y, (x + 1) % c.shape[1]])
    dy = dy - c.shape[0] if dy > c.shape[0] / 2 else dy
    dx = dx - c.shape[1] if dx > c.shape[1] / 2 else dx
    return dy, dx, float(c[y, x])


def ncc(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    a, b = a[m] - a[m].mean(), b[m] - b[m].mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-9))


rows = []
t0 = time.time()
for _, s in slices.iterrows():
    ins = [int(v) for v in str(s.instance_numbers).split(";")]
    black = {int(v) for v in str(s.black_instance_numbers).split(";") if v not in ("", "nan")}
    ks = [K_OF_RANK - rank_of[n] for n in ins if n not in black and n in rank_of]
    ks = [k for k in ks if 0 <= k < NK]
    ks = [k for k in ks if du[:, :, k].std() > 1]                 # DU blanked some slices
    if not ks:
        continue
    k = int(s.slice)
    L = (vol[k, r0:r1 + 1, c0:c1 + 1].astype(np.float32) @ LUMA709)
    if L.max() < 8:
        continue
    D = du_image(ks)
    gL = grad(L)
    peaks = []
    for th in THETAS:
        peaks.append(phase_corr(grad(render(D, th)), gL))
    p = np.array([q[2] for q in peaks])
    b = int(np.argmax(p))
    th = THETAS[b]
    if 0 < b < len(THETAS) - 1:
        den = p[b - 1] - 2 * p[b] + p[b + 1]
        if den < 0:
            th += 0.5 * (p[b - 1] - p[b + 1]) / den * (THETAS[1] - THETAS[0])
    dy, dx, peak = phase_corr(grad(render(D, th)), gL)
    row = dict(slice=k, mm=int(s["mm"]), sl=s.slice_location, du_k=";".join(map(str, ks)),
               theta=th, dy=dy, dx=dx, peak=peak,
               ncc_identity=ncc(render(D, 0.0), L), ncc_rigid=ncc(render(D, th, 1.0, dy, dx), L))
    near = min(abs(s.slice_location - bb) for bb in BOUNDARIES) < 8
    if k % STEP == 0 or near:
        f = lambda q: -ncc(render(D, q[0], 1.0, q[1], q[2]), L)
        o = optimize.minimize(f, [th, dy, dx], method="Powell",
                              options=dict(xtol=1e-3, ftol=1e-6, maxfev=300))
        fs = lambda q: -ncc(render(D, q[0], q[3], q[1], q[2]), L)
        os_ = optimize.minimize(fs, [*o.x, 1.0], method="Powell",
                                options=dict(xtol=1e-4, ftol=1e-7, maxfev=400))
        row.update(p_theta=o.x[0], p_dy=o.x[1], p_dx=o.x[2], p_ncc=-o.fun,
                   s_theta=os_.x[0], s_dy=os_.x[1], s_dx=os_.x[2], s_scale=os_.x[3], s_ncc=-os_.fun)
    rows.append(row)
    if len(rows) % 100 == 0:
        print(f"  {len(rows)} slices, SL {s.slice_location:.2f}, {time.time() - t0:.0f} s", flush=True)

df = pd.DataFrame(rows)
out = cryo / f"{SUBJ}_du_offsets.csv"
df.to_csv(out, index=False, float_format="%.4f")
print(f"wrote {out}: {len(df)} slices, {time.time() - t0:.0f} s")

edges = [-np.inf, *BOUNDARIES, np.inf]
df["block"] = np.searchsorted(BOUNDARIES, df.sl)
for bl, g in df.groupby("block"):
    q = g[g.ncc_rigid > 0.9]
    print(f"block {bl}: SL {g.sl.min():.2f}-{g.sl.max():.2f}, {len(g)} slices ({len(q)} with NCC > 0.9)")
    for c in ["theta", "dy", "dx", "ncc_identity", "ncc_rigid", "p_theta", "p_dy", "p_dx", "s_scale"]:
        if c in q and q[c].notna().any():
            v = q[c].dropna()
            print(f"   {c:>13}: median {v.median():+.3f}  IQR {v.quantile(.25):+.3f} .. {v.quantile(.75):+.3f}"
                  f"  min {v.min():+.3f} max {v.max():+.3f}")

fig, ax = plt.subplots(5, 1, figsize=(14, 14), sharex=True)
ax[0].plot(df.sl, df.dy, ".", ms=2, label="dy (phase corr.)")
ax[0].plot(df.sl, df.p_dy, "x", ms=3, label="dy (Powell)")
ax[1].plot(df.sl, df.dx, ".", ms=2, label="dx (phase corr.)")
ax[1].plot(df.sl, df.p_dx, "x", ms=3, label="dx (Powell)")
ax[2].plot(df.sl, df.theta, ".", ms=2, label="theta (grid + parabola)")
ax[2].plot(df.sl, df.p_theta, "x", ms=3, label="theta (Powell)")
ax[3].plot(df.sl, df.s_scale, "x", ms=3, label="scale (Powell with scale)")
ax[4].plot(df.sl, df.ncc_identity, ".", ms=2, color="0.6", label="identity")
ax[4].plot(df.sl, df.ncc_rigid, ".", ms=2, color="C2", label="rigid")
for a_, lab in zip(ax, ["dy (1 mm px)", "dx (1 mm px)", "theta (deg)", "scale", "luma NCC"]):
    a_.set_ylabel(lab); a_.grid(alpha=0.3); a_.legend(fontsize=8, loc="upper right")
    for bb in BOUNDARIES:
        a_.axvline(bb, color="r", lw=0.6)
ax[0].set_ylim(-6, 6); ax[1].set_ylim(-6, 6); ax[2].set_ylim(-2.5, 2.5)
ax[4].set_ylim(0.5, 1.0); ax[4].set_xlabel("SliceLocation (NLM mm)")
fig.suptitle(f"{SUBJ}: our 1 mm slice relative to DU's aligned slice (upper-block crop as identity)")
fig.tight_layout()
reports.mkdir(parents=True, exist_ok=True)
fig.savefig(reports / f"xc_du_offsets_{SUBJ}.png", dpi=70)
print(f"wrote {reports / f'xc_du_offsets_{SUBJ}.png'}")
