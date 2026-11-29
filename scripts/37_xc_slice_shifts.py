"""Survey the in-plane misalignment of the 1 mm colour cryosection stack (33_xc_downsample.py): for each pair
of neighbouring slices, estimate the translation that best aligns slice k+1 to slice k by phase correlation.

Two images are compared, each the gradient magnitude of the luma under a mask:
  body  tissue (R > B + 15, not dark), inside the ice block's bounding box: the anatomy
  ice   the blue ice of the block (B > R + 10): the block itself
The ruler and the label tag lie outside the ice block and stay fixed relative to the camera, so they are
excluded by the bounding box. Black slices are skipped (their pairs are NaN).

Output: <reports>/xc_slice_shifts_<SUBJ>.csv   per pair: dx, dy (pixels; +dx = slice k+1 content is to the
                                               right of slice k), phase-correlation peak, NCC of the body
                                               gradient before and after the shift
        <reports>/xc_slice_shifts_<SUBJ>.png   shifts and their running sums against SliceLocation

Usage: python -I scripts/37_xc_slice_shifts.py work/cryo VHP-M reports"""
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy import fft, ndimage

matplotlib.use("Agg")
import matplotlib.pyplot as plt

cryo, subj, reports = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
stem = cryo / f"{subj}_xc_rgb_1mm"
meta = json.loads(stem.with_suffix(".json").read_text())
vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
NS, NR, NC = vol.shape[:3]
sl = np.array(meta["slice_location"])
win = np.outer(np.hanning(NR), np.hanning(NC)).astype(np.float32)


def images(k):
    """(body gradient, ice gradient, body mask) of slice k, or None for a black slice."""
    s = vol[k].astype(np.float32)
    if s.max() < 8:
        return None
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
    grad = np.hypot(ndimage.sobel(luma, 0), ndimage.sobel(luma, 1))
    ice_d = ndimage.binary_dilation(ice, iterations=2) & box
    return grad * body * win, grad * ice_d * win, body


def phase_corr(a, b):
    """(dy, dx, peak): sub-pixel translation of b relative to a."""
    A, B = fft.rfft2(a), fft.rfft2(b)
    R = A.conj() * B
    R /= np.abs(R) + 1e-6
    c = fft.irfft2(R, s=a.shape)
    y, x = np.unravel_index(np.argmax(c), c.shape)
    peak = float(c[y, x])
    def sub(cm, c0, cp):
        d = cm - 2 * c0 + cp
        return 0.0 if d == 0 else 0.5 * (cm - cp) / d
    dy = y + sub(c[y - 1, x], c[y, x], c[(y + 1) % c.shape[0], x])
    dx = x + sub(c[y, x - 1], c[y, x], c[y, (x + 1) % c.shape[1]])
    dy = dy - c.shape[0] if dy > c.shape[0] / 2 else dy
    dx = dx - c.shape[1] if dx > c.shape[1] / 2 else dx
    return dy, dx, peak


def ncc(a, b, m):
    a, b = a[m], b[m]
    a = a - a.mean(); b = b - b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-9))


rows = []
prev = images(0)
for k in range(NS - 1):
    cur = images(k + 1)
    row = dict(k=k, sl=sl[k], sl_next=sl[k + 1])
    if prev is not None and cur is not None and prev[2].sum() > 500 and cur[2].sum() > 500:
        by, bx, bp = phase_corr(prev[0], cur[0])
        iy, ix, ip = phase_corr(prev[1], cur[1])
        m = prev[2] & cur[2]
        shifted = ndimage.shift(cur[0], (-by, -bx), order=1)
        row.update(dx_body=bx, dy_body=by, peak_body=bp, dx_ice=ix, dy_ice=iy, peak_ice=ip,
                   ncc_before=ncc(prev[0], cur[0], m), ncc_after=ncc(prev[0], shifted, m))
    rows.append(row)
    prev = cur
    if k % 200 == 0:
        print(f"  {subj}: pair {k} of {NS - 1}", flush=True)

df = pd.DataFrame(rows)
reports.mkdir(parents=True, exist_ok=True)
df.to_csv(reports / f"xc_slice_shifts_{subj}.csv", index=False, float_format="%.4f")

fig, ax = plt.subplots(4, 1, figsize=(14, 13), sharex=True)
for v, c in [("body", "C3"), ("ice", "C0")]:
    ax[0].plot(df.sl, df[f"dx_{v}"], ".", ms=2, color=c, label=v)
    ax[1].plot(df.sl, df[f"dy_{v}"], ".", ms=2, color=c, label=v)
    ax[2].plot(df.sl, df[f"dx_{v}"].fillna(0).cumsum(), color=c, label=f"x, {v}")
    ax[2].plot(df.sl, df[f"dy_{v}"].fillna(0).cumsum(), "--", color=c, label=f"y, {v}")
ax[3].plot(df.sl, df.ncc_before, ".", ms=2, color="0.6", label="before")
ax[3].plot(df.sl, df.ncc_after, ".", ms=2, color="C2", label="after body shift")
ax[0].set_ylabel("dx per slice (px)"); ax[1].set_ylabel("dy per slice (px)")
ax[2].set_ylabel("running sum (px)"); ax[3].set_ylabel("NCC body gradient")
for a_ in ax[:2]:
    a_.set_ylim(-6, 6)
for a_ in ax:
    a_.legend(fontsize=8, loc="upper right"); a_.grid(alpha=0.3)
ax[3].set_xlabel("SliceLocation (NLM mm)")
fig.suptitle(f"{subj}: shift of slice k+1 relative to slice k ({meta['pixel_spacing']:g} mm pixels)")
fig.tight_layout(); fig.savefig(reports / f"xc_slice_shifts_{subj}.png", dpi=70)

big = df[(df.dx_body.abs() > 1.5) | (df.dy_body.abs() > 1.5)]
print(f"{subj}: {len(df)} pairs; |shift| > 1.5 px at {len(big)} pairs:")
print(big[["k", "sl", "dx_body", "dy_body", "peak_body", "dx_ice", "dy_ice", "ncc_before", "ncc_after"]]
      .round(2).to_string(index=False))
print("median |dx|, |dy| body:", df.dx_body.abs().median().round(3), df.dy_body.abs().median().round(3),
      "| ice:", df.dx_ice.abs().median().round(3), df.dy_ice.abs().median().round(3))
