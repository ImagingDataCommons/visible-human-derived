"""Exploratory (2026-11-28), not part of the pipeline. Hypothesis test for the VHP-F lower-leg block (below the full-colour gap at SL 2329):
(a) DU slices are an affine-transformed version of the full-colour slices;
(b) DU slices come from the 70 mm film series.
For each test slice: fit a 2D affine (DU pixel (j, i) -> source pixel (r, c)) maximizing NCC, search DU k
around the sampled match, report NCC and the affine decomposition.
Needs the samples from 31_xc_sample.py (full colour, and film --at 2402 2502 2602) and the match CSV of
32_xc_match.py. Results of the 2026-11-28 run: PLAN.md, "Lower-block hypothesis test".
Usage: python -I scripts/xc_block_test.py .   (from the repository root)"""
import sys
from pathlib import Path

import nrrd
import numpy as np
import pandas as pd
import pydicom
from scipy import fft, ndimage, optimize

repo = Path(sys.argv[1])
cryo = repo / "work/cryo"
DU = repo / "work/du/F/Original Segmentation Masks and Aligned Scans-Slicer/Combined/VHF_combined_Full_VHF_Scan.nrrd"
vol, _ = nrrd.read(str(DU))
NI, NJ, NK = vol.shape
W709 = np.array([0.2126, 0.7152, 0.0722], np.float32)
match = pd.read_csv(cryo / "VHP-F_xc_sample_match.csv")
hdr = pd.read_csv(cryo / "xc_headers.csv")
film = hdr[(hdr.PatientID == "VHP-F") & (hdr.SeriesDescription == "70mm film - digitized")]


def du(k):
    return vol[:, :, k].T.astype(np.float32)          # (j, i)


def ncc(a, b, m=None):
    if m is not None:
        a, b = a[m], b[m]
    a = a - a.mean(); b = b - b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))


def sample(src, A, t, J, I):
    r = A[0, 0] * J + A[0, 1] * I + t[0]
    c = A[1, 0] * J + A[1, 1] * I + t[1]
    return ndimage.map_coordinates(src, [r, c], order=1, mode="constant", cval=0)


def fit_affine(src, d, A0, t0, step=2):
    """Maximize NCC of src sampled at A (j, i) + t against d, on every step-th DU pixel."""
    J, I = np.mgrid[0:d.shape[0]:step, 0:d.shape[1]:step].astype(np.float64)
    dd = d[::step, ::step]
    cj, ci = d.shape[0] / 2, d.shape[1] / 2           # parametrize about the DU centre
    s0 = np.abs(A0).max()
    def unpack(p):
        A = A0 + s0 * np.array([[p[0], p[1]], [p[2], p[3]]]) * 0.01
        tc = A0 @ [cj, ci] + t0 + p[4:6]
        return A, tc - A @ [cj, ci]
    def cost(p):
        A, t = unpack(p)
        return -ncc(sample(src, A, t, J, I), dd)
    best = optimize.minimize(cost, np.zeros(6), method="Powell",
                             options=dict(xtol=1e-3, ftol=1e-6, maxfev=4000))
    A, t = unpack(best.x)
    return A, t, -best.fun


def describe(A):
    U, S, Vt = np.linalg.svd(A)
    R = U @ Vt
    ang = np.degrees(np.arctan2(R[1, 0], R[0, 0]))
    return f"scales {S[0]:.4f} {S[1]:.4f}  det {np.linalg.det(A):+.3f}  rot/refl angle {ang:+.2f} deg"


def best_k(src, A, t, k0, span=10):
    J, I = np.mgrid[0:NJ:2, 0:NI:2].astype(np.float64)
    s = sample(src, A, t, J, I)
    scores = {k: ncc(s, du(k)[::2, ::2]) for k in range(max(0, k0 - span), min(NK, k0 + span + 1))}
    k = max(scores, key=scores.get)
    return k, scores


def run(name, src, A0, t0, k0):
    d = du(k0)
    J, I = np.mgrid[0:NJ, 0:NI].astype(np.float64)
    n0 = ncc(sample(src, A0, t0, J, I), d)
    A, t, _ = fit_affine(src, d, A0, t0, step=3)
    k, sc = best_k(src, A, t, k0)
    A, t, _ = fit_affine(src, du(k), A, t, step=2)
    k2, sc = best_k(src, A, t, k)
    if k2 != k:
        k = k2
        A, t, _ = fit_affine(src, du(k), A, t, step=2)
    n1 = ncc(sample(src, A, t, J, I), du(k))
    srt = sorted(sc.items(), key=lambda x: -x[1])[:4]
    print(f"  {name}: k {k0} -> {k}; NCC start {n0:.4f} -> affine {n1:.4f}; {describe(A)}; "
          f"t ({t[0]:.1f}, {t[1]:.1f}); top k {[(kk, round(v, 4)) for kk, v in srt]}", flush=True)
    return A, t, k, n1


def coarse_film(src, d, zooms):
    """Template-match the DU slice in the film image resampled to the DU pixel size, over zoom and flips.
    Returns an initial (A, t) for DU (j, i) -> film (r, c)."""
    best = (-2, None)
    for z in zooms:                                    # film pixels per DU pixel
        f = 1 / z
        img = ndimage.zoom(ndimage.uniform_filter(src, size=max(1, int(round(z)))), f, order=1)
        for fl in ["none", "x", "y", "xy"]:
            t = d[::-1 if "y" in fl else 1, ::-1 if "x" in fl else 1]
            H, W = img.shape; h, w = t.shape
            if h > H or w > W:
                continue
            tz = t - t.mean()
            num = fft.irfft2(fft.rfft2(img) * np.conj(fft.rfft2(tz, s=(H, W))), s=(H, W))[:H - h + 1, :W - w + 1]
            c = np.zeros((H + 1, W + 1)); c[1:, 1:] = img.cumsum(0).cumsum(1)
            c2 = np.zeros((H + 1, W + 1)); c2[1:, 1:] = (img.astype(np.float64) ** 2).cumsum(0).cumsum(1)
            bs = lambda c: c[h:, w:] - c[:-h, w:] - c[h:, :-w] + c[:-h, :-w]
            var = bs(c2) - bs(c) ** 2 / (h * w)
            m = num / np.sqrt(np.maximum(var, 1e-6)) / np.sqrt((tz ** 2).sum())
            y, x = np.unravel_index(np.argmax(m), m.shape)
            if m[y, x] > best[0]:
                best = (float(m[y, x]), (z, fl, y, x))
    n, (z, fl, y, x) = best
    sy = -z if "y" in fl else z
    sx = -z if "x" in fl else z
    A = np.diag([sy, sx])
    t = np.array([(y + (NJ - 1 if "y" in fl else 0)) * z, (x + (NI - 1 if "x" in fl else 0)) * z])
    print(f"    film coarse: zoom {z:.3f} flip {fl} at ({y}, {x}) NCC {n:.4f}", flush=True)
    return A, t


for sl in [2402.0, 2502.0, 2602.0]:
    r = match[np.isclose(match.SliceLocation, sl)].iloc[0]
    print(f"SL {sl}: sampled match k {r.k}, (y0, x0) ({r.y0}, {r.x0}), phase ({r.py}, {r.px}), NCC {r.ncc_fine}", flush=True)
    # (a) full colour, box-filtered to emulate 2x2 averaging, DU (j, i) -> full-res (r, c)
    fc = pydicom.dcmread(cryo / f"sample/VHP-F/{int(r.InstanceNumber)}.dcm").pixel_array.astype(np.float32) @ W709
    fcs = ndimage.uniform_filter(fc, size=2, origin=-1)  # mean of [r, r+1] x [c, c+1]
    A0 = np.array([[2.0, 0], [0, -2.0]])
    t0 = np.array([2 * r.y0 + r.py, 2 * (r.x0 + NI - 1) + r.px])
    run("(a) full colour", fcs, A0, t0, int(r.k))
    # (b) film
    fr = film[np.isclose(film.SliceLocation, sl, atol=0.01)].iloc[0]
    fm = pydicom.dcmread(cryo / f"sample/VHP-F_film/{int(fr.InstanceNumber)}.dcm").pixel_array.astype(np.float32) @ W709
    fms = ndimage.uniform_filter(fm, size=5)
    A0f, t0f = coarse_film(fms, du(int(r.k)), np.arange(4.30, 4.96, 0.05))
    run("(b) film", fms, A0f, t0f, int(r.k))
