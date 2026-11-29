"""Match the sampled IDC full-colour cryosection slices (31_xc_sample.py) to the DU cryosection stack.

For each sampled IDC slice, find the DU slice k, the in-plane flip and the translation at which the
DU slice best matches the IDC image, by normalized cross-correlation (NCC):
  1. coarse: both images block-averaged to about 2.7 mm (IDC 8x; DU F 4x, M 8x), every DU slice
     (VHP-F every 3rd), 4 flips, all translations that keep the DU slice inside the IDC image;
  2. fine: at the DU resolution (IDC F block-averaged 2x, at all 4 block phases; IDC M as is),
     around the coarse result.
The IDC image is reduced to one channel as luminance (0.299 R + 0.587 G + 0.114 B) for matching.
At the fine match, the DU values are regressed on R, G, B to see how DU made one channel.

The model: DU[j, i] (j = DU y index, i = DU x index, slice k) ~ IDC_r[y0 + j, x0 + i] after the
flip, where IDC_r is the IDC image at the DU resolution, x0, y0 in IDC_r pixels, and for
VHP-F (py, px) is the 2x2 block phase in full-resolution IDC pixels.

Output: <cryo>/<SUBJ>_xc_sample_match.csv

Usage: python -I scripts/32_xc_match.py work/cryo VHP-F"""
import sys
from pathlib import Path

import nrrd
import numpy as np
import pandas as pd
import pydicom
from scipy import fft

cryo, subj = Path(sys.argv[1]), sys.argv[2]
DU = {"VHP-F": "work/du/F/Original Segmentation Masks and Aligned Scans-Slicer/Combined/VHF_combined_Full_VHF_Scan.nrrd",
      "VHP-M": "work/du/M/Original Segmentation Masks and Aligned Scans-Slicer/Full/VHM_Full_FULL_VHM_Scan.nrrd"}
# (IDC block factor to DU resolution, coarse IDC block, coarse DU block, coarse DU slice step)
P = {"VHP-F": (2, 8, 4, 3), "VHP-M": (1, 8, 8, 1)}[subj]
R_DU, B_IDC, B_DU, KSTEP = P
FLIPS = ["none", "x", "y", "xy"]
LUMA = np.array([0.299, 0.587, 0.114], np.float32)


def block(a, b):
    """Block-average the first two axes of a by b (trailing remainder dropped)."""
    h, w = a.shape[0] // b * b, a.shape[1] // b * b
    a = a[:h, :w].astype(np.float32)
    return a.reshape(h // b, b, w // b, b, *a.shape[2:]).mean(axis=(1, 3))


def flip(t, f):
    """Flip a DU slice image (rows j, cols i)."""
    return t[::-1 if "y" in f else 1, ::-1 if "x" in f else 1]


def box(a, h, w):
    """Sums of a over every h x w window (valid positions)."""
    c = np.zeros((a.shape[0] + 1, a.shape[1] + 1), np.float64)
    c[1:, 1:] = a.cumsum(0).cumsum(1)
    return c[h:, w:] - c[:-h, w:] - c[h:, :-w] + c[:-h, :-w]


def ncc_map(img, tmpl_fft, tnorm, h, w):
    """NCC of templates (rfft2 of zero-mean templates padded to img.shape, shape (K, H, W//2+1))
    at every valid position: (K, H-h+1, W-w+1)."""
    H, W = img.shape
    num = fft.irfft2(fft.rfft2(img)[None] * np.conj(tmpl_fft), s=(H, W), workers=-1)[:, :H - h + 1, :W - w + 1]
    var = box(img.astype(np.float64) ** 2, h, w) - box(img, h, w) ** 2 / (h * w)
    den = np.sqrt(np.maximum(var, 1e-6))[None] * tnorm[:, None, None]
    return num / den


def templates(slices, shape):
    """Zero-mean templates, their norms and their padded rfft2."""
    t = slices - slices.mean(axis=(1, 2), keepdims=True)
    norm = np.sqrt((t ** 2).sum(axis=(1, 2)))
    pad = np.zeros((len(t), *shape), np.float32)
    pad[:, :t.shape[1], :t.shape[2]] = t
    return fft.rfft2(pad, workers=-1), norm


vol, hdr = nrrd.read(DU[subj])                     # (i, j, k)
NI, NJ, NK = vol.shape
print(f"{subj}: DU {vol.shape}", flush=True)
ks_coarse = np.arange(0, NK, KSTEP)
du_coarse = np.stack([block(vol[:, :, k].T, B_DU) for k in ks_coarse])   # (K, j, i)
nonblank = du_coarse.std(axis=(1, 2)) > 1
print(f"  coarse DU slices {len(ks_coarse)}, blank {np.sum(~nonblank)}", flush=True)

files = sorted((cryo / "sample" / subj).glob("*.dcm"), key=lambda f: int(f.stem))
rows = []
for f in files:
    ds = pydicom.dcmread(f)
    rgb = ds.pixel_array                                   # (rows, cols, 3) uint8
    luma = rgb.astype(np.float32) @ LUMA
    img_c = block(luma, B_IDC)
    best = (-2, None)
    for fl in FLIPS:
        tf, tn = templates(np.stack([flip(t, fl) for t in du_coarse]), img_c.shape)
        tn[~nonblank] = np.inf
        h, w = du_coarse.shape[1:]
        m = ncc_map(img_c, tf, tn, h, w)
        idx = np.unravel_index(np.argmax(m), m.shape)
        if m[idx] > best[0]:
            best = (float(m[idx]), (fl, int(ks_coarse[idx[0]]), int(idx[1]), int(idx[2])))
    ncc_c, (fl, k0, y0c, x0c) = best
    # fine: DU resolution
    sc = B_IDC // R_DU                                     # IDC_r pixels per coarse IDC pixel
    fine = (-2, None)
    phases = [(0, 0), (0, 1), (1, 0), (1, 1)] if R_DU == 2 else [(0, 0)]
    kr = range(max(0, k0 - 2 * KSTEP - 2), min(NK, k0 + 2 * KSTEP + 3))
    t_fine = np.stack([flip(vol[:, :, k].T.astype(np.float32), fl) for k in kr])
    h, w = t_fine.shape[1:]
    for py, px in phases:
        img_r = block(luma[py:, px:], R_DU) if R_DU > 1 else luma
        ys, xs = max(0, y0c * sc - 2 * sc), max(0, x0c * sc - 2 * sc)
        win = img_r[ys:ys + h + 4 * sc, xs:xs + w + 4 * sc]
        if win.shape[0] < h or win.shape[1] < w:
            continue
        tf, tn = templates(t_fine, win.shape)
        tn[tn < 1] = np.inf
        m = ncc_map(win, tf, tn, h, w)
        idx = np.unravel_index(np.argmax(m), m.shape)
        if m[idx] > fine[0]:
            fine = (float(m[idx]), (kr[idx[0]], ys + int(idx[1]), xs + int(idx[2]), py, px))
    ncc_f, (k, y0, x0, py, px) = fine
    # channel regression at the fine match
    rgb_r = block(rgb[py:, px:], R_DU) if R_DU > 1 else rgb.astype(np.float32)
    patch = rgb_r[y0:y0 + h, x0:x0 + w]
    du = flip(vol[:, :, k].T.astype(np.float32), fl)            # DU in IDC orientation
    X = np.c_[patch.reshape(-1, 3), np.ones(h * w)]
    coef, *_ = np.linalg.lstsq(X, du.reshape(-1), rcond=None)
    pred = X @ coef
    r2 = 1 - ((du.reshape(-1) - pred) ** 2).sum() / ((du - du.mean()) ** 2).sum()
    rows.append(dict(InstanceNumber=int(f.stem), SliceLocation=float(ds.SliceLocation),
                     SOPInstanceUID=ds.SOPInstanceUID, flip=fl, k=k, y0=y0, x0=x0, py=py, px=px,
                     ncc_coarse=round(ncc_c, 4), ncc_fine=round(ncc_f, 4), k_coarse=k0,
                     cR=coef[0], cG=coef[1], cB=coef[2], c0=coef[3], r2_rgb=round(r2, 4)))
    print(f"  {f.stem:>6} SL {float(ds.SliceLocation):8.3f}  flip {fl:4s} k {k:5d}  y0 {y0:4d} x0 {x0:4d} "
          f"phase {py}{px}  ncc {ncc_c:.3f} -> {ncc_f:.4f}  RGB {coef[0]:.3f} {coef[1]:.3f} {coef[2]:.3f} "
          f"{coef[3]:+.1f} R2 {r2:.3f}", flush=True)

out = cryo / f"{subj}_xc_sample_match.csv"
pd.DataFrame(rows).to_csv(out, index=False)
print(f"wrote {out}")
