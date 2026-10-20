"""Shared helpers for comparing the HF (DU aligned) CT with the IDC stitch."""
import nibabel as nib
import numpy as np
from scipy import ndimage

SPACING = 0.9375  # mm, in-plane spacing of the IDC stitch (vhp.SPACING)


def load_hf(path):
    im = nib.load(path)
    a = np.asarray(im.dataobj)
    a = a.view(np.int16) if a.max() > 32767 else a  # a few wrapped negatives
    a = a.astype(np.float32)[:, :, ::-1]            # head first, like ours
    sp = float(im.header.get_zooms()[0])
    if abs(sp - SPACING) > 1e-4:
        n = [int(round(a.shape[k] * sp / SPACING)) for k in (0, 1)]
        out = np.empty((n[0], n[1], a.shape[2]), np.float32)
        ii, jj = np.meshgrid(np.arange(n[0]) * SPACING / sp,
                             np.arange(n[1]) * SPACING / sp, indexing="ij")
        for z in range(a.shape[2]):
            out[:, :, z] = ndimage.map_coordinates(a[:, :, z], [ii, jj], order=1)
        a = out
    return a, sp


def ncc(a, b):
    a = a - a.mean(); b = b - b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-9))


def crop_pair(a, b, d):
    """Overlapping parts of a[x] and b[x - d]."""
    sa, sb = [], []
    for n, m, k in zip(a.shape, b.shape, d):
        lo, hi = max(0, k), min(n, m + k)
        sa.append(slice(lo, hi)); sb.append(slice(lo - k, hi - k))
    return a[tuple(sa)], b[tuple(sb)]
