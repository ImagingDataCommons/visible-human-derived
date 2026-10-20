"""At every junction between consecutive series of a subject, find (a) which
slice offset best matches the anatomy across the junction, (b) whether the
lower series needs a left-right flip, and (c) the in-plane translation.
Matching uses normalized cross-correlation of 2D slices after FFT-based
translation search."""
import sys
from pathlib import Path

import numpy as np

work = Path(sys.argv[1])
JUNCTIONS = {
    "VHP-F": ["1.3.6.1.4.1.5962.1.3.370.2.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.371.2.1672334394.26545"],
    "VHP-M": ["1.3.6.1.4.1.5962.1.3.32.4.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.34.3.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.646.2.1672334394.26545"],
}


def prep(a):
    a = np.clip(a.astype(np.float32), -300, 1200)
    return a - a.mean()


def best_shift(a, b):
    """Translation (dy, dx) maximizing NCC of b shifted onto a, and that NCC."""
    A, B = prep(a), prep(b)
    pad = [(0, s) for s in A.shape]
    Fa, Fb = np.fft.rfft2(np.pad(A, pad)), np.fft.rfft2(np.pad(B, pad))
    cc = np.fft.irfft2(Fa * np.conj(Fb), s=np.pad(A, pad).shape)
    dy, dx = np.unravel_index(np.argmax(cc), cc.shape)
    H, W = cc.shape
    dy = dy - H if dy > H // 2 else dy
    dx = dx - W if dx > W // 2 else dx
    bs = np.roll(np.roll(B, dy, 0), dx, 1)
    ncc = float((A * bs).sum() / np.sqrt((A ** 2).sum() * (bs ** 2).sum()))
    return int(dy), int(dx), ncc


def load(uid):
    return np.load(work / f"{uid}.npy", mmap_mode="r"), np.load(work / f"{uid}.meta.npy", allow_pickle=True).item()


for subj, uids in JUNCTIONS.items():
    for up, lo in zip(uids, uids[1:]):
        U, mu = load(up)
        L, ml = load(lo)
        print(f"== {subj}: {up.split('.')[-3]}.{up.split('.')[-2]} SL..{mu['sl'][-1]:.0f} ({mu['pp']}) -> "
              f"{lo.split('.')[-3]}.{lo.split('.')[-2]} SL{ml['sl'][0]:.0f}.. ({ml['pp']})")
        a = U[-1]
        for flip in (False, True):
            res = []
            for k in range(0, 40, 1):  # lower slice k vs last upper slice
                b = L[k][:, ::-1] if flip else L[k]
                res.append((k, *best_shift(a, b)))
            k, dy, dx, ncc = max(res, key=lambda r: r[3])
            print(f"  flipLR={flip!s:5}  last-upper vs lower[k]: best k={k} (SL {ml['sl'][k]:.0f}) "
                  f"ncc={ncc:.3f} shift(dy,dx)=({dy},{dx}) px;  ncc@k=0: {res[0][3]:.3f}")
        # reverse direction: first lower slice vs upper slices near the end
        b = L[0]
        res = [(k, *best_shift(U[-1 - k], b)) for k in range(0, 40)]
        k, dy, dx, ncc = max(res, key=lambda r: r[3])
        print(f"  first-lower vs upper[-1-k]: best k={k} (SL {mu['sl'][-1-k]:.0f}) ncc={ncc:.3f} shift=({dy},{dx})")
        # within-series reference: adjacent-slice NCC inside the upper series
        print(f"  reference adjacent-slice ncc inside upper: {best_shift(U[-2], U[-1])[2]:.3f}, "
              f"inside lower: {best_shift(L[0], L[1])[2]:.3f}")
