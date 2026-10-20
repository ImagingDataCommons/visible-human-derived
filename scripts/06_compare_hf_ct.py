"""Compare the BoneHub/DU "aligned" whole-body CT (CT/Image/*.nii.gz on
HuggingFace) with the volume stitched from IDC in 04_stitch.py.

Both are put on the IDC stitched grid (0.9375 mm in-plane, 1 mm slices, slice 0
at the vertex): the HF z axis runs feet->head, so it is reversed; the female HF
volume (0.7227 mm in-plane) is resampled to 0.9375 mm. A global integer shift
is found by phase correlation on 4x-downsampled volumes, then refined for 5 mm
slabs every 10 mm along the body (search +-3 slices, +-4 px), which shows whether
the two volumes were assembled from the series in the same way."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from hfct import crop_pair, load_hf, ncc

hfdir, ours, outdir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
outdir.mkdir(parents=True, exist_ok=True)
PAIRS = {"VHP-M": "01_Male", "VHP-F": "02_Female"}
def norm(a, lo, hi):
    return np.clip(a, lo, hi)


def down(a, f=4):
    s = [d // f * f for d in a.shape]
    a = a[:s[0], :s[1], :s[2]]
    return a.reshape(s[0] // f, f, s[1] // f, f, s[2] // f, f).mean((1, 3, 5))


def phase_corr(a, b):
    """Integer shift d such that a[x] ~ b[x - d] (zero-padded to avoid wrap)."""
    shape = [x + y for x, y in zip(a.shape, b.shape)]
    A = np.fft.rfftn(a - a.mean(), shape, axes=(0, 1, 2))
    B = np.fft.rfftn(b - b.mean(), shape, axes=(0, 1, 2))
    R = A * np.conj(B)
    r = np.fft.irfftn(R / (np.abs(R) + 1e-6), shape, axes=(0, 1, 2))
    d = np.array(np.unravel_index(np.argmax(r), shape))
    return np.where(d > np.array(shape) // 2, d - np.array(shape), d)


rows = []
for tag, hfname in PAIRS.items():
    b = nib.load(ours / f"{tag}_wholebody_ct.nii.gz")
    a_ours = norm(np.asarray(b.dataobj).astype(np.float32), -1000, 1500)
    hf, sp = load_hf(hfdir / f"{hfname}.nii.gz")
    hf = norm(hf, 0, 2500)
    print(tag, "ours", a_ours.shape, "hf", hf.shape, f"(hf in-plane {sp:.4f} mm)")

    d0 = phase_corr(down(a_ours), down(hf)) * 4
    # refine global shift at full resolution on a strided subsample
    best = None
    for dx in range(-4, 5):
        for dy in range(-4, 5):
            for dz in range(-4, 5):
                d = d0 + (dx, dy, dz)
                p, q = crop_pair(a_ours, hf, d)
                v = ncc(p[::3, ::3, ::7], q[::3, ::3, ::7])
                if best is None or v > best[0]:
                    best = (v, d)
    g_ncc, g = best
    print(f"  global shift ours[x] ~ hf[x - d], d = {g.tolist()} (x, y, z voxels), NCC {g_ncc:.3f}")

    # per-slab refinement
    for z in range(0, a_ours.shape[2] - 5, 10):
        zh = z - g[2]
        if zh < 3 or zh + 8 > hf.shape[2]:
            continue
        sl = a_ours[:, :, z:z + 5]
        if sl.std() < 50:
            continue
        best = None
        for dz in range(-3, 4):
            for dy in range(-4, 5):
                for dx in range(-4, 5):
                    d = (g[0] + dx, g[1] + dy)
                    p, q = crop_pair(sl, hf[:, :, zh + dz:zh + dz + 5], (*d, 0))
                    v = ncc(p[::2, ::2], q[::2, ::2])
                    if best is None or v > best[0]:
                        best = (v, dx, dy, dz)
        v0 = ncc(*crop_pair(sl, hf[:, :, zh:zh + 5], (g[0], g[1], 0)))
        rows.append(dict(subject=tag, z=z, ncc_global=round(v0, 4), ncc_best=round(best[0], 4),
                         ddx=best[1], ddy=best[2], ddz=best[3]))

    # figure: coronal/sagittal, ours vs HF (shifted), and difference
    p, q = crop_pair(a_ours, hf, g)
    q = (q - q.mean()) / q.std() * p.std() + p.mean()
    cx, cy = p.shape[0] // 2, p.shape[1] // 2
    fig, ax = plt.subplots(1, 6, figsize=(18, 10))
    for k, (img, t) in enumerate([(p[:, cy, :], "IDC stitched, coronal"),
                                  (q[:, cy, :], "HF, coronal"),
                                  (p[:, cy, :] - q[:, cy, :], "difference"),
                                  (p[cx, :, :], "IDC stitched, sagittal"),
                                  (q[cx, :, :], "HF, sagittal"),
                                  (p[cx, :, :] - q[cx, :, :], "difference")]):
        diff = "difference" in t
        ax[k].imshow(img.T, cmap="RdBu" if diff else "gray", aspect=1,
                     vmin=-800 if diff else -200, vmax=800 if diff else 1200)
        ax[k].set_title(t, fontsize=9); ax[k].axis("off")
    fig.suptitle(f"{tag}: IDC stitched vs HF aligned CT, shift d={g.tolist()}, NCC {g_ncc:.3f}")
    fig.tight_layout(); fig.savefig(outdir / f"{tag}_ct_vs_hf.png", dpi=80); plt.close(fig)

with open(outdir / "ct_vs_hf_slabs.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
