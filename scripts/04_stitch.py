"""Stitch the 1 mm CT series of a VHP subject into one whole-body volume.

Body axis: SliceLocation (original NLM image number, 1 mm apart, contiguous
across series; verified in 03_junctions.py). In-plane: each series is already
resampled to 0.9375 mm (02_inspect_series.py); consecutive series are aligned
by the integer-pixel translation that best matches the two slices adjacent
across the junction (no left-right flip is needed). Output geometry is that of
the first (head-first) series, so x, y, z are its patient coordinates."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from vhp import SPACING

work, outdir = Path(sys.argv[1]), Path(sys.argv[2])
outdir.mkdir(parents=True, exist_ok=True)
SERIES = {
    "VHP-F": ["1.3.6.1.4.1.5962.1.3.370.2.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.371.2.1672334394.26545"],
    "VHP-M": ["1.3.6.1.4.1.5962.1.3.32.4.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.34.3.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.646.2.1672334394.26545"],
}


def prep(a):
    a = np.clip(a.astype(np.float32), -300, 1200)
    return a - a.mean()


def shift_to_match(a, b):
    """Integer (dy, dx) such that b translated by it best matches a."""
    A, B = prep(a), prep(b)
    shape = (2 * A.shape[0], 2 * A.shape[1])
    cc = np.fft.irfft2(np.fft.rfft2(A, shape) * np.conj(np.fft.rfft2(B, shape)), s=shape)
    dy, dx = np.unravel_index(np.argmax(cc), cc.shape)
    return (dy - shape[0] if dy > shape[0] // 2 else dy,
            dx - shape[1] if dx > shape[1] // 2 else dx)


for subj, uids in SERIES.items():
    vols = [np.load(work / f"{u}.npy") for u in uids]
    metas = [np.load(work / f"{u}.meta.npy", allow_pickle=True).item() for u in uids]
    for m, n in zip(metas, metas[1:]):
        assert n["sl"][0] == m["sl"][-1] + 1
    # cumulative (dy, dx) of each series relative to the first one
    offs = [(0, 0)]
    for a, b in zip(vols, vols[1:]):
        dy, dx = shift_to_match(a[-1], b[0])
        offs.append((offs[-1][0] + dy, offs[-1][1] + dx))
    ymin = min(o[0] for o in offs); xmin = min(o[1] for o in offs)
    ny = max(o[0] + v.shape[1] for o, v in zip(offs, vols)) - ymin
    nx = max(o[1] + v.shape[2] for o, v in zip(offs, vols)) - xmin
    nz = sum(v.shape[0] for v in vols)
    out = np.full((nz, ny, nx), -1024, np.int16)
    k = 0
    for (dy, dx), v in zip(offs, vols):
        out[k:k + v.shape[0], dy - ymin:dy - ymin + v.shape[1], dx - xmin:dx - xmin + v.shape[2]] = v
        k += v.shape[0]
    sl0 = metas[0]["sl"][0]
    z_of_sl = lambda s: metas[0]["z"][0] + (s - sl0) * -1.0  # z = c - SL in series 1
    x0 = metas[0]["x0"] + xmin * SPACING
    y0 = metas[0]["y0"] + ymin * SPACING
    print(f"{subj}: offsets(dy,dx px)={offs} volume (z,y,x)={out.shape} "
          f"SL {sl0:.0f}..{sl0 + nz - 1:.0f} length={nz} mm  FOV={nx*SPACING:.0f}x{ny*SPACING:.0f} mm")
    # NIfTI wants data[i, j, k] and a RAS affine; DICOM LPS -> RAS negates x, y
    affine = np.array([[-SPACING, 0, 0, -x0],
                       [0, -SPACING, 0, -y0],
                       [0, 0, -1.0, z_of_sl(sl0)],
                       [0, 0, 0, 1]])
    img = nib.Nifti1Image(np.ascontiguousarray(out.transpose(2, 1, 0)), affine)
    img.header.set_xyzt_units("mm")
    img.header["descrip"] = f"{subj} whole-body CT stitched from IDC nlm_visible_human_project".encode()[:79]
    nib.save(img, outdir / f"{subj}_wholebody_ct.nii.gz")
    # preview: coronal and sagittal through the body, junctions marked
    body = out > -500
    cy = int(np.median(np.nonzero(body.any(axis=(0, 2)))[0]))
    fig, ax = plt.subplots(1, 3, figsize=(15, 13), gridspec_kw=dict(width_ratios=[nx, ny, nx]))
    ax[0].imshow(out[:, cy, :], cmap="gray", vmin=-400, vmax=800)
    ax[0].set_title(f"coronal, y row {cy}")
    ax[1].imshow(out[:, :, nx // 2], cmap="gray", vmin=-400, vmax=800)
    ax[1].set_title("sagittal, midline")
    ax[2].imshow(out.max(axis=1), cmap="gray", vmin=-400, vmax=1500)
    ax[2].set_title("coronal MIP")
    k = 0
    for v in vols[:-1]:
        k += v.shape[0]
        for a in ax:
            a.axhline(k - 0.5, color="r", lw=0.6, ls="--")
    fig.suptitle(f"{subj} stitched whole-body CT ({nz} slices at 1 mm, {SPACING} mm in-plane); red = series junction")
    fig.tight_layout()
    fig.savefig(outdir / f"{subj}_wholebody_preview.png", dpi=60)
    plt.close(fig)
