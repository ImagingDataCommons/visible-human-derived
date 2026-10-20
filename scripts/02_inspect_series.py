"""Per-series sanity check: z vs SliceLocation and a coronal/sagittal preview
of every 1 mm CT series, each in its own patient coordinate system."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from vhp import load_volume

root, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
for d in sorted(root.glob("*/*")):
    vol, sl, z, (x0, y0), pp = load_volume(d)
    fit = np.polyfit(sl, z, 1)
    print(f"{d.parent.name} {d.name} {pp} n={len(sl)} grid={vol.shape} "
          f"z = {fit[0]:+.4f}*SL {fit[1]:+.1f}  maxres={np.abs(np.polyval(fit, sl) - z).max():.2f}"
          f"  dSL={np.unique(np.diff(sl))}")
    np.save(out / f"{d.name}.npy", vol.astype(np.int16))
    np.save(out / f"{d.name}.meta.npy", dict(sl=sl, z=z, x0=x0, y0=y0, pp=pp))
    fig, ax = plt.subplots(1, 2, figsize=(10, 8))
    # rows of the preview = slices in SliceLocation order (head of the
    # series at top if SL increases toward the feet)
    ax[0].imshow(vol[:, vol.shape[1] // 2, :], cmap="gray", vmin=-400, vmax=600, aspect="auto")
    ax[0].set_title("coronal (cols = +x patient)")
    ax[1].imshow(vol[:, :, vol.shape[2] // 2], cmap="gray", vmin=-400, vmax=600, aspect="auto")
    ax[1].set_title("sagittal (cols = +y patient)")
    fig.suptitle(f"{d.parent.name} {pp} {d.name}\nrows: SliceLocation {sl[0]:.0f} (top) .. {sl[-1]:.0f}")
    fig.savefig(out / f"{d.parent.name}_{d.name}.png", dpi=60)
    plt.close(fig)
