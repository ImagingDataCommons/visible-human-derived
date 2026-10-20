"""Where the HF (DU aligned) CT has fewer slices than the IDC stitch: look at
slice-to-slice similarity across the reconstruction-FOV transitions.

For each IDC-stitched slice z in a window, print the NCC with the next slice
and the HF slice that matches it best (in-plane shift from 06_compare_hf_ct.py,
z searched over +-6). If IDC has a slice that HF lacks, two consecutive IDC
slices map to HF slices one apart only after a jump; if IDC repeats anatomy,
an IDC slice matches an earlier IDC slice better than its predecessor
("back" > 1)."""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from hfct import crop_pair, load_hf, ncc

hfdir, ours = Path(sys.argv[1]), Path(sys.argv[2])
# subject, HF file, global shift ours[x] ~ hf[x - d] from 06, IDC z windows
CASES = [("VHP-F", "02_Female", (0, 0, 3), [(195, 265), (1090, 1130)]),
         ("VHP-M", "01_Male", (2, 0, 2), [(220, 275)])]

for tag, hfname, g, windows in CASES:
    a = np.clip(np.asarray(nib.load(ours / f"{tag}_wholebody_ct.nii.gz").dataobj)
                .astype(np.float32), -1000, 1500)
    hf = np.clip(load_hf(hfdir / f"{hfname}.nii.gz")[0], 0, 2500)

    def vs_hf(z, zh):
        return ncc(*crop_pair(a[:, :, z:z + 1], hf[:, :, zh:zh + 1], (g[0], g[1], 0)))

    for z0, z1 in windows:
        print(f"{tag} IDC slices {z0}-{z1}\n      z  ncc(z,z+1)  best_hf  (z-gz+k)  ncc   back")
        for z in range(z0, z1):
            nxt = ncc(a[:, :, z], a[:, :, z + 1])
            back = max(range(1, 6), key=lambda k: ncc(a[:, :, z], a[:, :, z - k]))
            k = max(range(-6, 7), key=lambda k: vs_hf(z, z - g[2] + k))
            print(f"  {z:5d}  {nxt:.4f}    {z - g[2] + k:5d}  ({k:+d})  {vs_hf(z, z - g[2] + k):.4f}  {back}",
                  flush=True)
