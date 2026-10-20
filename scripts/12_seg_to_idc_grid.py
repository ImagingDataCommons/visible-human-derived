"""Put the BoneHub bone labels on the IDC whole-body CT from 04_stitch.py, i.e.
in the patient coordinates of the first (head-first) IDC series.

10_ct_on_seg_grid.py found, for every slice of the DU/segmentation grid, the
IDC DICOM slice it was made from and the in-plane translation t (DU pixel
(u, v) <-> series patient (x, y) = t + (u, v) * spacing). Here that mapping is
inverted: every stitched slice k (one IDC DICOM slice, SliceLocation SL0 + k)
takes the labels of its DU slice, sampled (nearest neighbour) at the patient
coordinates of the stitched pixels in that slice's own series. The IDC slices
the DU volume dropped (one per block boundary) take the labels of the nearest
slice of the same block (1 mm away), and are flagged in the slice table.

Output per subject, next to work/out/<SUBJ>_wholebody_ct.nii.gz geometry:
  <SUBJ>_bones_idc.seg.nrrd           Slicer segmentation, same layers/labels as <SUBJ>_bones.seg.nrrd
  <SUBJ>_bones_idc_slices.csv         per stitched slice: source SOPInstanceUID, DU slice, filled flag"""
import csv
import re
import sys
from pathlib import Path

import nibabel as nib
import nrrd
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from vhp import SPACING

series_dir, stitched, bones, headers = (Path(a) for a in sys.argv[1:5])
SERIES = {
    "VHP-M": ["1.3.6.1.4.1.5962.1.3.32.4.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.34.3.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.646.2.1672334394.26545"],
    "VHP-F": ["1.3.6.1.4.1.5962.1.3.370.2.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.371.2.1672334394.26545"],
}
hdr = pd.read_pickle(headers)


def shift_to_match(a, b):
    """As in 04_stitch.py: integer (dy, dx) such that b translated by it best matches a."""
    def prep(x):
        x = np.clip(x.astype(np.float32), -300, 1200)
        return x - x.mean()
    A, B = prep(a), prep(b)
    shape = (2 * A.shape[0], 2 * A.shape[1])
    cc = np.fft.irfft2(np.fft.rfft2(A, shape) * np.conj(np.fft.rfft2(B, shape)), s=shape)
    dy, dx = np.unravel_index(np.argmax(cc), cc.shape)
    return (dy - shape[0] if dy > shape[0] // 2 else dy,
            dx - shape[1] if dx > shape[1] // 2 else dx)


for tag, uids in SERIES.items():
    # ---- the stitch geometry, recomputed as in 04_stitch.py ----
    vols = [np.load(series_dir / f"{u}.npy", mmap_mode="r") for u in uids]
    metas = [np.load(series_dir / f"{u}.meta.npy", allow_pickle=True).item() for u in uids]
    offs = [(0, 0)]
    for a, b in zip(vols, vols[1:]):
        dy, dx = shift_to_match(np.asarray(a[-1]), np.asarray(b[0]))
        offs.append((offs[-1][0] + dy, offs[-1][1] + dx))
    ymin = min(o[0] for o in offs); xmin = min(o[1] for o in offs)
    ct = nib.load(stitched / f"{tag}_wholebody_ct.nii.gz")
    nx, ny, nz = ct.shape
    x0 = metas[0]["x0"] + xmin * SPACING
    y0 = metas[0]["y0"] + ymin * SPACING
    assert np.allclose(ct.affine[:2, 3], [-x0, -y0]), (ct.affine, x0, y0)
    assert nz == sum(v.shape[0] for v in vols)
    sl0 = metas[0]["sl"][0]
    # per stitched slice: series index, and that series' (x, y) of stitched pixel (0, 0)
    ser_of_k = np.concatenate([[s] * v.shape[0] for s, v in enumerate(vols)])
    org = [(m["x0"] + (xmin - o[1]) * SPACING, m["y0"] + (ymin - o[0]) * SPACING)
           for m, o in zip(metas, offs)]
    print(f"{tag}: stitch {nx}x{ny}x{nz}, series offsets (dy,dx) {offs}", flush=True)

    # ---- DU slice mapping from 10_ct_on_seg_grid.py ----
    m = pd.read_csv(bones / f"{tag}_ct_on_seg_grid_slices.csv", dtype={"source_sop": str})
    m = m[m.source_sop.notna()]
    by_sl = {int(r.slice_location): r for r in m.itertuples()}
    h = hdr[hdr.SeriesInstanceUID.isin(uids)][["SeriesInstanceUID", "SOPInstanceUID", "SliceLocation",
                                               "ReconstructionDiameter"]]
    h = h.assign(SliceLocation=h.SliceLocation.astype(float).astype(int)).set_index("SliceLocation")
    assert len(h) == nz and h.index.min() == sl0

    lab, sh = nrrd.read(str(bones / f"{tag}_bones.seg.nrrd"))
    lab = lab if lab.ndim == 4 else lab[None]
    nl, du_nx, du_ny, du_nz = lab.shape
    sp = float(np.asarray(sh["space directions"], float)[-3][0])

    out = np.zeros((nl, nx, ny, nz), np.uint8)
    rows = []
    for k in range(nz):
        sl = int(sl0 + k)
        src = h.loc[sl]
        filled = sl not in by_sl
        if filled:  # nearest slice of the same block (series and FOV) that the DU volume kept
            same = h[(h.SeriesInstanceUID == src.SeriesInstanceUID)
                     & (h.ReconstructionDiameter == src.ReconstructionDiameter)].index
            sl_use = min((s for s in same if s in by_sl), key=lambda s: abs(s - sl))
        else:
            sl_use = sl
        r = by_sl[sl_use]
        assert r.source_series == src.SeriesInstanceUID
        ox, oy = org[ser_of_k[k]]
        u = np.rint((ox + np.arange(nx) * SPACING - r.tx) / sp).astype(int)
        v = np.rint((oy + np.arange(ny) * SPACING - r.ty) / sp).astype(int)
        iu = np.flatnonzero((u >= 0) & (u < du_nx)); iv = np.flatnonzero((v >= 0) & (v < du_ny))
        out[:, iu[:, None], iv[None, :], k] = lab[:, u[iu][:, None], v[iv][None, :], int(r.du_k)]
        rows.append(dict(k=k, slice_location=sl, source_series=src.SeriesInstanceUID,
                         source_sop=src.SOPInstanceUID, du_k=int(r.du_k),
                         labels_from_slice_location=sl_use, filled_from_neighbour=int(filled)))
    print(f"  {sum(r['filled_from_neighbour'] for r in rows)} slices filled from a neighbour: "
          f"{[r['slice_location'] for r in rows if r['filled_from_neighbour']]}", flush=True)

    # ---- write, in the stitch geometry (LPS; k runs head -> feet, z = z0 - k) ----
    z0 = ct.affine[2, 3]
    assert np.isclose(ct.affine[2, 2], -1)
    sd = np.diag([SPACING, SPACING, -1.0])
    w = {"type": "unsigned char", "space": "left-posterior-superior", "encoding": "gzip",
         "space origin": np.array([x0, y0, z0])}
    if nl > 1:
        w["kinds"] = ["list", "domain", "domain", "domain"]
        w["space directions"] = np.vstack([np.full(3, np.nan), sd])
        data = out
    else:
        w["kinds"] = ["domain"] * 3
        w["space directions"] = sd
        data = out[0]
    for key in ("Segmentation_MasterRepresentation", "Segmentation_ContainedRepresentationNames",
                "Segmentation_ReferenceImageExtentOffset"):
        w[key] = sh[key]
    n = sum(1 for key in sh if re.fullmatch(r"Segment\d+_Name", key))
    for i in range(n):
        p = f"Segment{i}_"
        for f in ("ID", "Name", "NameAutoGenerated", "Color", "ColorAutoGenerated", "LabelValue", "Layer", "Tags"):
            w[p + f] = sh[p + f]
        ly, lv = int(sh[p + "Layer"]), int(sh[p + "LabelValue"])
        idx = np.nonzero(out[ly] == lv)
        w[p + "Extent"] = " ".join(f"{a.min()} {a.max()}" for a in idx) if idx[0].size else "0 -1 0 -1 0 -1"
        if not idx[0].size:
            print(f"  WARNING: {sh[p + 'Name']} is empty on the IDC grid")
    nrrd.write(str(bones / f"{tag}_bones_idc.seg.nrrd"), data, w, compression_level=4)
    with open(bones / f"{tag}_bones_idc_slices.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader(); wr.writerows(rows)
