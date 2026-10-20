"""Rebuild the IDC CT of each VHP subject on the grid of the BoneHub bone
segmentations (= the grid of the DU aligned CT, CT/Image/<subject>.nii.gz).

The DU volume is made of blocks: runs of IDC slices from one series with one
reconstruction FOV. Within a block it is one IDC slice per DU slice, at a
constant slice offset and a constant in-plane translation; one IDC slice is
missing at every block boundary (06_compare_hf_ct.py, 08_fov_transitions.py).
For each block: the slice offset and integer translation come from phase
correlation of the middle slice, then the translation is refined to 0.05 px
by NCC over up to 7 slices. Each DU slice then takes the IDC slice of the
block that matches it best (this resolves the boundaries), resampled from the
original DICOM pixels (bilinear) at the segmentation spacing.

Output per subject: <SUBJ>_ct_on_seg_grid.nrrd (int16 HU, LPS, same sizes,
spacing and origin as <SUBJ>_bones.seg.nrrd) and <SUBJ>_ct_on_seg_grid_slices.csv
(per output slice: source SOPInstanceUID, SliceLocation, translation, NCC)."""
import csv
import sys
from pathlib import Path

import nibabel as nib
import nrrd
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from hfct import ncc
from vhp import resample

dicom, hfdir, bones, outdir = (Path(a) for a in sys.argv[1:5])
outdir.mkdir(parents=True, exist_ok=True)
SUBJECTS = {
    "VHP-M": ("01_Male", ["1.3.6.1.4.1.5962.1.3.32.4.1672334394.26545",
                          "1.3.6.1.4.1.5962.1.3.34.3.1672334394.26545",
                          "1.3.6.1.4.1.5962.1.3.646.2.1672334394.26545"]),
    "VHP-F": ("02_Female", ["1.3.6.1.4.1.5962.1.3.370.2.1672334394.26545",
                            "1.3.6.1.4.1.5962.1.3.371.2.1672334394.26545"]),
}
FILL = -1024.0


def read_slices(series_dir, uid):
    """Like vhp.read_series, plus the identifiers needed for provenance."""
    import pydicom
    out = []
    for f in Path(series_dir).glob("*.dcm"):
        ds = pydicom.dcmread(f)
        out.append(dict(sl=float(ds.SliceLocation), ipp=np.array(ds.ImagePositionPatient, float),
                        ps=np.array(ds.PixelSpacing, float), fov=float(ds.ReconstructionDiameter),
                        hu=ds.pixel_array.astype(np.float32) * float(ds.RescaleSlope)
                        + float(ds.RescaleIntercept),
                        sop=ds.SOPInstanceUID, series=uid))
    return sorted(out, key=lambda s: s["sl"])


def phase_corr2(a, b):
    """Integer (di, dj) such that a[x] ~ b[x - d]."""
    shape = [2 * n for n in a.shape]
    A = np.fft.rfft2(a - a.mean(), shape)
    B = np.fft.rfft2(b - b.mean(), shape)
    R = A * np.conj(B)
    r = np.fft.irfft2(R / (np.abs(R) + 1e-6), shape)
    d = np.array(np.unravel_index(np.argmax(r), r.shape))
    return np.where(d > np.array(shape) // 2, d - np.array(shape), d)


for tag, (hfname, uids) in SUBJECTS.items():
    seg_h = nrrd.read_header(str(bones / f"{tag}_bones.seg.nrrd"))
    nx, ny, nz = (int(v) for v in seg_h["sizes"][-3:])
    sd = np.asarray(seg_h["space directions"], float)[-3:]
    sp = float(sd[0, 0])
    assert np.allclose(sd, np.diag([sp, sp, 1.0])) and np.allclose(seg_h["space origin"], 0)

    im = nib.load(hfdir / f"{hfname}.nii.gz")
    hf = np.asarray(im.dataobj)
    hf = (hf.view(np.int16) if hf.max() > 32767 else hf).astype(np.float32)
    assert hf.shape == (nx, ny, nz) and np.isclose(im.header.get_zooms()[0], sp)
    hf_clip = np.clip(hf, 0, 2500)

    slices = []
    for u in uids:
        slices += read_slices(next(dicom.glob(f"*/{u}")), u)
    # blocks: runs of one series and one reconstruction FOV
    blocks, start = [], 0
    for k in range(1, len(slices) + 1):
        if k == len(slices) or (slices[k]["series"], slices[k]["fov"]) != (slices[k - 1]["series"], slices[k - 1]["fov"]):
            blocks.append([start, k]); start = k
    print(f"{tag}: {len(slices)} IDC slices in {len(blocks)} blocks, DU grid {nx}x{ny}x{nz} at {sp:.4f} mm", flush=True)

    def render(s, t):
        return resample(s, t[0], t[1], nx, ny, sp, FILL).T          # [i, j]

    def score(k, kz, t):
        return ncc(np.clip(render(slices[k], t), -1000, 1500), hf_clip[:, :, kz])

    # DU slice kz (z up) <-> IDC slice k (head first): k = (nz - 1 - kz) + off
    est = []
    prev_off = None
    for b0, b1 in blocks:
        km = (b0 + b1) // 2
        s = slices[km]
        t0 = np.array([s["ipp"][0], s["ipp"][1]])
        offs = range(-12, 13) if prev_off is None else range(prev_off - 3, prev_off + 4)
        best = None
        for off in offs:
            kz = nz - 1 - (km - off)
            if not 0 <= kz < nz:
                continue
            r = np.clip(render(s, t0), -1000, 1500)
            d = phase_corr2(hf_clip[:, :, kz], r)
            t = t0 - d * sp
            v = score(km, kz, t)
            if best is None or v > best[0]:
                best = (v, off, t)
        v, off, t = best
        prev_off = off
        # subpixel refinement over up to 7 slices of the block
        ks = [k for k in np.linspace(b0, b1 - 1, min(7, b1 - b0)).round().astype(int)
              if 0 <= nz - 1 - (k - off) < nz]
        for step in (0.25 * sp, 0.1 * sp, 0.05 * sp):
            cand = [t + np.array([a, c]) * step for a in (-2, -1, 0, 1, 2) for c in (-2, -1, 0, 1, 2)]
            vals = [np.mean([score(k, nz - 1 - (k - off), c) for k in ks]) for c in cand]
            t = cand[int(np.argmax(vals))]
        est.append(dict(b0=b0, b1=b1, off=off, t=t, ncc=max(vals)))
        print(f"  block IDC {b0}-{b1 - 1} (SL {slices[b0]['sl']:.0f}-{slices[b1 - 1]['sl']:.0f}, "
              f"FOV {slices[b0]['fov']:.0f}): offset {off:+d}, t=({t[0]:.3f}, {t[1]:.3f}) mm, NCC {max(vals):.4f}",
              flush=True)

    # assign every DU slice; at boundaries take the better-matching candidate
    out = np.full((nx, ny, nz), FILL, np.float32)
    rows = []
    for kz in range(nz):
        zh = nz - 1 - kz
        cands = [(e, zh + e["off"]) for e in est if e["b0"] <= zh + e["off"] < e["b1"]]
        if not cands:
            rows.append(dict(du_k=kz, source_series="", source_sop="", slice_location="",
                             tx="", ty="", ncc="", candidates=0))
            continue
        scored = [(score(k, kz, e["t"]), e, k) for e, k in cands]
        v, e, k = max(scored, key=lambda x: x[0])
        out[:, :, kz] = render(slices[k], e["t"])
        rows.append(dict(du_k=kz, source_series=slices[k]["series"], source_sop=slices[k]["sop"],
                         slice_location=f"{slices[k]['sl']:.0f}", tx=f"{e['t'][0]:.3f}",
                         ty=f"{e['t'][1]:.3f}", ncc=f"{v:.4f}", candidates=len(cands)))
    used = {r["source_sop"] for r in rows if r["source_sop"]}
    skipped = [s["sl"] for s in slices if s["sop"] not in used]
    nccs = np.array([float(r["ncc"]) for r in rows if r["ncc"]])
    print(f"  {len(used)} IDC slices used, {nz - len([r for r in rows if r['source_sop']])} DU slices "
          f"without a source; IDC SliceLocations not used: {[int(s) for s in skipped]}")
    print(f"  per-slice NCC vs DU: median {np.median(nccs):.4f}, 1st pct {np.percentile(nccs, 1):.4f}, "
          f"min {nccs.min():.4f}", flush=True)

    # intensity check: DU value vs HU at the same voxels
    m = (out > -900) & (out < 2000) & (hf > 0)
    sel = np.flatnonzero(m.ravel())[::997]
    slope, icpt = np.polyfit(out.ravel()[sel], hf.ravel()[sel], 1)
    print(f"  DU value ~ {slope:.4f} * HU + {icpt:.1f}")

    with open(outdir / f"{tag}_ct_on_seg_grid_slices.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    nrrd.write(str(outdir / f"{tag}_ct_on_seg_grid.nrrd"), np.rint(out).astype(np.int16),
               {"type": "short", "space": "left-posterior-superior", "kinds": ["domain"] * 3,
                "space directions": sd, "space origin": np.zeros(3), "encoding": "gzip"},
               compression_level=4)
