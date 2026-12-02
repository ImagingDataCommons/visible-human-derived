"""Build the whole-body CT of one VHP subject on a regular grid, resampled once from the
source IDC DICOM, as the pixel source of the DICOM series made by 26_ct_to_dicom.py.

    25_ct_grid.py <VHP-F|VHP-M> <coarse|fine> <dicom dir> <series dir> <stitch dir> <out dir> <reports dir>

Geometry is that of 04_stitch.py: LPS patient coordinates of the first (head-first) series,
slice k = NLM image number (SliceLocation) sl0 + k at z = z0 - k (1 mm). There is no resampling
along z, and every source slice is 1 mm thick (asserted), the SliceThickness that
26_ct_to_dicom.py writes. The later series are
placed by the integer-pixel junction offsets of 04_stitch.py (vhp.stitch_geometry), applied as
mm translations, so the coarse and fine grids lie in one patient space.

* coarse: 0.9375 mm, the 04_stitch.py grid itself (origin and size asserted equal).
* fine:   the finest native in-plane spacing of the subject (VHP-F 0.488 mm, VHP-M 0.527 mm),
          covering the same field, with the origin chosen so that the slices of that spacing
          fall exactly on source pixels; then rows are added at the posterior edge until
          Columns x Rows is a multiple of 8 (VHP-F 996 x 991 -> 992, VHP-M 929 x 982 -> 984),
          so that the frames of a BINARY SEG on this grid start on byte boundaries.
Both grids have Columns x Rows a multiple of 8 (asserted).

Every source slice is resampled once. When the grid is coarser than the slice (factor
f = grid / native > 1), it is first smoothed with a Gaussian of sigma = (f - 1) / 2 source
pixels (the scikit-image rescale anti-aliasing convention); then it is sampled bilinearly
(separable linear interpolation) and rounded to the nearest integer. Outside the source image,
the value is the source padding (stored 0 = -1024 HU). A slice whose spacing equals the grid's
and whose pixels fall on grid points is copied exactly; this is checked pixel by pixel.

Output, in <out dir>:
  <SUBJ>_<grid>_ct.nrrd         int16 HU, raw (memory-mappable), LPS
  <SUBJ>_<grid>_slices.csv      per slice k: source study/series/SOP, NLM image number, native
                                spacing and FOV, factor, exact flag, acquisition attributes
and <reports dir>/ct_grid_build.csv, one row per subject, grid and source block (series and FOV),
with the exactness check and, for the coarse grid, the difference from the 04_stitch.py volume."""
import math
import sys
import time
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
import pydicom
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).parent))
from vhp import SERIES, SPACING, stitch_geometry

subj, grid = sys.argv[1], sys.argv[2]
dicom_dir, series_dir, stitch_dir, out_dir, reports = (Path(a) for a in sys.argv[3:8])
assert subj in SERIES and grid in ("coarse", "fine")
out_dir.mkdir(parents=True, exist_ok=True)
reports.mkdir(parents=True, exist_ok=True)
PAD_STORED = 0          # source PixelPaddingValue; stored 0 = -1024 HU
INTERCEPT = -1024.0     # source RescaleIntercept (slope 1), asserted per slice
ACQ = ["KVP", "XRayTubeCurrent", "ExposureTime", "Exposure", "FilterType", "ConvolutionKernel",
       "DataCollectionDiameter", "ReconstructionDiameter", "DistanceSourceToDetector",
       "DistanceSourceToPatient", "GantryDetectorTilt", "RotationDirection", "TableHeight",
       "SliceThickness", "PatientPosition", "AcquisitionDate", "AcquisitionTime",
       "ContentDate", "ContentTime", "InstanceNumber"]

t_start = time.time()
g = stitch_geometry(subj, series_dir)
ct04 = nib.load(stitch_dir / f"{subj}_wholebody_ct.nii.gz")
assert ct04.shape == (g["nx"], g["ny"], g["nz"])
assert np.allclose(ct04.affine[:3, 3], [-g["X0"], -g["Y0"], g["z0"]])
nz = g["nz"]

# ---- source slice table (headers only) ----
files = []
for s, u in enumerate(g["uids"]):
    for f in sorted((dicom_dir / subj / u).glob("*.dcm")):
        files.append((s, f))
hdr = []
for s, f in files:
    ds = pydicom.dcmread(f, stop_before_pixels=True)
    ps = [float(v) for v in ds.PixelSpacing]
    assert abs(ps[0] - ps[1]) < 1e-9, (f, ps)
    assert [float(v) for v in ds.ImageOrientationPatient] == [1, 0, 0, 0, 1, 0], f
    assert float(ds.RescaleSlope) == 1 and float(ds.RescaleIntercept) == INTERCEPT, f
    assert float(ds.SliceThickness) == 1, (f, ds.SliceThickness)   # 26_ct_to_dicom.py writes 1
    hdr.append(dict(series_idx=s, file=f, sl=float(ds.SliceLocation), ps=ps[0],
                    ipp=[float(v) for v in ds.ImagePositionPatient],
                    rows=int(ds.Rows), cols=int(ds.Columns),
                    study_uid=ds.StudyInstanceUID, series_uid=ds.SeriesInstanceUID,
                    sop_uid=ds.SOPInstanceUID, sop_class_uid=ds.SOPClassUID,
                    **{a: (str(ds.get(a)) if ds.get(a) is not None else "") for a in ACQ}))
hdr.sort(key=lambda h: h["sl"])
sls = np.array([h["sl"] for h in hdr])
assert np.array_equal(sls, g["sl0"] + np.arange(nz)), "SliceLocation not contiguous 1..nz"
# z of series 1 is z0 - (SL - sl0)
for h in hdr:
    if h["series_idx"] == 0:
        assert abs(h["ipp"][2] - (g["z0"] - (h["sl"] - g["sl0"]))) < 1e-6

# ---- the target grid ----
if grid == "coarse":
    sp, X0, Y0, nx, ny = SPACING, g["X0"], g["Y0"], g["nx"], g["ny"]
else:
    sp = min(h["ps"] for h in hdr)
    finest = [h for h in hdr if abs(h["ps"] - sp) < 1e-9]
    anchors = {(h["ipp"][0] - g["t"][h["series_idx"]][0], h["ipp"][1] - g["t"][h["series_idx"]][1])
               for h in finest}
    assert len(anchors) == 1, anchors   # one origin for all slices of the finest spacing
    ax, ay = anchors.pop()
    # cover the physical field of the coarse grid: [X0 - SPACING/2, X0 + (nx - 1/2) * SPACING]
    lo = (g["X0"] - SPACING / 2 + sp / 2, g["Y0"] - SPACING / 2 + sp / 2)
    hi = (g["X0"] + (g["nx"] - 0.5) * SPACING - sp / 2, g["Y0"] + (g["ny"] - 0.5) * SPACING - sp / 2)
    X0 = ax - math.ceil((ax - lo[0]) / sp - 1e-9) * sp
    Y0 = ay - math.ceil((ay - lo[1]) / sp - 1e-9) * sp
    nx = math.ceil((hi[0] - X0) / sp - 1e-9) + 1
    ny = math.ceil((hi[1] - Y0) / sp - 1e-9) + 1
    # rows added at the posterior edge (origin unchanged) until a frame is a whole number of bytes
    # in a BINARY SEG: PS3.5 8.1.1 packs 1-bit frames with no padding between them, and readers
    # have mishandled frames that start mid-byte (dcmqi issue 341; DCMTK fixes 2018, 2021, 2026)
    while nx * ny % 8:
        ny += 1
assert nx * ny % 8 == 0, (nx, ny)   # the coarse grid (04_stitch.py) already meets it
print(f"{subj} {grid}: spacing {sp} mm, {nx} x {ny} x {nz}, origin ({X0}, {Y0}, {g['z0']}), "
      f"{nx * ny * nz * 2 / 2**30:.2f} GiB", flush=True)

# ---- raw NRRD, memory-mapped (x fastest; array index [k, j, i]) ----
nrrd_path = out_dir / f"{subj}_{grid}_ct.nrrd"
num = lambda v: repr(float(v))  # plain decimal, round-trip exact
header = ("NRRD0004\n"
          f"# {subj} whole-body CT from IDC nlm_visible_human_project, {grid} grid (25_ct_grid.py)\n"
          "type: int16\ndimension: 3\nspace: left-posterior-superior\n"
          f"sizes: {nx} {ny} {nz}\n"
          f"space directions: ({num(sp)},0,0) (0,{num(sp)},0) (0,0,-1)\n"
          "kinds: domain domain domain\nendian: little\nencoding: raw\n"
          f"space origin: ({num(X0)},{num(Y0)},{num(g['z0'])})\n\n").encode()
with open(nrrd_path, "wb") as fh:
    fh.write(header)
    fh.truncate(len(header) + nx * ny * nz * 2)
vol = np.memmap(nrrd_path, dtype="<i2", mode="r+", offset=len(header), shape=(nz, ny, nx))


def weights(pos, n):
    """Linear-interpolation matrix W (len(pos) x n) and in-range mask for sample positions
    pos in source pixel units; positions within 1e-6 of an integer are snapped to it."""
    r = np.rint(pos)
    pos = np.where(np.abs(pos - r) < 1e-6, r, pos)
    inside = (pos >= 0) & (pos <= n - 1)
    i0 = np.clip(np.floor(pos).astype(int), 0, n - 1)
    w1 = pos - np.floor(pos)
    i1 = np.clip(i0 + 1, 0, n - 1)
    W = np.zeros((len(pos), n))
    rows = np.flatnonzero(inside)
    W[rows, i0[rows]] += 1 - w1[rows]
    W[rows, i1[rows]] += w1[rows]
    on_grid = bool(np.all(pos[inside] == np.rint(pos[inside])))
    return W, inside, on_grid, np.rint(pos).astype(int)


rows_out = []
filled = np.zeros(nz, bool)
xs, ys = X0 + np.arange(nx) * sp, Y0 + np.arange(ny) * sp
for h in hdr:
    k = int(h["sl"] - g["sl0"])
    tx, ty = g["t"][h["series_idx"]]
    ds = pydicom.dcmread(h["file"])
    stored = ds.pixel_array.astype(np.float64)
    assert stored.shape == (h["rows"], h["cols"])
    f = sp / h["ps"]
    sigma = (f - 1) / 2 if f > 1 + 1e-9 else 0.0
    src = ndimage.gaussian_filter(stored, sigma, mode="constant", cval=PAD_STORED) if sigma else stored
    Wc, in_c, on_c, ci = weights((xs + tx - h["ipp"][0]) / h["ps"], h["cols"])
    Wr, in_r, on_r, ri = weights((ys + ty - h["ipp"][1]) / h["ps"], h["rows"])
    out = Wr @ src @ Wc.T
    inside = in_r[:, None] & in_c[None, :]
    out[~inside] = PAD_STORED
    hu = np.rint(out) + INTERCEPT
    assert hu.min() >= -32768 and hu.max() <= 32767
    vol[k] = hu.astype(np.int16)
    exact = (sigma == 0 and abs(f - 1) < 1e-9 and on_c and on_r)
    mismatch = -1
    if exact:  # pixel-by-pixel check against the source stored values
        ref = np.full((ny, nx), PAD_STORED + INTERCEPT)
        rr, cc = np.flatnonzero(in_r), np.flatnonzero(in_c)
        ref[np.ix_(rr, cc)] = stored[np.ix_(ri[rr], ci[cc])] + INTERCEPT
        mismatch = int(np.count_nonzero(ref != vol[k]))
    filled[k] = True
    rows_out.append(dict(k=k, slice_location=int(h["sl"]), z=g["z0"] - k,
                         source_study=h["study_uid"], source_series=h["series_uid"],
                         source_sop=h["sop_uid"], source_sop_class=h["sop_class_uid"],
                         series_idx=h["series_idx"], native_spacing=h["ps"], factor=round(f, 6),
                         sigma=round(sigma, 6), exact=int(exact), exact_mismatch=mismatch,
                         stored_min=int(stored.min()), stored_max=int(stored.max()),
                         **{a: h[a] for a in ACQ}))
assert filled.all()
vol.flush()
sl = pd.DataFrame(rows_out).sort_values("k")
sl.to_csv(out_dir / f"{subj}_{grid}_slices.csv", index=False)
print(f"  resampled {nz} slices in {time.time() - t_start:.0f} s; exact copies {sl.exact.sum()}, "
      f"exact-copy pixel mismatches {sl.exact_mismatch.clip(lower=0).sum()}", flush=True)

# ---- QC per source block (series, native spacing) ----
if grid == "coarse":
    a04 = np.asanyarray(ct04.dataobj)   # [i, j, k]
    ident, mean_body, mx = [], [], []
    for k in range(nz):
        ref = a04[:, :, k].T
        d = np.abs(vol[k].astype(np.int32) - ref)
        body = ref > -500
        ident.append(int(not d.any()))
        mean_body.append(float(d[body].mean()) if body.any() else 0.0)
        mx.append(int(d.max()))
    sl["vs04_identical"], sl["vs04_mean_abs_body"], sl["vs04_max_abs"] = ident, mean_body, mx
    del a04
summ = []
for (s, ps), b in sl.groupby(["series_idx", "native_spacing"]):
    r = dict(subject=subj, grid=grid, grid_spacing=sp, series=g["uids"][s], native_spacing=ps,
             fov_mm=b.ReconstructionDiameter.iloc[0], slices=len(b), factor=b.factor.iloc[0],
             sigma=b.sigma.iloc[0], exact=int(b.exact.sum()),
             exact_mismatch=int(b.exact_mismatch.clip(lower=0).sum()))
    if grid == "coarse":
        r.update(vs04_identical=int(b.vs04_identical.sum()),
                 vs04_mean_abs_body_HU=round(float(b.vs04_mean_abs_body.mean()), 3),
                 vs04_max_abs_HU=int(b.vs04_max_abs.max()))
    summ.append(r)
summ = pd.DataFrame(summ)
print(summ.drop(columns=["series"]).to_string(index=False), flush=True)
rep = reports / "ct_grid_build.csv"
if rep.exists():
    old = pd.read_csv(rep)
    summ = pd.concat([old[~((old.subject == subj) & (old.grid == grid))], summ], ignore_index=True)
summ.to_csv(rep, index=False)
print(f"  done in {time.time() - t_start:.0f} s -> {nrrd_path}", flush=True)
