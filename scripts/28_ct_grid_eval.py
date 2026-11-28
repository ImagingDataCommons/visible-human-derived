"""Compare the coarse and fine whole-body CT grids of 25_ct_grid.py with the source IDC slices.

    28_ct_grid_eval.py <VHP-F|VHP-M> <ctdicom dir> <dicom dir> <series dir> <reports dir> [step]

Round trip: every <step>-th slice of each source block (series and reconstruction FOV), plus the
first and last, is taken from each grid volume and interpolated (bilinear) back to the pixel
centres of its source slice, in the source's own patient coordinates. The difference from the
source HU, inside the body (source > -500 HU), measures what the grid lost: zero for slices
copied exactly, the loss of detail for downsampled ones, interpolation blur for upsampled ones.

Output:
  <reports>/ct_grid_eval.csv          one row per subject, grid and source block
  <reports>/ct_grid_crops_<SUBJ>.png  native vs coarse vs fine at the head, a leg and the trunk"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pydicom
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).parent))
from vhp import SERIES, stitch_geometry

import importlib.util
spec = importlib.util.spec_from_file_location("ct2dcm", Path(__file__).parent / "26_ct_to_dicom.py")
ct2dcm = importlib.util.module_from_spec(spec); spec.loader.exec_module(ct2dcm)

subj = sys.argv[1]
ctdicom, dicom_dir, series_dir, reports = (Path(a) for a in sys.argv[2:6])
step = int(sys.argv[6]) if len(sys.argv) > 6 else 5
g = stitch_geometry(subj, series_dir)
grids = {gr: ct2dcm.read_grid(ctdicom, subj, gr) for gr in ("coarse", "fine")}
sl = pd.read_csv(ctdicom / f"{subj}_coarse_slices.csv", dtype={"source_sop": str})
path_of = {}
for u in SERIES[subj]:
    for f in (dicom_dir / subj / u).glob("*.dcm"):
        path_of[pydicom.dcmread(f, stop_before_pixels=True, specific_tags=["SOPInstanceUID"]).SOPInstanceUID] = f


def source(k):
    r = sl.iloc[k]
    ds = pydicom.dcmread(path_of[r.source_sop])
    hu = ds.pixel_array.astype(np.float64) * float(ds.RescaleSlope) + float(ds.RescaleIntercept)
    ipp = [float(v) for v in ds.ImagePositionPatient]
    return r, hu, ipp, float(ds.PixelSpacing[0])


def grid_on_source(gr, k, r, hu, ipp, ps):
    """Grid slice k sampled at the source pixel centres (NaN outside the grid)."""
    vol, sp, org = grids[gr]
    tx, ty = g["t"][int(r.series_idx)]
    xs = ipp[0] + np.arange(hu.shape[1]) * ps - tx      # stitched patient x of source columns
    ys = ipp[1] + np.arange(hu.shape[0]) * ps - ty
    ci, rj = (xs - org[0]) / sp, (ys - org[1]) / sp
    R, C = np.meshgrid(rj, ci, indexing="ij")
    out = ndimage.map_coordinates(np.asarray(vol[k], np.float64), [R, C], order=1, mode="constant", cval=np.nan)
    return out


rows = []
for (s, ps_native), b in sl.groupby(["series_idx", "native_spacing"]):
    ks = sorted(set(b.k.iloc[::step]) | {b.k.iloc[0], b.k.iloc[-1]})
    for k in ks:
        r, hu, ipp, ps = source(k)
        body = hu > -500
        for gr in ("coarse", "fine"):
            gs = grid_on_source(gr, k, r, hu, ipp, ps)
            m = body & np.isfinite(gs)
            d = gs[m] - hu[m]
            rows.append(dict(subject=subj, grid=gr, grid_spacing=grids[gr][1], series=SERIES[subj][s],
                             native_spacing=ps_native, fov_mm=r.ReconstructionDiameter, k=k,
                             rmse=float(np.sqrt(np.mean(d ** 2))), mae=float(np.mean(np.abs(d))),
                             p99=float(np.percentile(np.abs(d), 99)), body_px=int(m.sum())))
per = pd.DataFrame(rows)
summ = (per.groupby(["subject", "grid", "grid_spacing", "series", "native_spacing", "fov_mm"], sort=False)
        .agg(slices_sampled=("k", "size"), rmse_mean=("rmse", "mean"), rmse_max=("rmse", "max"),
             mae_mean=("mae", "mean"), p99_mean=("p99", "mean")).round(2).reset_index())
blocks = sl.groupby(["series_idx", "native_spacing"]).size().rename("slices").reset_index()
blocks["series"] = [SERIES[subj][i] for i in blocks.series_idx]
summ = summ.merge(blocks[["series", "native_spacing", "slices"]], on=["series", "native_spacing"])
for gr in ("coarse", "fine"):
    vol, sp, org = grids[gr]
    gsl = pd.read_csv(ctdicom / f"{subj}_{gr}_slices.csv")
    sizes = {f: sum(p.stat().st_size for p in (ctdicom / subj / gr / f).glob("*.dcm")) / 2**30
             for f in ("sf", "mf") if (ctdicom / subj / gr / f).exists()}
    print(f"{subj} {gr}: {sp:g} mm, {vol.shape[2]} x {vol.shape[1]} x {vol.shape[0]}, "
          f"exact copies {int(gsl.exact.sum())}/{len(gsl)}, DICOM GiB {({k: round(v, 2) for k, v in sizes.items()})}")
print(summ.drop(columns=["subject", "series"]).to_string(index=False))
rep = reports / "ct_grid_eval.csv"
if rep.exists():
    old = pd.read_csv(rep)
    summ = pd.concat([old[old.subject != subj], summ], ignore_index=True)
summ.to_csv(rep, index=False)

# ---- crops: native vs coarse vs fine, 100 mm square centred on the densest bone ----
def pick(series_idx, ps, frac):
    ks = sl[(sl.series_idx == series_idx) & (sl.native_spacing == ps)].k.values
    return int(ks[int(frac * (len(ks) - 1))])


blk = sl.groupby(["series_idx", "native_spacing"]).k.size().rename("n").reset_index()
finest = blk[blk.native_spacing == blk.native_spacing.min()].iloc[0]
legs = blk[blk.series_idx >= 1].sort_values("n").iloc[-1]      # largest block after the head-first series
picks = [(f"head (native {finest.native_spacing:g} mm)", pick(finest.series_idx, finest.native_spacing, 0.6)),
         (f"leg (native {legs.native_spacing:g} mm)", pick(legs.series_idx, legs.native_spacing, 0.4)),
         ("trunk (native 0.9375 mm)", pick(0, 0.9375, 0.6))]
fig, ax = plt.subplots(len(picks), 3, figsize=(13, 4.4 * len(picks)))
for row, (label, k) in enumerate(picks):
    r, hu, ipp, ps = source(k)
    tx, ty = g["t"][int(r.series_idx)]
    bone = hu > 300
    half = bone.copy()
    if row == 1:                       # leg: one side
        half[:, hu.shape[1] // 2:] = False
    if row == 2:                       # trunk: central half (spine), not the arms at the FOV edge
        half[:, : hu.shape[1] // 4] = False; half[:, 3 * hu.shape[1] // 4:] = False
    dens = ndimage.gaussian_filter(half.astype(float), 10 / ps)     # bone density, 10 mm scale
    jj, ii = np.unravel_index(np.argmax(dens), dens.shape)        # centre on the densest bone
    cx = ipp[0] + ii * ps - tx; cy = ipp[1] + jj * ps - ty
    win = (cx - 50, cx + 50, cy + 50, cy - 50)
    panels = [("native", hu, ipp[0] - tx, ipp[1] - ty, ps)]
    for gr in ("coarse", "fine"):
        vol, sp, org = grids[gr]
        panels.append((f"{gr} {sp:g} mm", np.asarray(vol[k]), org[0], org[1], sp))
    for col, (name, img, x0, y0, s) in enumerate(panels):
        a = ax[row, col]
        a.imshow(img, cmap="gray", vmin=-300, vmax=1500, interpolation="nearest",
                 extent=(x0 - s / 2, x0 + (img.shape[1] - 0.5) * s, y0 + (img.shape[0] - 0.5) * s, y0 - s / 2))
        a.set_xlim(win[0], win[1]); a.set_ylim(win[2], win[3])
        a.set_title(f"{label}, NLM {int(r.slice_location)}: {name}", fontsize=9)
        a.set_xticks([]); a.set_yticks([])
fig.suptitle(f"{subj}: source slice vs coarse and fine grids (100 mm crops on the densest bone, W -300..1500 HU, nearest-neighbour display)")
fig.tight_layout()
fig.savefig(reports / f"ct_grid_crops_{subj}.png", dpi=90)
print(f"  -> {rep}, {reports / f'ct_grid_crops_{subj}.png'}")
