"""Shared helpers: load a VHP CT series and resample every slice onto one
in-plane grid (the slices of a series use several reconstruction FOVs)."""
from pathlib import Path

import numpy as np
import pydicom
from scipy import ndimage

SPACING = 0.9375  # mm, the coarsest in-plane spacing used in the 1 mm series


def read_series(series_dir):
    """Return the slices of one series sorted by SliceLocation (the original
    NLM image number), as a list of dicts with HU pixels and geometry."""
    out = []
    for f in Path(series_dir).glob("*.dcm"):
        ds = pydicom.dcmread(f)
        iop = np.array(ds.ImageOrientationPatient, float)
        assert np.allclose(iop, [1, 0, 0, 0, 1, 0]), (f, iop)
        out.append(dict(
            sl=float(ds.SliceLocation),
            ipp=np.array(ds.ImagePositionPatient, float),
            ps=np.array(ds.PixelSpacing, float),  # (row spacing=dy, col spacing=dx)
            hu=ds.pixel_array.astype(np.float32) * float(ds.RescaleSlope)
            + float(ds.RescaleIntercept),
            patient_position=ds.PatientPosition,
        ))
    return sorted(out, key=lambda s: s["sl"])


def series_grid(slices, spacing=SPACING):
    """Common (x0, y0, nx, ny) covering the union of all slice FOVs."""
    x0 = min(s["ipp"][0] for s in slices)
    y0 = min(s["ipp"][1] for s in slices)
    x1 = max(s["ipp"][0] + s["ps"][1] * (s["hu"].shape[1] - 1) for s in slices)
    y1 = max(s["ipp"][1] + s["ps"][0] * (s["hu"].shape[0] - 1) for s in slices)
    return x0, y0, int(round((x1 - x0) / spacing)) + 1, int(round((y1 - y0) / spacing)) + 1


def resample(s, x0, y0, nx, ny, spacing=SPACING, fill=-1024.0):
    """Resample one slice onto the grid x = x0 + i*spacing, y = y0 + j*spacing
    (array index [j, i]); the patient x, y of the slice are taken as is."""
    xs = x0 + np.arange(nx) * spacing
    ys = y0 + np.arange(ny) * spacing
    ci = (xs - s["ipp"][0]) / s["ps"][1]
    rj = (ys - s["ipp"][1]) / s["ps"][0]
    R, C = np.meshgrid(rj, ci, indexing="ij")
    return ndimage.map_coordinates(s["hu"], [R, C], order=1, mode="constant", cval=fill)


def load_volume(series_dir, spacing=SPACING):
    """Return (vol[k, j, i] in HU, sl[k], ipp_z[k], (x0, y0)) for one series."""
    sl = read_series(series_dir)
    x0, y0, nx, ny = series_grid(sl, spacing)
    vol = np.stack([resample(s, x0, y0, nx, ny, spacing) for s in sl])
    return vol, np.array([s["sl"] for s in sl]), np.array([s["ipp"][2] for s in sl]), (x0, y0), sl[0]["patient_position"]
