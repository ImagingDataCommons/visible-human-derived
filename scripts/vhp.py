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


# The 1 mm IDC CT series stitched into one whole-body volume per subject, head to feet.
SERIES = {
    "VHP-F": ["1.3.6.1.4.1.5962.1.3.370.2.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.371.2.1672334394.26545"],
    "VHP-M": ["1.3.6.1.4.1.5962.1.3.32.4.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.34.3.1672334394.26545",
              "1.3.6.1.4.1.5962.1.3.646.2.1672334394.26545"],
}


def shift_to_match(a, b):
    """Integer (dy, dx) such that b translated by it best matches a (FFT cross-correlation
    of HU clipped to [-300, 1200])."""
    def prep(x):
        x = np.clip(x.astype(np.float32), -300, 1200)
        return x - x.mean()
    A, B = prep(a), prep(b)
    shape = (2 * A.shape[0], 2 * A.shape[1])
    cc = np.fft.irfft2(np.fft.rfft2(A, shape) * np.conj(np.fft.rfft2(B, shape)), s=shape)
    dy, dx = np.unravel_index(np.argmax(cc), cc.shape)
    return (dy - shape[0] if dy > shape[0] // 2 else dy,
            dx - shape[1] if dx > shape[1] // 2 else dx)


def stitch_geometry(subj, series_dir):
    """Geometry of the 04_stitch.py whole-body volume, recomputed from the per-series
    0.9375 mm volumes of 02_inspect_series.py (work/series).

    offs[s] is the cumulative integer (dy, dx) of series s relative to the first one;
    t[s] is the (x, y) translation in mm from stitched patient coordinates to the patient
    coordinates of series s (x_s = x_stitched + t[s][0]); X0, Y0 is the stitched pixel (0, 0);
    slice k is SliceLocation sl0 + k at z = z0 - k."""
    uids = SERIES[subj]
    vols = [np.load(Path(series_dir) / f"{u}.npy", mmap_mode="r") for u in uids]
    metas = [np.load(Path(series_dir) / f"{u}.meta.npy", allow_pickle=True).item() for u in uids]
    for m, n in zip(metas, metas[1:]):
        assert n["sl"][0] == m["sl"][-1] + 1
    offs = [(0, 0)]
    for a, b in zip(vols, vols[1:]):
        dy, dx = shift_to_match(np.asarray(a[-1]), np.asarray(b[0]))
        offs.append((offs[-1][0] + dy, offs[-1][1] + dx))
    ymin = min(o[0] for o in offs); xmin = min(o[1] for o in offs)
    ny = max(o[0] + v.shape[1] for o, v in zip(offs, vols)) - ymin
    nx = max(o[1] + v.shape[2] for o, v in zip(offs, vols)) - xmin
    nz = sum(v.shape[0] for v in vols)
    X0 = metas[0]["x0"] + xmin * SPACING
    Y0 = metas[0]["y0"] + ymin * SPACING
    t = [(m["x0"] - metas[0]["x0"] - o[1] * SPACING, m["y0"] - metas[0]["y0"] - o[0] * SPACING)
         for m, o in zip(metas, offs)]
    return dict(uids=uids, offs=offs, t=t, X0=X0, Y0=Y0, nx=nx, ny=ny, nz=nz,
                sl0=float(metas[0]["sl"][0]), z0=float(metas[0]["z"][0]),
                n_per_series=[v.shape[0] for v in vols])


# Zenodo concept DOI of the derived Visible Human dataset (resolves to the latest version).
DATASET_DOI = "10.5281/zenodo.24544425"

# CT slices (NLM image numbers) whose source image is a copy of another: the slice was lost and NLM put a copy
# of its neighbour in its place (notes of the IDC conversion,
# https://github.com/ImagingDataCommons/NLM-Visible-Human-Project-DICOM-Conversion; the pixel data of IDC
# VHP-M frozen instances 254 and 255 are byte-identical, REPORT.md).
DUPLICATE_CT_SLICES = {"VHP-M": {1260: 1259}, "VHP-F": {}}


def duplicate_note(subj, nlm):
    """The text that marks a derived CT slice made from a duplicated source image, or None."""
    src = DUPLICATE_CT_SLICES[subj].get(int(nlm))
    if src is None:
        return None
    return (f"the source image of NLM image {int(nlm)} is a copy of NLM image {src}: the original slice was lost "
            "(IDC conversion notes), so this slice repeats its neighbour")


def trial_context(ds, subject_id):
    """Clinical Trial Subject module, carrying the dataset DOI as IDC does for derived datasets
    (e.g. rcc_aid): OtherClinicalTrialProtocolIDsSequence with one item,
    ClinicalTrialProtocolID = <DOI> (no "doi:" prefix), IssuerOfClinicalTrialProtocolID = "DOI".
    The VHP source CT has no Clinical Trial attributes, so the Type 1 values are set here.
    The optional Clinical Trial Study and Series modules are not written: they would only hold
    empty Type 2 values, and Study-level ones would differ from the original IDC instances of the
    same study (dcentvfy)."""
    from pydicom.dataset import Dataset
    from pydicom.sequence import Sequence
    ds.ClinicalTrialSponsorName = "National Library of Medicine"
    ds.ClinicalTrialProtocolID = "NLM-Visible-Human-Project"
    ds.ClinicalTrialProtocolName = "NLM Visible Human Project"
    item = Dataset()
    item.ClinicalTrialProtocolID = DATASET_DOI
    item.IssuerOfClinicalTrialProtocolID = "DOI"
    ds.OtherClinicalTrialProtocolIDsSequence = Sequence([item])
    ds.ClinicalTrialSiteID = ""
    ds.ClinicalTrialSiteName = ""
    ds.ClinicalTrialSubjectID = subject_id
    return ds
