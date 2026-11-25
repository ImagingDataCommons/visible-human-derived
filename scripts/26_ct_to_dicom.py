"""Write the whole-body CT grid volume of 25_ct_grid.py as DICOM.

    26_ct_to_dicom.py <VHP-F|VHP-M> <coarse|fine> <sf|mf> <ctdicom dir> <dicom dir> [--crop k0:k1]

sf: CT Image Storage, one instance per slice, ImageType DERIVED\\SECONDARY\\AXIAL.
mf: Enhanced CT Image Storage, one instance with all frames (see write_mf).

Both forms go into the study of the first (head-first) IDC series, as new series, with one new
Frame of Reference per subject shared by both grids and both forms. Each slice or frame refers
to the IDC CT instance it was made from. Every instance carries the dataset DOI (vhp.trial_context).
Pixels: int16, stored = HU + 1024, RescaleIntercept -1024, slope 1, as in the source.
UIDs are deterministic (pydicom generate_uid with entropy sources), so a re-run gives the same
UIDs; a cropped test output (--crop) gets its own series and instance UIDs.

Output: <ctdicom dir>/<SUBJ>/<grid>/<form>[_crop<k0>-<k1>]/"""
import argparse
import datetime
import subprocess
import sys
from pathlib import Path

import nrrd
import numpy as np
import pandas as pd
import pydicom
from pydicom.dataset import Dataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.uid import ExplicitVRLittleEndian, generate_uid

sys.path.insert(0, str(Path(__file__).parent))
from vhp import SERIES, trial_context

CT_IMAGE = "1.2.840.10008.5.1.4.1.1.2"
ENHANCED_CT = "1.2.840.10008.5.1.4.1.1.2.1"
UID_TAG = ["visible-human-ct-dicom", "v1"]   # change the version to get new UIDs
SERIES_NUMBER = {("coarse", "sf"): 1001, ("coarse", "mf"): 1002, ("fine", "sf"): 1003, ("fine", "mf"): 1004}
# Equipment that made the derived series (General / Enhanced General Equipment)
MANUFACTURER = "idc-investigations"
MODEL = "visible-human/scripts/26_ct_to_dicom.py"
DEVICE_SERIAL = "0"
INTERCEPT = -1024


def code(value, scheme, meaning):
    c = Dataset()
    c.CodeValue, c.CodingSchemeDesignator, c.CodeMeaning = value, scheme, meaning
    return c


STITCHING = code("113090", "DCM", "Image stitching")
RESAMPLING = code("113085", "DCM", "Spatial resampling")
SOURCE_PURPOSE = code("121322", "DCM", "Source image for image processing operation")
ACQ_EQUIPMENT = code("109101", "DCM", "Acquisition Equipment")
ENTIRE_BODY = code("38266002", "SCT", "Entire body")


def uid(*parts):
    return generate_uid(entropy_srcs=UID_TAG + [str(p) for p in parts])


def git_version():
    try:
        return subprocess.run(["git", "describe", "--always", "--dirty"], capture_output=True, text=True,
                              cwd=Path(__file__).parent, check=True).stdout.strip()
    except Exception:
        return "unknown"


def read_grid(ctdicom, subj, grid):
    path = ctdicom / f"{subj}_{grid}_ct.nrrd"
    h = nrrd.read_header(str(path))
    raw = open(path, "rb").read(8192)
    off = raw.index(b"\n\n") + 2
    nx, ny, nz = (int(v) for v in h["sizes"])
    vol = np.memmap(path, dtype="<i2", mode="r", offset=off, shape=(nz, ny, nx))
    sd = np.asarray(h["space directions"], float)
    assert np.allclose(sd, np.diag([sd[0, 0], sd[0, 0], -1.0]))
    return vol, float(sd[0, 0]), np.asarray(h["space origin"], float)


def ds_str(v):
    """Slice-table value -> DICOM string ('' for missing)."""
    return "" if pd.isna(v) else str(v).strip()


def base_dataset(ref, subj, grid, form, sop_class, series_uid, n_series, sp, now):
    ds = Dataset()
    ds.file_meta = FileMetaDataset()
    ds.file_meta.TransferSyntaxUID = ExplicitVRLittleEndian
    ds.SOPClassUID = sop_class
    ds.InstanceCreationDate, ds.InstanceCreationTime = now.strftime("%Y%m%d"), now.strftime("%H%M%S")
    # Patient, Patient Study
    for kw in ("PatientName", "PatientID", "PatientBirthDate", "PatientSex"):
        setattr(ds, kw, ref.get(kw, ""))
    for kw in ("PatientAge", "AdditionalPatientHistory"):   # Type 3: copied only if the source has them
        if kw in ref:
            setattr(ds, kw, ref[kw].value)
    # General Study: the study of the first head-first series
    for kw in ("StudyInstanceUID", "StudyDate", "StudyTime", "ReferringPhysicianName", "StudyID",
               "AccessionNumber", "StudyDescription"):
        setattr(ds, kw, ref.get(kw, ""))
    # General Series
    ds.Modality = "CT"
    ds.SeriesInstanceUID = series_uid
    ds.SeriesNumber = SERIES_NUMBER[(grid, form)]
    ds.SeriesDate, ds.SeriesTime = ds.InstanceCreationDate, ds.InstanceCreationTime
    ds.SeriesDescription = (f"Whole-body CT stitched from {n_series} series, {sp:g} mm, "
                            + ("single-frame" if form == "sf" else "multi-frame"))
    ds.BodyPartExamined = "WHOLEBODY"
    ds.PatientPosition = "HFS"   # geometry is that of the head-first series
    # Frame of Reference: new, one per subject (both grids and forms)
    ds.FrameOfReferenceUID = uid(subj, "FrameOfReference")
    ds.PositionReferenceIndicator = ""
    # General Equipment: the software that made this series; the scanner is contributing equipment
    ds.Manufacturer = MANUFACTURER
    ds.ManufacturerModelName = MODEL
    ds.DeviceSerialNumber = DEVICE_SERIAL
    ds.SoftwareVersions = git_version()
    ds.PixelPaddingValue = 0
    eq = Dataset()
    for kw in ("Manufacturer", "ManufacturerModelName", "InstitutionName", "StationName", "SoftwareVersions"):
        if ref.get(kw):
            setattr(eq, kw, ref.get(kw))
    eq.PurposeOfReferenceCodeSequence = Sequence([ACQ_EQUIPMENT])
    eq.ContributionDescription = "CT acquisition, 1993"
    ds.ContributingEquipmentSequence = Sequence([eq])
    trial_context(ds, ref.PatientID)
    # Image Pixel
    ds.SamplesPerPixel = 1
    ds.PhotometricInterpretation = "MONOCHROME2"
    ds.BitsAllocated, ds.BitsStored, ds.HighBit, ds.PixelRepresentation = 16, 16, 15, 1
    ds.BurnedInAnnotation = "NO"
    ds.LossyImageCompression = "00"
    return ds


def derivation_text(r, sp, n_series):
    how = ("copied without interpolation" if r.exact else
           f"resampled from {r.native_spacing:g} mm to {sp:g} mm in-plane ("
           + (f"Gaussian anti-alias sigma {r.sigma:g} source px, " if r.sigma > 0 else "")
           + "bilinear, rounded)")
    return (f"Whole-body CT stitched from {n_series} 1 mm IDC CT series (visible-human 25_ct_grid.py): "
            f"source NLM image {r.slice_location}, translated into the patient coordinates of the first "
            f"head-first series (new Frame of Reference) and {how}")


def source_ref(r):
    s = Dataset()
    s.ReferencedSOPClassUID = r.source_sop_class
    s.ReferencedSOPInstanceUID = r.source_sop
    s.PurposeOfReferenceCodeSequence = Sequence([SOURCE_PURPOSE])
    return s


def common_instance_reference(ds, rows):
    """Common Instance Reference module for the source instances in rows."""
    by_study = {}
    for r in rows.itertuples():
        by_study.setdefault(r.source_study, {}).setdefault(r.source_series, []).append(r)

    def series_seq(series):
        out = []
        for su, rs in series.items():
            it = Dataset()
            it.SeriesInstanceUID = su
            refs = []
            for r in rs:
                i = Dataset()
                i.ReferencedSOPClassUID, i.ReferencedSOPInstanceUID = r.source_sop_class, r.source_sop
                refs.append(i)
            it.ReferencedInstanceSequence = Sequence(refs)
            out.append(it)
        return Sequence(out)

    if ds.StudyInstanceUID in by_study:
        ds.ReferencedSeriesSequence = series_seq(by_study[ds.StudyInstanceUID])
    other = [st for st in by_study if st != ds.StudyInstanceUID]
    if other:
        items = []
        for st in other:
            it = Dataset()
            it.StudyInstanceUID = st
            it.ReferencedSeriesSequence = series_seq(by_study[st])
            items.append(it)
        ds.StudiesContainingOtherReferencedInstancesSequence = Sequence(items)


def ct_acquisition(ds, r):
    """CT Image module acquisition attributes copied from the source slice. ReconstructionDiameter
    and TableHeight are not copied: they describe the source reconstruction, not these pixels."""
    ds.KVP = ds_str(r.KVP)
    ds.AcquisitionNumber = ""
    for kw in ("XRayTubeCurrent", "ExposureTime", "Exposure", "FilterType", "ConvolutionKernel",
               "DataCollectionDiameter", "DistanceSourceToDetector", "DistanceSourceToPatient",
               "GantryDetectorTilt", "RotationDirection"):
        v = ds_str(getattr(r, kw))
        if v:
            setattr(ds, kw, v)


def write_sf(vol, sp, origin, sl, subj, grid, ref, outdir, crop_tag, n_series, now):
    series_uid = uid(subj, grid, "sf", crop_tag, "series")
    for r in sl.itertuples():
        k = int(r.k)
        ds = base_dataset(ref, subj, grid, "sf", CT_IMAGE, series_uid, n_series, sp, now)
        ds.SOPInstanceUID = uid(subj, grid, "sf", crop_tag, "instance", k)
        ds.file_meta.MediaStorageSOPClassUID = CT_IMAGE
        ds.file_meta.MediaStorageSOPInstanceUID = ds.SOPInstanceUID
        # General Image
        ds.InstanceNumber = k + 1
        ds.ContentDate, ds.ContentTime = ds.InstanceCreationDate, ds.InstanceCreationTime
        ds.ImageType = ["DERIVED", "SECONDARY", "AXIAL"]
        ac_date, ac_time = ds_str(r.AcquisitionDate), ds_str(r.AcquisitionTime)
        if ac_date:
            ds.AcquisitionDate = ac_date
        if ac_time:
            ds.AcquisitionTime = ac_time
        ds.ImageComments = (f"NLM image {r.slice_location}; source FOV {float(r.ReconstructionDiameter):g} mm, "
                            f"pixel {r.native_spacing:g} mm; "
                            + ("copied" if r.exact else f"resampled to {sp:g} mm"))
        ds.DerivationDescription = derivation_text(r, sp, n_series)
        ds.DerivationCodeSequence = Sequence([STITCHING] + ([] if r.exact else [RESAMPLING]))
        ds.SourceImageSequence = Sequence([source_ref(r)])
        # Image Plane
        ds.PixelSpacing = [f"{sp:g}", f"{sp:g}"]
        ds.ImageOrientationPatient = [1, 0, 0, 0, 1, 0]
        z = origin[2] - k
        ds.ImagePositionPatient = [f"{origin[0]:.6f}".rstrip("0").rstrip("."),
                                   f"{origin[1]:.6f}".rstrip("0").rstrip("."), f"{z:g}"]
        ds.SliceThickness = "1"
        ds.SliceLocation = f"{z:g}"
        # Image Pixel, CT Image
        ds.Rows, ds.Columns = vol.shape[1], vol.shape[2]
        ds.RescaleIntercept, ds.RescaleSlope, ds.RescaleType = INTERCEPT, 1, "HU"
        ct_acquisition(ds, r)
        ds.WindowCenter, ds.WindowWidth = 40, 400
        common_instance_reference(ds, sl[sl.k == k])
        ds.PixelData = (vol[k].astype(np.int32) - INTERCEPT).astype("<i2").tobytes()
        ds["PixelData"].VR = "OW"
        ds.save_as(outdir / f"{k:04d}.dcm", enforce_file_format=True)
    return series_uid


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("subj", choices=list(SERIES))
    ap.add_argument("grid", choices=["coarse", "fine"])
    ap.add_argument("form", choices=["sf", "mf"])
    ap.add_argument("ctdicom", type=Path)
    ap.add_argument("dicom", type=Path)
    ap.add_argument("--crop")
    a = ap.parse_args()
    vol, sp, origin = read_grid(a.ctdicom, a.subj, a.grid)
    sl = pd.read_csv(a.ctdicom / f"{a.subj}_{a.grid}_slices.csv", dtype=str, keep_default_na=False)
    for c in ("k", "slice_location", "exact", "series_idx"):
        sl[c] = sl[c].astype(int)
    for c in ("native_spacing", "factor", "sigma", "z"):
        sl[c] = sl[c].astype(float)
    sl = sl.sort_values("k").reset_index(drop=True)
    assert len(sl) == vol.shape[0] and (sl.k.values == np.arange(len(sl))).all()
    assert np.allclose(sl.z.values, origin[2] - sl.k.values)
    crop_tag = ""
    if a.crop:
        k0, k1 = (int(v) for v in a.crop.split(":"))
        sl = sl[(sl.k >= k0) & (sl.k < k1)]
        crop_tag = f"crop{k0}-{k1}"
    first = SERIES[a.subj][0]
    ref = pydicom.dcmread(next((a.dicom / a.subj / first).glob("*.dcm")), stop_before_pixels=True)
    n_series = len(SERIES[a.subj])
    outdir = a.ctdicom / a.subj / a.grid / (a.form + (f"_{crop_tag}" if crop_tag else ""))
    outdir.mkdir(parents=True, exist_ok=True)
    for f in outdir.glob("*.dcm"):
        f.unlink()
    now = datetime.datetime.now()
    if a.form == "sf":
        su = write_sf(vol, sp, origin, sl, a.subj, a.grid, ref, outdir, crop_tag, n_series, now)
    else:
        raise SystemExit("mf: not implemented yet")
    print(f"{a.subj} {a.grid} {a.form}: {len(sl)} slices -> {outdir} (series {su})")


if __name__ == "__main__":
    main()
