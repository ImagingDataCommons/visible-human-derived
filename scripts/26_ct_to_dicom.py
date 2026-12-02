"""Write the whole-body CT grid volume of 25_ct_grid.py as DICOM.

    26_ct_to_dicom.py <VHP-F|VHP-M> <coarse|fine> <sf|mf> <ctdicom dir> <dicom dir> [--crop k0:k1]

sf: CT Image Storage, one instance per slice, ImageType DERIVED\\SECONDARY\\AXIAL.
mf: Enhanced CT Image Storage, one instance with all frames (see write_mf). Frames are stored
    in ascending z (feet first), i.e. along the normal of the image plane: 3D Slicer 5.12 places
    the frames of a multi-frame instance along +normal from the first frame, whatever their
    Plane Position, and showed head-first frame order upside down.

Both forms go into the study of the first (head-first) IDC series, as new series, with one new
Frame of Reference per subject shared by both grids and both forms. Each slice refers to the IDC
CT instance it was made from (Source Image Sequence); each frame names its NLM image in Frame Label, and
the multi-frame instance lists all its source instances in Source Image Evidence Sequence (see write_mf).
Every instance carries the dataset DOI (vhp.trial_context).
Pixels: int16, stored = HU + 1024, RescaleIntercept -1024, slope 1, as in the source.
UIDs are deterministic (pydicom generate_uid with entropy sources), so a re-run gives the same
UIDs; a cropped test output (--crop) gets its own series and instance UIDs, a "TEST crop"
SeriesDescription and SeriesNumber 9000 + n, so it cannot be mistaken for the full series.
SliceLocation (sf) is the NLM image number, as in the IDC source. A slice made from a source image that is a
copy of its neighbour (vhp.DUPLICATE_CT_SLICES: VHP-M 1260) says so in ImageComments (sf) or in the frame's
FrameComments (mf).

Output: <ctdicom dir>/<SUBJ>/<grid>/<form>[_crop<k0>-<k1>]/"""
import argparse
import datetime
import functools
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
from vhp import SERIES, duplicate_note, trial_context

CT_IMAGE = "1.2.840.10008.5.1.4.1.1.2"
ENHANCED_CT = "1.2.840.10008.5.1.4.1.1.2.1"
UID_TAG = ["visible-human-ct-dicom", "v1"]   # fixed UID namespace label; change the version to get new UIDs
# part of the mf UIDs: the head-first frame order of 2026-11-26, and the per-frame Derivation Image of 73d0131
# (2026-12-02, too large for Google's DICOMweb metadata; see write_mf), had other UIDs
MF_LAYOUT = "z-ascending-shared-derivation"
# Google Cloud Healthcare leaves any sequence over about 1 MiB out of DICOMweb metadata responses (DICOM
# conformance statement), and OHIF then cannot place the frames. 27_ct_dicom_qc.py checks every top-level sequence
# against this, with a margin.
METADATA_SEQUENCE_LIMIT = 0.9 * 2**20
# part of the series/instance UIDs: the fine grids before 2026-11-28 had Columns x Rows not a multiple
# of 8 (996 x 991, 929 x 982) and other UIDs; the coarse UIDs are unchanged
GRID_UID = {"coarse": "coarse", "fine": "fine-rows-to-8"}
SERIES_NUMBER = {("coarse", "sf"): 1001, ("coarse", "mf"): 1002, ("fine", "sf"): 1003, ("fine", "mf"): 1004}
# Equipment that made the derived series (General / Enhanced General Equipment)
MANUFACTURER = "Imaging Data Commons"           # user decision, 2026-12-01; the software is ManufacturerModelName and SoftwareVersions
MODEL = "scripts/26_ct_to_dicom.py"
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


@functools.lru_cache(maxsize=None)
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


def base_dataset(ref, subj, grid, form, sop_class, series_uid, n_series, sp, now, crop_tag=""):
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
    ds.SeriesNumber = SERIES_NUMBER[(grid, form)] + (8000 if crop_tag else 0)
    ds.SeriesDate, ds.SeriesTime = ds.InstanceCreationDate, ds.InstanceCreationTime
    if crop_tag:   # LO, at most 64 characters
        ds.SeriesDescription = f"TEST {crop_tag} {form}: whole-body CT {sp:g} mm"
    else:
        ds.SeriesDescription = (f"Whole-body CT stitched from {n_series} series, {sp:g} mm, "
                                + ("single-frame" if form == "sf" else "multi-frame"))
    assert len(ds.SeriesDescription) <= 64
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
    return (f"Whole-body CT stitched from {n_series} 1 mm IDC CT series (visible-human-derived 25_ct_grid.py): "
            f"source NLM image {r.slice_location}, translated into the patient coordinates of the first "
            f"head-first series (new Frame of Reference) and {how}")


def mf_derivation_text(rows, sp, n_series, sf_number):
    """Derivation Description of the multi-frame instance, for all frames (shared Derivation Image)."""
    n, rs = len(rows), [r for r in rows if not r.exact]
    copied = "copied without interpolation (Frame Type value 4 NONE)"
    resampled = ""
    if rs:
        native = ", ".join(f"{v:g}" for v in sorted({float(r.native_spacing) for r in rs}))
        n_aa = sum(r.sigma > 0 for r in rs)
        aa = ("" if n_aa == 0 else "Gaussian anti-alias, " if n_aa == len(rs) else
              "Gaussian anti-alias where downsampled, ")
        resampled = (f"resampled in-plane from {native} mm to {sp:g} mm ({aa}bilinear, rounded; "
                     "Frame Type value 4 RESAMPLED)")
    how = (f"all {n} frames {copied}" if not rs else f"all {n} frames {resampled}" if len(rs) == n else
           f"of the {n} frames, {n - len(rs)} are {copied} and {len(rs)} are {resampled}")
    text = (f"Whole-body CT stitched from {n_series} 1 mm IDC CT series (visible-human-derived 25_ct_grid.py), "
            "translated into the patient coordinates of the first head-first series (new Frame of Reference); "
            f"{how}. Frame Label names the source NLM image of each frame; single-frame series {sf_number} of the "
            "same grid references the source instance of each slice.")
    assert len(text) <= 1024, "Derivation Description is ST, at most 1024 characters"
    return text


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
    series_uid = uid(subj, GRID_UID[grid], "sf", crop_tag, "series")
    for r in sl.itertuples():
        k = int(r.k)
        ds = base_dataset(ref, subj, grid, "sf", CT_IMAGE, series_uid, n_series, sp, now, crop_tag)
        ds.SOPInstanceUID = uid(subj, GRID_UID[grid], "sf", crop_tag, "instance", k)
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
        if duplicate_note(subj, r.slice_location):
            ds.ImageComments += "; " + duplicate_note(subj, r.slice_location)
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
        # The NLM image number, as in the IDC source CT, where it is the number of the cryosection at the same
        # level (the CT and anatomic slices were renumbered to correspond; IDC conversion notes). It is a
        # position in mm, increasing toward the feet (user decision B, 2026-12-01).
        ds.SliceLocation = str(int(r.slice_location))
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


def seq(item):
    return Sequence([item])


def ds_item(**kw):
    d = Dataset()
    for k, v in kw.items():
        setattr(d, k, v)
    return d


def hierarchical_refs(rows):
    """Hierarchical SOP Instance Reference macro items (study > series > SOP) for the sources."""
    out = []
    for st, b in rows.groupby("source_study", sort=False):
        series = []
        for se, c in b.groupby("source_series", sort=False):
            series.append(ds_item(SeriesInstanceUID=se, ReferencedSOPSequence=Sequence(
                [ds_item(ReferencedSOPClassUID=r.source_sop_class, ReferencedSOPInstanceUID=r.source_sop)
                 for r in c.itertuples()])))
        out.append(ds_item(StudyInstanceUID=st, ReferencedSeriesSequence=Sequence(series)))
    return Sequence(out)


def write_mf(vol, sp, origin, sl, subj, grid, ref, outdir, crop_tag, n_series, now):
    """Enhanced CT Image, all frames in one instance.

    Frames are in ascending z (frame 1 = most inferior slice, In-Stack Position = frame number),
    i.e. along the normal (row x column direction) of the image plane. DICOM leaves the frame order
    to the writer (PS3.3 C.7.6.17), but 3D Slicer 5.12 stacks the frames of a single multi-frame
    file along +normal from frame 1 and ignores their Plane Position, so the opposite order showed
    upside down there. highdicom and SimpleITK read either order correctly.

    Functional groups whose content is the same for every frame are written once, in the shared
    group; the others per frame. Frame Type Value 4 is NONE for frames copied without
    interpolation and RESAMPLED otherwise; image-level Image Type is MIXED where frames differ.

    Derivation Image is in the shared group, with an empty Source Image Sequence (Type 2), and each frame
    names its source in Frame Label ("NLM image <n>"). A per-frame Derivation Image with each frame's
    source reference made the Per-frame Functional Groups Sequence 1.7-1.9 MiB, and Google Cloud
    Healthcare leaves sequences over about 1 MiB out of DICOMweb metadata, so OHIF found no frame
    positions (METADATA_SEQUENCE_LIMIT). The UID of each frame's source is in the single-frame series of
    the same grid, at the same position, and all sources are in Source Image Evidence Sequence."""
    series_uid = uid(subj, GRID_UID[grid], "mf", MF_LAYOUT, crop_tag, "series")
    ds = base_dataset(ref, subj, grid, "mf", ENHANCED_CT, series_uid, n_series, sp, now, crop_tag)
    ds.SOPInstanceUID = uid(subj, GRID_UID[grid], "mf", MF_LAYOUT, crop_tag, "instance")
    ds.file_meta.MediaStorageSOPClassUID = ENHANCED_CT
    ds.file_meta.MediaStorageSOPInstanceUID = ds.SOPInstanceUID
    rows = list(sl.sort_values("k", ascending=False).itertuples())   # ascending z = descending k
    n = len(rows)
    # irradiation events: none were recorded in 1993; one UID per source series, made here
    irr = {s: uid(subj, "IrradiationEvent", s) for s in sl.source_series.unique()}

    def frame_type(r):
        return ["DERIVED", "PRIMARY", "VOLUME", "NONE" if r.exact else "RESAMPLED"]

    per = []   # per frame: {sequence keyword: item}
    for pos, r in enumerate(rows, start=1):
        k = int(r.k)
        z = origin[2] - k
        g = {}
        fc = ds_item(StackID="1", InStackPositionNumber=pos, DimensionIndexValues=[1, pos])
        ad, at = ds_str(r.AcquisitionDate), ds_str(r.AcquisitionTime)
        if ad and at:
            fc.FrameAcquisitionDateTime = ad + at
        fc.FrameLabel = f"NLM image {r.slice_location}"
        if duplicate_note(subj, r.slice_location):
            fc.FrameComments = duplicate_note(subj, r.slice_location)
        g["FrameContentSequence"] = fc
        g["PlanePositionSequence"] = ds_item(ImagePositionPatient=[
            f"{origin[0]:.6f}".rstrip("0").rstrip("."), f"{origin[1]:.6f}".rstrip("0").rstrip("."), f"{z:g}"])
        g["IrradiationEventIdentificationSequence"] = ds_item(IrradiationEventUID=irr[r.source_series])
        g["CTImageFrameTypeSequence"] = ds_item(
            FrameType=frame_type(r), PixelPresentation="MONOCHROME", VolumetricProperties="VOLUME",
            VolumeBasedCalculationTechnique="NONE")
        g["CTExposureSequence"] = ds_item(
            ExposureTimeInms=float(r.ExposureTime), XRayTubeCurrentInmA=float(r.XRayTubeCurrent),
            ExposureInmAs=float(r.Exposure), ExposureModulationType="NONE")
        per.append(g)
    shared = {
        "PixelMeasuresSequence": ds_item(PixelSpacing=[f"{sp:g}", f"{sp:g}"], SliceThickness="1",
                                         SpacingBetweenSlices="1"),
        "PlaneOrientationSequence": ds_item(ImageOrientationPatient=[1, 0, 0, 0, 1, 0]),
        "PixelValueTransformationSequence": ds_item(RescaleIntercept=INTERCEPT, RescaleSlope=1, RescaleType="HU"),
        "FrameVOILUTSequence": ds_item(WindowCenter=40, WindowWidth=400),
        "FrameAnatomySequence": ds_item(AnatomicRegionSequence=seq(ENTIRE_BODY), FrameLaterality="U"),
        "DerivationImageSequence": ds_item(
            DerivationDescription=mf_derivation_text(rows, sp, n_series, SERIES_NUMBER[(grid, "sf")]),
            DerivationCodeSequence=Sequence([STITCHING] + ([] if all(r.exact for r in rows) else [RESAMPLING])),
            SourceImageSequence=Sequence([])),
    }
    # a macro identical in every frame moves to the shared group (Frame Content never does)
    for kw in list(per[0]):
        if kw in ("FrameContentSequence", "PlanePositionSequence"):
            continue
        if all(g[kw] == per[0][kw] for g in per):
            shared[kw] = per[0][kw]
            for g in per:
                del g[kw]
    sh = Dataset()
    for kw in sorted(shared):
        setattr(sh, kw, seq(shared[kw]))
    ds.SharedFunctionalGroupsSequence = seq(sh)
    items = []
    for g in per:
        it = Dataset()
        for kw in sorted(g):
            setattr(it, kw, seq(g[kw]))
        items.append(it)
    ds.PerFrameFunctionalGroupsSequence = Sequence(items)
    # Multi-frame Functional Groups, Multi-frame Dimension
    ds.InstanceNumber = 1
    ds.ContentDate, ds.ContentTime = ds.InstanceCreationDate, ds.InstanceCreationTime
    ds.NumberOfFrames = n
    dim_uid = uid(subj, GRID_UID[grid], "mf", MF_LAYOUT, crop_tag, "dimension")
    ds.DimensionOrganizationSequence = seq(ds_item(DimensionOrganizationUID=dim_uid))
    ds.DimensionOrganizationType = "3D"
    ds.DimensionIndexSequence = Sequence([
        ds_item(DimensionOrganizationUID=dim_uid, DimensionIndexPointer=0x00209056,
                FunctionalGroupPointer=0x00209111, DimensionDescriptionLabel="Stack ID"),
        ds_item(DimensionOrganizationUID=dim_uid, DimensionIndexPointer=0x00209057,
                FunctionalGroupPointer=0x00209111, DimensionDescriptionLabel="In-Stack Position Number")])
    # Enhanced CT Image
    fts = [frame_type(r) for r in rows]
    ds.ImageType = [fts[0][i] if all(f[i] == fts[0][i] for f in fts) else "MIXED" for i in range(4)]
    ds.PixelPresentation, ds.VolumetricProperties = "MONOCHROME", "VOLUME"
    ds.VolumeBasedCalculationTechnique = "NONE"
    ds.ContentQualification = "RESEARCH"
    ds.PresentationLUTShape = "IDENTITY"
    ds.AcquisitionNumber = 1
    ds.SourceImageEvidenceSequence = hierarchical_refs(sl)
    ds.AcquisitionContextSequence = Sequence([])
    # no Common Instance Reference module (U): it would repeat SourceImageEvidenceSequence
    # Image Pixel: frame i is slice k1 - 1 - i (ascending z), stored = HU + 1024
    ds.Rows, ds.Columns = vol.shape[1], vol.shape[2]
    k1, k0 = int(rows[0].k) + 1, int(rows[-1].k)
    assert [int(r.k) for r in rows] == list(range(k1 - 1, k0 - 1, -1))
    zs = [origin[2] - int(r.k) for r in rows]
    assert all(b - a == 1 for a, b in zip(zs, zs[1:])), "frames must ascend along the normal (+z)"
    px = np.empty((n, vol.shape[1], vol.shape[2]), "<i2")
    for i in range(0, n, 64):
        j = min(i + 64, n)
        px[i:j] = vol[k1 - j:k1 - i][::-1] - INTERCEPT
    assert px.nbytes < 2**32 - 2, "uncompressed Pixel Data over the 32-bit length limit"
    ds.PixelData = px.tobytes()
    ds["PixelData"].VR = "OW"
    del px
    ds.save_as(outdir / f"{subj}_{grid}_enhanced_ct.dcm", enforce_file_format=True)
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
        su = write_mf(vol, sp, origin, sl, a.subj, a.grid, ref, outdir, crop_tag, n_series, now)
    print(f"{a.subj} {a.grid} {a.form}: {len(sl)} slices -> {outdir} (series {su})")


if __name__ == "__main__":
    main()
