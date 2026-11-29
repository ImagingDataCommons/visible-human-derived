"""Write the 1 mm colour cryosection volume of 33_xc_downsample.py as DICOM.

    34_xc_to_dicom.py <VHP-F|VHP-M> <sf|mf> <cryo dir> <out dir> [--crop k0:k1]

sf: Secondary Capture Image Storage, one instance per slice, with the Image Plane module and the
    Frame of Reference module; each slice lists the IDC photos it was averaged from (Source Image Sequence).
mf: Multi-frame True Color Secondary Capture Image Storage, one instance with all slices as frames, with
    the Pixel Measures, Plane Position (Patient) and Plane Orientation (Patient) functional groups (the
    only ones PS3.3 A.8.5.4 allows) and the Frame of Reference module. Frames are stored along the normal
    of the image plane, because 3D Slicer stacks the frames of a single multi-frame file along +normal
    (see 26_ct_to_dicom.py). With IOP (1,0,0, 0,-1,0) the normal is (0,0,-1), toward the feet, so
    frame 1 is the most superior slice and frame n the most inferior (unlike the CT). The functional groups
    cannot carry per-frame source references, so all source photos are listed once, in frame order,
    in the image-level Source Image Sequence; each frame shares the Frame of Reference of its sources,
    so its sources are also the photos at its position.

Both forms go into the IDC cryosection (XC) study of the subject, as new series, and use the Frame of
Reference of the IDC full-colour series: the slices are the source photos block-averaged in place, not
registered or moved. Modality XC. RGB, 8 bit, pixel-interleaved, uncompressed. Every instance carries
the dataset DOI (vhp.trial_context). UIDs are deterministic (see 26_ct_to_dicom.py); a --crop test
output gets its own UIDs, a "TEST" SeriesDescription and SeriesNumber + 8000.

Output: <out dir>/<SUBJ>/<form>[_crop<k0>-<k1>]/"""
import argparse
import datetime
import functools
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pydicom
from pydicom.dataset import Dataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.uid import ExplicitVRLittleEndian, generate_uid

sys.path.insert(0, str(Path(__file__).parent))
from vhp import trial_context

SC = "1.2.840.10008.5.1.4.1.1.7"
TRUE_COLOR_MF_SC = "1.2.840.10008.5.1.4.1.1.7.4"
UID_TAG = ["visible-human-xc-dicom", "v1"]   # fixed UID namespace label; change the version to get new UIDs
SERIES_NUMBER = {"sf": 1101, "mf": 1102}
MANUFACTURER = "visible-human-dicom"          # this repository; TODO: its URL once it is public
MODEL = "scripts/34_xc_to_dicom.py"
DEVICE_SERIAL = "0"


def code(value, scheme, meaning):
    c = Dataset()
    c.CodeValue, c.CodingSchemeDesignator, c.CodeMeaning = value, scheme, meaning
    return c


RESAMPLING = code("113085", "DCM", "Spatial resampling")
MEAN = code("113049", "DCM", "Pixel by pixel mean")
SOURCE_PURPOSE = code("121322", "DCM", "Source image for image processing operation")
ACQ_EQUIPMENT = code("109101", "DCM", "Acquisition Equipment")


def uid(*parts):
    return generate_uid(entropy_srcs=UID_TAG + [str(p) for p in parts])


@functools.lru_cache(maxsize=None)
def git_version():
    try:
        return subprocess.run(["git", "describe", "--always", "--dirty"], capture_output=True, text=True,
                              cwd=Path(__file__).parent, check=True).stdout.strip()
    except Exception:
        return "unknown"


def fmt(v):
    return f"{v:.6f}".rstrip("0").rstrip(".")


def read_volume(cryo, subj):
    stem = cryo / f"{subj}_xc_rgb_1mm"
    meta = json.loads(stem.with_suffix(".json").read_text())
    vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
    sl = pd.read_csv(f"{stem}_slices.csv", dtype={"black_instance_numbers": str, "instance_numbers": str})
    sl = sl.sort_values("slice").reset_index(drop=True)
    assert len(sl) == meta["shape"][0] and (sl.slice.values == np.arange(len(sl))).all(), "volume not complete"
    return vol, meta, sl


def sources(r, sop_of):
    """(InstanceNumber, SOPInstanceUID) of the photos slice r was made from: the non-black ones, or all
    of them if every photo at that position is black."""
    inst = [int(i) for i in str(r.instance_numbers).split(";")]
    black = {int(i) for i in str(r.black_instance_numbers).split(";")} if isinstance(r.black_instance_numbers, str) else set()
    used = [i for i in inst if i not in black] or inst
    return [(i, sop_of[i]) for i in used]


def source_item(sop):
    s = Dataset()
    s.ReferencedSOPClassUID = SC
    s.ReferencedSOPInstanceUID = sop
    s.PurposeOfReferenceCodeSequence = Sequence([SOURCE_PURPOSE])
    return s


def derivation(r, meta, subj, srcs):
    sp = meta["pixel_spacing"]
    photos = ", ".join(f"NLM image {i // 10}{'abc'[i % 10]}" if subj == "VHP-F" else f"NLM image {i}"
                       for i, _ in srcs)
    text = (f"Mean of each 3x3 block of source pixels ({meta['source_pixel_spacing']:g} mm to {sp:g} mm) of "
            + (f"the mean of {len(srcs)} photos" if len(srcs) > 1 else "one photo")
            + f" ({photos}); positions as in the source (same Frame of Reference)")
    if r.n_photos == 0:
        text += "; every source photo at this position is black"
    return text[:1024], ([RESAMPLING, MEAN] if len(srcs) > 1 else [RESAMPLING])


def base_dataset(ref, subj, form, sop_class, series_uid, meta, now, crop_tag):
    ds = Dataset()
    ds.file_meta = FileMetaDataset()
    ds.file_meta.TransferSyntaxUID = ExplicitVRLittleEndian
    ds.SOPClassUID = sop_class
    ds.InstanceCreationDate, ds.InstanceCreationTime = now.strftime("%Y%m%d"), now.strftime("%H%M%S")
    # Patient; General Study: the IDC cryosection study of the subject
    for kw in ("PatientName", "PatientID", "PatientBirthDate", "PatientSex", "StudyInstanceUID", "StudyDate",
               "StudyTime", "ReferringPhysicianName", "StudyID", "AccessionNumber", "StudyDescription"):
        setattr(ds, kw, ref.get(kw, ""))
    assert ds.StudyInstanceUID == meta["study_uid"]
    # General Series
    ds.Modality = "XC"
    ds.SeriesInstanceUID = series_uid
    ds.SeriesNumber = SERIES_NUMBER[form] + (8000 if crop_tag else 0)
    ds.SeriesDate, ds.SeriesTime = ds.InstanceCreationDate, ds.InstanceCreationTime
    what = f"Full colour cryosections, {meta['pixel_spacing']:g} mm"
    ds.SeriesDescription = (f"TEST {crop_tag} {form}: {what}" if crop_tag else
                            f"{what}, " + ("single-frame" if form == "sf" else "multi-frame"))
    assert len(ds.SeriesDescription) <= 64
    ds.BodyPartExamined = "WHOLEBODY"
    # Frame of Reference: that of the IDC full-colour series
    ds.FrameOfReferenceUID = meta["frame_of_reference_uid"]
    assert ds.FrameOfReferenceUID == ref.FrameOfReferenceUID
    ds.PositionReferenceIndicator = ref.get("PositionReferenceIndicator", "")
    # General Equipment: the software that made this series; the camera is contributing equipment
    ds.Manufacturer = MANUFACTURER
    ds.ManufacturerModelName = MODEL
    ds.DeviceSerialNumber = DEVICE_SERIAL
    ds.SoftwareVersions = git_version()
    eq = Dataset()
    for kw in ("Manufacturer", "ManufacturerModelName"):
        if ref.get(kw):
            setattr(eq, kw, ref.get(kw))
    eq.PurposeOfReferenceCodeSequence = Sequence([ACQ_EQUIPMENT])
    eq.ContributionDescription = "Cryosection photography (Fullcolor - direct digital)"
    ds.ContributingEquipmentSequence = Sequence([eq])
    # SC Equipment
    ds.ConversionType = "WSD"
    trial_context(ds, ref.PatientID)
    # Image Pixel: RGB, 8 bit, pixel-interleaved
    ds.SamplesPerPixel = 3
    ds.PhotometricInterpretation = "RGB"
    ds.PlanarConfiguration = 0
    ds.BitsAllocated, ds.BitsStored, ds.HighBit, ds.PixelRepresentation = 8, 8, 7, 0
    ds.Rows, ds.Columns = meta["shape"][1], meta["shape"][2]
    ds.BurnedInAnnotation = "NO"     # the photos show a gray scale and a slice-number tag only
    ds.LossyImageCompression = "00"
    ds.ImageType = ["DERIVED", "SECONDARY"]
    # General Image, Type 2C for SC (the Image Plane module is optional there): rows run toward the
    # patient's left, columns toward anterior, as IOP (1,0,0, 0,-1,0) says; the source leaves it empty
    assert meta["image_orientation_patient"] == [1, 0, 0, 0, -1, 0]
    ds.PatientOrientation = ["L", "A"]
    return ds


def ipp(meta, r):
    return [fmt(meta["ipp_xy"][0]), fmt(meta["ipp_xy"][1]), fmt(r.ipp_z)]


def write_sf(vol, meta, sl, subj, ref, sop_of, outdir, crop_tag, now):
    series_uid = uid(subj, "sf", crop_tag, "series")
    for r in sl.itertuples():
        k = int(r.slice)
        ds = base_dataset(ref, subj, "sf", SC, series_uid, meta, now, crop_tag)
        ds.SOPInstanceUID = uid(subj, "sf", crop_tag, "instance", k)
        ds.file_meta.MediaStorageSOPClassUID = SC
        ds.file_meta.MediaStorageSOPInstanceUID = ds.SOPInstanceUID
        ds.InstanceNumber = k + 1
        ds.ContentDate, ds.ContentTime = ds.InstanceCreationDate, ds.InstanceCreationTime
        srcs = sources(r, sop_of)
        ds.DerivationDescription, codes = derivation(r, meta, subj, srcs)
        ds.DerivationCodeSequence = Sequence(codes)
        ds.SourceImageSequence = Sequence([source_item(s) for _, s in srcs])
        ds.ImageComments = f"NLM slice location {r.slice_location:g}; {r.n_photos} photos averaged" + (
            f", {r.n_black} black photos left out" if r.n_black and r.n_photos else "")
        # Image Plane
        ds.PixelSpacing = [fmt(meta["pixel_spacing"])] * 2
        ds.ImageOrientationPatient = meta["image_orientation_patient"]
        ds.ImagePositionPatient = ipp(meta, r)
        ds.SliceThickness = "1"
        ds.SliceLocation = fmt(r.slice_location)
        # Common Instance Reference: the source series, in this study
        refs = Dataset()
        refs.SeriesInstanceUID = meta["source_series_uid"]
        refs.ReferencedInstanceSequence = Sequence([
            Dataset() for _ in srcs])
        for it, (_, s) in zip(refs.ReferencedInstanceSequence, srcs):
            it.ReferencedSOPClassUID, it.ReferencedSOPInstanceUID = SC, s
        ds.ReferencedSeriesSequence = Sequence([refs])
        ds.PixelData = np.ascontiguousarray(vol[k]).tobytes()
        ds["PixelData"].VR = "OB"
        ds.save_as(outdir / f"{k:04d}.dcm", enforce_file_format=True)
    return series_uid


def ds_item(**kw):
    d = Dataset()
    for k, v in kw.items():
        setattr(d, k, v)
    return d


def write_mf(vol, meta, sl, subj, ref, sop_of, outdir, crop_tag, now):
    series_uid = uid(subj, "mf", crop_tag, "series")
    ds = base_dataset(ref, subj, "mf", TRUE_COLOR_MF_SC, series_uid, meta, now, crop_tag)
    ds.SOPInstanceUID = uid(subj, "mf", crop_tag, "instance")
    ds.file_meta.MediaStorageSOPClassUID = TRUE_COLOR_MF_SC
    ds.file_meta.MediaStorageSOPInstanceUID = ds.SOPInstanceUID
    ds.InstanceNumber = 1
    ds.ContentDate, ds.ContentTime = ds.InstanceCreationDate, ds.InstanceCreationTime
    rows = list(sl.sort_values("slice").itertuples())   # along the normal (0,0,-1): superior to inferior
    normal = np.cross(meta["image_orientation_patient"][:3], meta["image_orientation_patient"][3:])
    assert np.allclose(normal, [0, 0, -1])
    d = [float(np.dot([*meta["ipp_xy"], r.ipp_z], normal)) for r in rows]
    assert all(abs(b - a - 1) < 1e-3 for a, b in zip(d, d[1:])), "frames must step +1 mm along the normal"
    n = len(rows)
    # General Image: derivation and all sources, in frame order
    all_src, multi = [], False
    for r in rows:
        s = sources(r, sop_of)
        multi |= len(s) > 1
        all_src += [x for _, x in s]
    sp = meta["pixel_spacing"]
    ds.DerivationDescription = (
        f"Each frame is the mean of each 3x3 block of source pixels ({meta['source_pixel_spacing']:g} mm to "
        f"{sp:g} mm) of " + ("the mean of the photos of one NLM mm (black photos left out)" if multi else
                             "one photo")
        + "; positions as in the source (same Frame of Reference). Frame 1 is the most superior slice; the "
          "Source Image Sequence lists the source photos in frame order")
    ds.DerivationCodeSequence = Sequence([RESAMPLING, MEAN] if multi else [RESAMPLING])
    ds.SourceImageSequence = Sequence([source_item(s) for s in all_src])
    # Multi-frame, SC Multi-frame Image (Frame Increment Pointer -> Slice Location Vector)
    ds.NumberOfFrames = n
    ds.FrameIncrementPointer = 0x00182005
    ds.SliceLocationVector = [fmt(r.slice_location) for r in rows]
    # Multi-frame Functional Groups
    sh = Dataset()
    sh.PixelMeasuresSequence = Sequence([ds_item(PixelSpacing=[fmt(sp)] * 2, SliceThickness="1",
                                                 SpacingBetweenSlices="1")])
    sh.PlaneOrientationSequence = Sequence([ds_item(ImageOrientationPatient=meta["image_orientation_patient"])])
    ds.SharedFunctionalGroupsSequence = Sequence([sh])
    ds.PerFrameFunctionalGroupsSequence = Sequence([
        ds_item(PlanePositionSequence=Sequence([ds_item(ImagePositionPatient=ipp(meta, r))])) for r in rows])
    # Pixel Data: frame i (0-based) = slice k0 + i
    k0 = int(rows[0].slice)
    assert [int(r.slice) for r in rows] == list(range(k0, k0 + n))
    px = np.ascontiguousarray(vol[k0:k0 + n])
    assert px.nbytes < 2**32 - 2, "uncompressed Pixel Data over the 32-bit length limit"
    ds.PixelData = px.tobytes()
    ds["PixelData"].VR = "OB"
    del px
    ds.save_as(outdir / f"{subj}_xc_rgb_1mm_mf.dcm", enforce_file_format=True)
    return series_uid


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("subj", choices=["VHP-F", "VHP-M"])
    ap.add_argument("form", choices=["sf", "mf"])
    ap.add_argument("cryo", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--crop")
    a = ap.parse_args()
    if a.crop:   # a partial volume is allowed for a crop: only the slices in the crop must be done
        stem = a.cryo / f"{a.subj}_xc_rgb_1mm"
        meta = json.loads(stem.with_suffix(".json").read_text())
        vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
        sl = pd.read_csv(f"{stem}_slices.csv", dtype={"black_instance_numbers": str, "instance_numbers": str})
        k0, k1 = (int(v) for v in a.crop.split(":"))
        sl = sl[(sl.slice >= k0) & (sl.slice < k1)].sort_values("slice").reset_index(drop=True)
        assert (sl.slice.values == np.arange(k0, k1)).all(), "crop slices not all done"
        crop_tag = f"crop{k0}-{k1}"
    else:
        vol, meta, sl = read_volume(a.cryo, a.subj)
        crop_tag = ""
    h = pd.read_csv(a.cryo / "xc_headers.csv", usecols=["PatientID", "SeriesInstanceUID", "InstanceNumber",
                                                         "SOPInstanceUID"])
    h = h[h.SeriesInstanceUID == meta["source_series_uid"]]
    sop_of = dict(zip(h.InstanceNumber.astype(int), h.SOPInstanceUID))
    ref = pydicom.dcmread(next((a.cryo / "sample" / a.subj).glob("*.dcm")), stop_before_pixels=True)
    assert ref.SeriesInstanceUID == meta["source_series_uid"]
    outdir = a.out / a.subj / (a.form + (f"_{crop_tag}" if crop_tag else ""))
    outdir.mkdir(parents=True, exist_ok=True)
    for f in outdir.glob("*.dcm"):
        f.unlink()
    now = datetime.datetime.now()
    write = write_sf if a.form == "sf" else write_mf
    su = write(vol, meta, sl, a.subj, ref, sop_of, outdir, crop_tag, now)
    print(f"{a.subj} {a.form}: {len(sl)} slices -> {outdir} (series {su})")


if __name__ == "__main__":
    main()
