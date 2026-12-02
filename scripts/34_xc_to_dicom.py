"""Write the 1 mm colour cryosection volume of 33_xc_downsample.py as DICOM, as acquired or realigned
(41_xc_realign.py).

    34_xc_to_dicom.py <VHP-F|VHP-M> <sf|mf> <cryo dir> <out dir> [--aligned] [--crop k0:k1]

sf: Secondary Capture Image Storage, one instance per slice, with the Image Plane module and the
    Frame of Reference module; each slice lists the IDC photos it was averaged from (Source Image Sequence).
mf: Multi-frame True Color Secondary Capture Image Storage, one instance with all slices as frames, with
    the Pixel Measures, Plane Position (Patient) and Plane Orientation (Patient) functional groups (the
    only ones PS3.3 A.8.5.4 allows) and the Frame of Reference module. Frames are stored along the normal
    of the image plane, because 3D Slicer stacks the frames of a single multi-frame file along +normal
    (see 26_ct_to_dicom.py). With IOP (1,0,0, 0,-1,0) the normal is (0,0,-1), toward the feet, so
    frame 1 is the most superior slice and frame n the most inferior (unlike the CT). The functional groups
    cannot carry per-frame source references, so all source photos are listed once, in frame order,
    in the image-level Source Image Sequence.

Both forms go into the IDC cryosection (XC) study of the subject, as new series. Modality XC. RGB, 8 bit,
pixel-interleaved, uncompressed. Every instance carries the dataset DOI (vhp.trial_context). UIDs are
deterministic (see 26_ct_to_dicom.py); a --crop test output gets its own UIDs, a "TEST" SeriesDescription
and SeriesNumber + 8000.

As acquired (series 1101 sf, 1102 mf): the Frame of Reference of the IDC full-colour series, because the
slices are the source photos block-averaged in place, not registered or moved.

--aligned (series 1103 sf, 1104 mf): the realigned volume of 41. Its slices were moved in plane, segment
by segment, by 2D rigid transforms (no scaling), so the series gets a new Frame of Reference (one for both
forms). The grid (IOP, IPP, spacing) is that of the as-acquired series. The derivation adds NCIt C192383
"Rigid Image Registration" to the slices that were moved (CID 7203 is extensible and has no rigid-registration
code; DICOM's 125027 "Deformed for Registration" would say the image was deformed), and their
Source Image Sequence items say Spatial Locations Preserved NO. The transform of each slice is written out
(DerivationDescription and ImageComments for sf; ImageComments, segment by segment, for mf).

--shifted <fit json> (series 1105 sf, 1106 mf; implies --aligned): the realigned series moved as a whole by
one 3D translation, so that it lies near the whole-body CT of the subject for overlay and side-by-side
viewing. The translation is the ipp_shift_mm (= -t) of 43_xc_ct_translation.py (reports/xc_ct_translation_
<SUBJ>.json): z from the NLM numbering (CT image n and cryosection mm n are one level), x and y fitted by mutual
information over the whole body; no rotation, so slices stay parallel to the CT slices. It is rough: residuals
vary along the body. Pixels are those of 1103/1104; only the positions change.
The series gets its own Frame of Reference (not the CT's, user decision 2026-12-01); the Spatial Registration
object of 45_xc_ct_registration.py records how it, and 1103/1104, relate to the CT's. Every slice carries
C192383; Spatial Locations Preserved NO stays on the slices moved in plane, as in 1103/1104.

Output: <out dir>/<SUBJ>/<form>[_aligned|_shifted][_crop<k0>-<k1>]/"""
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
SERIES_NUMBER = {"sf": 1101, "mf": 1102, "sf-aligned": 1103, "mf-aligned": 1104, "sf-shifted": 1105,
                 "mf-shifted": 1106}
FOLDER = {"": "", "-aligned": "_aligned", "-shifted": "_shifted"}
MANUFACTURER = "Imaging Data Commons"           # user decision, 2026-12-01; the software is ManufacturerModelName and SoftwareVersions
MODEL = "scripts/34_xc_to_dicom.py"
DEVICE_SERIAL = "0"
EVENT_SOURCE = {"DU": "from the aligned stack of the University of Denver, Andreassen et al. 2023",
                "slices": "estimated from clean slices"}


def code(value, scheme, meaning):
    c = Dataset()
    c.CodeValue, c.CodingSchemeDesignator, c.CodeMeaning = value, scheme, meaning
    return c


RESAMPLING = code("113085", "DCM", "Spatial resampling")
MEAN = code("113049", "DCM", "Pixel by pixel mean")
RIGID_REG = code("C192383", "NCIt", "Rigid Image Registration")
SOURCE_PURPOSE = code("121322", "DCM", "Source image for image processing operation")
ACQ_EQUIPMENT = code("109101", "DCM", "Acquisition Equipment")


def uid(*parts):
    return generate_uid(entropy_srcs=UID_TAG + [str(p) for p in parts])


def aligned_for_uid(subj):
    """The Frame of Reference of the realigned series (both forms)."""
    return uid(subj, "aligned", "frame-of-reference")


def shifted_for_uid(subj):
    """The Frame of Reference of the realigned series shifted to the CT (both forms)."""
    return uid(subj, "shifted", "frame-of-reference")


def variant(al):
    """'' as acquired, '-aligned' realigned, '-shifted' realigned and shifted to the CT."""
    return "" if al is None else ("-shifted" if "shift" in al else "-aligned")


def shift_text(al, short=False):
    s, f = al["shift"], al["fit"]
    head = (f"shifted as a whole by ({fmt(s[0])}, {fmt(s[1])}, {fmt(s[2])}) mm (LPS) to lie near the whole-body CT "
            "of this patient (series 1001-1004): one translation, no rotation")
    if short:
        return head + "; rough (see Image Comments)"
    ok = [r["dxy_norm_mm"] for r in f["regions"] if r["fit_ok"]]
    return (head + "; z from the NLM numbering (CT image n = cryosection mm n), x and y fitted by mutual "
            "information over the whole body (43_xc_ct_translation.py); rough: "
            f"refitted per body region, the in-plane offset differs by up to {max(ok):.0f} mm; own Frame of "
            "Reference; Spatial Registration series 1107 relates it to the CT")


@functools.lru_cache(maxsize=None)
def git_version():
    try:
        return subprocess.run(["git", "describe", "--always", "--dirty"], capture_output=True, text=True,
                              cwd=Path(__file__).parent, check=True).stdout.strip()
    except Exception:
        return "unknown"


def fmt(v):
    return f"{v:.6f}".rstrip("0").rstrip(".")


def read_volume(cryo, subj, aligned=False, crop=None, shift_json=None):
    """(volume, metadata of 33, slice table, alignment or None). Without crop the volume must be complete;
    with crop (k0, k1) only those slices. shift_json (the report of 43) implies aligned and adds the shift."""
    aligned = aligned or shift_json is not None
    stem = cryo / f"{subj}_xc_rgb_1mm"
    meta = json.loads(stem.with_suffix(".json").read_text())
    sl = pd.read_csv(f"{stem}_slices.csv", dtype={"black_instance_numbers": str, "instance_numbers": str})
    sl = sl.sort_values("slice").reset_index(drop=True)
    k0, k1 = crop or (0, meta["shape"][0])
    sl = sl[(sl.slice >= k0) & (sl.slice < k1)].reset_index(drop=True)
    assert (sl.slice.values == np.arange(k0, k1)).all(), "volume slices missing"
    al = None
    if aligned:
        astem = cryo / f"{subj}_xc_rgb_1mm_aligned"
        ameta = json.loads(astem.with_suffix(".json").read_text())
        assert ameta["shape"] == meta["shape"] and ameta["frame_of_reference_uid"] == meta["frame_of_reference_uid"]
        per = pd.read_csv(f"{astem}_slices.csv").set_index("slice")
        assert len(per) == meta["shape"][0], "realigned volume not complete"
        al = dict(ameta["alignment"], per=per, for_uid=aligned_for_uid(subj))
        stem = astem
        if shift_json is not None:
            fit = json.loads(Path(shift_json).read_text())
            assert fit["subject"] == subj
            al.update(shift=np.array(fit["ipp_shift_mm"], float), fit=fit, for_uid=shifted_for_uid(subj))
    vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
    return vol, meta, sl, al


def sources(r, sop_of):
    """(InstanceNumber, SOPInstanceUID) of the photos slice r was made from: the non-black ones, or all
    of them if every photo at that position is black."""
    inst = [int(i) for i in str(r.instance_numbers).split(";")]
    black = {int(i) for i in str(r.black_instance_numbers).split(";")} if isinstance(r.black_instance_numbers, str) else set()
    used = [i for i in inst if i not in black] or inst
    return [(i, sop_of[i]) for i in used]


def moved(al, k):
    return al is not None and int(al["per"].loc[k, "segment"]) != al["reference_segment"]


def source_item(sop, spatial_moved=False):
    s = Dataset()
    s.ReferencedSOPClassUID = SC
    s.ReferencedSOPInstanceUID = sop
    s.PurposeOfReferenceCodeSequence = Sequence([SOURCE_PURPOSE])
    if spatial_moved:
        s.SpatialLocationsPreserved = "NO"
    return s


def rule(al):
    c = al["centre_row_col"]
    return ("pixel p = (row, column) shows the block-mean image at R(theta) (p - C) + C + (dy, dx), "
            f"R(theta) = [cos -sin; sin cos] on (row, column), C = ({fmt(c[0])}, {fmt(c[1])}) px")


def segment_text(al, k):
    p = al["per"].loc[k]
    i = int(p.segment)
    s = al["segments"][i]
    head = f"segment {i + 1} of {len(al['segments'])} (NLM mm {s['first_mm']}-{s['last_mm']})"
    if i == al["reference_segment"]:
        return head + ", the reference segment: not moved"
    return head + f", moved by theta {p.theta:+.3f} deg, (dy, dx) ({p.dy:+.3f}, {p.dx:+.3f}) px"


def derivation(r, meta, subj, srcs, al=None):
    sp = meta["pixel_spacing"]
    photos = ", ".join(f"NLM image {i // 10}{'abc'[i % 10]}" if subj == "VHP-F" else f"NLM image {i}"
                       for i, _ in srcs)
    text = (f"Mean of each 3x3 block of source pixels ({meta['source_pixel_spacing']:g} mm to {sp:g} mm) of "
            + (f"the mean of {len(srcs)} photos" if len(srcs) > 1 else "one photo") + f" ({photos}); ")
    codes = [RESAMPLING, MEAN] if len(srcs) > 1 else [RESAMPLING]
    if al is None:
        text += "positions as in the source (same Frame of Reference)"
        if r.n_photos == 0:
            text += "; every source photo at this position is black"
        return text[:1024], codes
    k = int(r.slice)
    text += ("then realigned piecewise rigidly (new Frame of Reference; 2D rigid transforms, no scaling, "
             "bilinear): " + segment_text(al, k))
    if moved(al, k):
        text += "; " + rule(al)
    if moved(al, k) or "shift" in al:
        codes = codes + [RIGID_REG]
    if "shift" in al:
        text += "; then " + shift_text(al)
    if r.n_photos == 0:
        text += "; every source photo at this position is black"
    assert len(text) <= 1024, len(text)
    return text, codes


def events_text(al):
    return "; ".join(f"NLM mm {e['event']} ({'jump of the picture' if e['kind'] == 'jump' else 'block boundary'}, "
                     f"{EVENT_SOURCE[e['source']]})" for e in al["events"])


def base_dataset(ref, subj, form, sop_class, series_uid, meta, now, crop_tag, al=None):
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
    ds.SeriesNumber = SERIES_NUMBER[form + variant(al)] + (8000 if crop_tag else 0)
    ds.SeriesDate, ds.SeriesTime = ds.InstanceCreationDate, ds.InstanceCreationTime
    # "realigned to CT": "realigned, shifted to CT" does not fit SeriesDescription's 64 characters
    what = f"Full colour cryosections, {meta['pixel_spacing']:g} mm" + {
        "": "", "-aligned": ", realigned", "-shifted": ", realigned to CT"}[variant(al)]
    ds.SeriesDescription = (f"TEST {crop_tag} {form}: {what.replace('Full colour cryosections', 'colour')}" if crop_tag else
                            f"{what}, " + ("single-frame" if form == "sf" else "multi-frame"))
    assert len(ds.SeriesDescription) <= 64
    ds.BodyPartExamined = "WHOLEBODY"
    # Frame of Reference: that of the IDC full-colour series, or a new one for the realigned series
    if al is None:
        ds.FrameOfReferenceUID = meta["frame_of_reference_uid"]
        assert ds.FrameOfReferenceUID == ref.FrameOfReferenceUID
    else:
        ds.FrameOfReferenceUID = al["for_uid"]
        assert ds.FrameOfReferenceUID != ref.FrameOfReferenceUID
    # z is not changed by the realignment, so the source's VERTEX_IS_1001 holds; after the shift it does not
    ds.PositionReferenceIndicator = "" if variant(al) == "-shifted" else ref.get("PositionReferenceIndicator", "")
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


def ipp(meta, r, al=None):
    p = np.array([meta["ipp_xy"][0], meta["ipp_xy"][1], r.ipp_z], float)
    if al is not None and "shift" in al:
        p = p + al["shift"]
    return [fmt(v) for v in p]


def write_sf(vol, meta, sl, subj, ref, sop_of, outdir, crop_tag, now, al=None):
    key = "sf" + variant(al)
    series_uid = uid(subj, key, crop_tag, "series")
    for r in sl.itertuples():
        k = int(r.slice)
        ds = base_dataset(ref, subj, "sf", SC, series_uid, meta, now, crop_tag, al)
        ds.SOPInstanceUID = uid(subj, key, crop_tag, "instance", k)
        ds.file_meta.MediaStorageSOPClassUID = SC
        ds.file_meta.MediaStorageSOPInstanceUID = ds.SOPInstanceUID
        ds.InstanceNumber = k + 1
        ds.ContentDate, ds.ContentTime = ds.InstanceCreationDate, ds.InstanceCreationTime
        srcs = sources(r, sop_of)
        ds.DerivationDescription, codes = derivation(r, meta, subj, srcs, al)
        ds.DerivationCodeSequence = Sequence(codes)
        ds.SourceImageSequence = Sequence([source_item(s, moved(al, k)) for _, s in srcs])
        ds.ImageComments = f"NLM slice location {r.slice_location:g}; {r.n_photos} photos averaged" + (
            f", {r.n_black} black photos left out" if r.n_black and r.n_photos else "")
        if al:
            ds.ImageComments += "; realigned: " + segment_text(al, k)
        if variant(al) == "-shifted":
            s = al["shift"]
            ds.ImageComments += f"; shifted to the CT by ({fmt(s[0])}, {fmt(s[1])}, {fmt(s[2])}) mm, roughly"
        # Image Plane
        ds.PixelSpacing = [fmt(meta["pixel_spacing"])] * 2
        ds.ImageOrientationPatient = meta["image_orientation_patient"]
        ds.ImagePositionPatient = ipp(meta, r, al)
        # Type 2, left empty as in the IDC source: a photograph of the cut surface has no thickness
        # (IDC conversion notes, user decision C 2026-12-01). The slices are 1 mm apart.
        ds.SliceThickness = ""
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


def write_mf(vol, meta, sl, subj, ref, sop_of, outdir, crop_tag, now, al=None):
    key = "mf" + variant(al)
    series_uid = uid(subj, key, crop_tag, "series")
    ds = base_dataset(ref, subj, "mf", TRUE_COLOR_MF_SC, series_uid, meta, now, crop_tag, al)
    ds.SOPInstanceUID = uid(subj, key, crop_tag, "instance")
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
    k0 = int(rows[0].slice)
    # General Image: derivation and all sources, in frame order
    all_src, multi = [], False
    for r in rows:
        s = sources(r, sop_of)
        multi |= len(s) > 1
        all_src += [(x, moved(al, int(r.slice))) for _, x in s]
    sp = meta["pixel_spacing"]
    text = (f"Each frame is the mean of each 3x3 block of source pixels ({meta['source_pixel_spacing']:g} mm to "
            f"{sp:g} mm) of " + ("the mean of the photos of one NLM mm (black photos left out)" if multi else
                                 "one photo"))
    codes = [RESAMPLING, MEAN] if multi else [RESAMPLING]
    if al is None:
        text += "; positions as in the source (same Frame of Reference)."
    else:
        text += (f"; then realigned piecewise rigidly (new Frame of Reference): the stack is split at "
                 f"{len(al['events'])} events (jumps of the picture and block boundaries) into segments, and each "
                 "segment is moved in plane by one 2D rigid transform (no scaling; bilinear interpolation); "
                 "Image Comments lists the segments and their transforms.")
        if any(m for _, m in all_src) or "shift" in al:
            codes = codes + [RIGID_REG]
        if "shift" in al:
            text += " Then " + shift_text(al, short=True) + "."
        lines = [f"Realigned piecewise rigidly; {rule(al)}. Segments (frames; NLM mm; transform):"]
        for s in al["segments"]:
            ks = [int(r.slice) for r in rows if int(al["per"].loc[int(r.slice), "segment"]) == s["segment"]]
            if not ks:
                continue
            p = al["per"].loc[ks[0]]
            lines.append(f"frames {ks[0] - k0 + 1}-{ks[-1] - k0 + 1}; mm {s['first_mm']}-{s['last_mm']}; "
                         + ("reference, not moved" if s["segment"] == al["reference_segment"] else
                            f"theta {p.theta:+.3f} deg, (dy, dx) ({p.dy:+.3f}, {p.dx:+.3f}) px"))
        lines.append("Events: " + events_text(al) + ".")
        if "shift" in al:
            lines.append("Then " + shift_text(al) + ".")
        ds.ImageComments = "\n".join(lines)
        assert len(ds.ImageComments) <= 10240
    ds.DerivationDescription = text + (" Frame 1 is the most superior slice; the Source Image Sequence lists the "
                                       "source photos in frame order")
    assert len(ds.DerivationDescription) <= 1024, len(ds.DerivationDescription)
    ds.DerivationCodeSequence = Sequence(codes)
    ds.SourceImageSequence = Sequence([source_item(s, m) for s, m in all_src])
    # Multi-frame, SC Multi-frame Image (Frame Increment Pointer -> Slice Location Vector)
    ds.NumberOfFrames = n
    ds.FrameIncrementPointer = 0x00182005
    ds.SliceLocationVector = [fmt(r.slice_location) for r in rows]
    # Multi-frame Functional Groups
    sh = Dataset()
    # No SliceThickness (see write_sf); the 1 mm interval is SpacingBetweenSlices, as in the IDC source
    sh.PixelMeasuresSequence = Sequence([ds_item(PixelSpacing=[fmt(sp)] * 2, SpacingBetweenSlices="1")])
    sh.PlaneOrientationSequence = Sequence([ds_item(ImageOrientationPatient=meta["image_orientation_patient"])])
    ds.SharedFunctionalGroupsSequence = Sequence([sh])
    ds.PerFrameFunctionalGroupsSequence = Sequence([
        ds_item(PlanePositionSequence=Sequence([ds_item(ImagePositionPatient=ipp(meta, r, al))])) for r in rows])
    # Pixel Data: frame i (0-based) = slice k0 + i
    assert [int(r.slice) for r in rows] == list(range(k0, k0 + n))
    px = np.ascontiguousarray(vol[k0:k0 + n])
    assert px.nbytes < 2**32 - 2, "uncompressed Pixel Data over the 32-bit length limit"
    ds.PixelData = px.tobytes()
    ds["PixelData"].VR = "OB"
    del px
    suffix = {"": "", "-aligned": "_aligned", "-shifted": "_aligned_shifted"}[variant(al)]
    ds.save_as(outdir / f"{subj}_xc_rgb_1mm{suffix}_mf.dcm", enforce_file_format=True)
    return series_uid


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("subj", choices=["VHP-F", "VHP-M"])
    ap.add_argument("form", choices=["sf", "mf"])
    ap.add_argument("cryo", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--aligned", action="store_true")
    ap.add_argument("--shifted", type=Path, metavar="FIT_JSON", help="reports/xc_ct_translation_<SUBJ>.json of 43")
    ap.add_argument("--crop")
    a = ap.parse_args()
    crop = tuple(int(v) for v in a.crop.split(":")) if a.crop else None
    vol, meta, sl, al = read_volume(a.cryo, a.subj, a.aligned, crop, a.shifted)
    crop_tag = f"crop{crop[0]}-{crop[1]}" if crop else ""
    h = pd.read_csv(a.cryo / "xc_headers.csv", usecols=["PatientID", "SeriesInstanceUID", "InstanceNumber",
                                                         "SOPInstanceUID"])
    h = h[h.SeriesInstanceUID == meta["source_series_uid"]]
    sop_of = dict(zip(h.InstanceNumber.astype(int), h.SOPInstanceUID))
    ref = pydicom.dcmread(next((a.cryo / "sample" / a.subj).glob("*.dcm")), stop_before_pixels=True)
    assert ref.SeriesInstanceUID == meta["source_series_uid"]
    outdir = a.out / a.subj / (a.form + FOLDER[variant(al)] + (f"_{crop_tag}" if crop_tag else ""))
    outdir.mkdir(parents=True, exist_ok=True)
    for f in outdir.glob("*.dcm"):
        f.unlink()
    now = datetime.datetime.now()
    write = write_sf if a.form == "sf" else write_mf
    su = write(vol, meta, sl, a.subj, ref, sop_of, outdir, crop_tag, now, al)
    print(f"{a.subj} {a.form}{variant(al)}: {len(sl)} slices -> {outdir} (series {su})")


if __name__ == "__main__":
    main()
