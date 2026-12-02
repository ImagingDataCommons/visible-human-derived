"""Check a DICOM output of 34_xc_to_dicom.py against the colour volume of 33_xc_downsample.py.

    35_xc_dicom_qc.py <VHP-F|VHP-M> <sf|mf> <cryo dir> <out dir> [--aligned | --shifted <fit json>]
                      [--crop k0:k1] [--validate <reports dir>]

With --aligned the output of 34 --aligned is checked against the realigned volume of 41_xc_realign.py.
With --shifted the output of 34 --shifted is checked against the same volume, with every expected position
moved by the shift of 43_xc_ct_translation.py, its own Frame of Reference, and C192383 on every slice.

* frame size: 405 x 680, and Rows x Columns a multiple of 8 (BINARY SEG frames on byte boundaries).
* pixels: every slice (sf) or frame (mf), read with pydicom, equals the volume; mf frames run along
  the normal (0,0,-1), i.e. frame i = slice k0 + i.
* geometry: IOP, pixel spacing, IPP per slice/frame, PatientOrientation L\\A, Frame of Reference and
  study of the IDC full-colour series (--aligned: the new Frame of Reference of 34, not the source's).
* --aligned: NCIt C192383 (Rigid Image Registration) in the derivation and Spatial Locations Preserved NO in the source items exactly
  on the slices (frames) that were moved; the series number.
* SimpleITK (GDCM) readback: voxels equal the volume, and each voxel's physical point equals the IPP of
  its slice plus its row and column offsets.
* provenance: the Source Image Sequence holds the IDC photos 34 says it should (the non-black photos
  of each position, or all if all are black), in order; dataset DOI present.
* --validate: dciodvfy -new on every file, and dcentvfy on the output together with the local IDC
  sample instances of the same series (Patient/Study attributes compared with the originals).
  Messages are counted and written to <reports dir>/xc_dicom_validation_<SUBJ>_<form>.csv.
Prints one line per check and exits non-zero if any fails."""
import argparse
import importlib.util
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pydicom
import SimpleITK as sitk

sys.path.insert(0, str(Path(__file__).parent))
from vhp import DATASET_DOI

spec = importlib.util.spec_from_file_location("xc2dcm", Path(__file__).parent / "34_xc_to_dicom.py")
xc2dcm = importlib.util.module_from_spec(spec); spec.loader.exec_module(xc2dcm)

ap = argparse.ArgumentParser()
ap.add_argument("subj", choices=["VHP-F", "VHP-M"])
ap.add_argument("form", choices=["sf", "mf"])
ap.add_argument("cryo", type=Path)
ap.add_argument("out", type=Path)
ap.add_argument("--aligned", action="store_true")
ap.add_argument("--shifted", type=Path, metavar="FIT_JSON")
ap.add_argument("--crop")
ap.add_argument("--validate", type=Path, metavar="REPORTS_DIR")
a = ap.parse_args()

crop = tuple(int(v) for v in a.crop.split(":")) if a.crop else None
vol, meta, sl, al = xc2dcm.read_volume(a.cryo, a.subj, a.aligned, crop, a.shifted)
var = xc2dcm.variant(al)
shifted = var == "-shifted"
shift = al["shift"] if shifted else np.zeros(3)
k0, k1 = crop or (0, meta["shape"][0])
tag = xc2dcm.FOLDER[var] + (f"_crop{k0}-{k1}" if a.crop else "")
for_uid = {"": meta["frame_of_reference_uid"], "-aligned": xc2dcm.aligned_for_uid(a.subj),
           "-shifted": xc2dcm.shifted_for_uid(a.subj)}[var]
series_number = xc2dcm.SERIES_NUMBER[a.form + var] + (8000 if a.crop else 0)
d = a.out / a.subj / (a.form + tag)
files = sorted(d.glob("*.dcm"))
h = pd.read_csv(a.cryo / "xc_headers.csv", usecols=["SeriesInstanceUID", "InstanceNumber", "SOPInstanceUID"])
h = h[h.SeriesInstanceUID == meta["source_series_uid"]]
sop_of = dict(zip(h.InstanceNumber.astype(int), h.SOPInstanceUID))
IOP = [1, 0, 0, 0, -1, 0]
sp = meta["pixel_spacing"]
ok = True


def check(name, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(f"{'PASS' if cond else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""), flush=True)


def ipp(r):
    return np.array([*meta["ipp_xy"], r.ipp_z]) + shift


def codes(ds):
    return [c.CodeValue for c in ds.DerivationCodeSequence]


def common(ds):
    return (ds.Rows == 405 and ds.Columns == 680 and ds.SamplesPerPixel == 3 and ds.PhotometricInterpretation == "RGB"
            and ds.Modality == "XC" and ds.FrameOfReferenceUID == for_uid and ds.SeriesNumber == series_number
            and ds.StudyInstanceUID == meta["study_uid"] and list(ds.PatientOrientation) == ["L", "A"]
            and ds.OtherClinicalTrialProtocolIDsSequence[0].ClinicalTrialProtocolID == DATASET_DOI)


check("frame size 405 x 680, multiple of 8", 405 * 680 % 8 == 0)
if a.form == "sf":
    check("one file per slice", len(files) == len(sl), f"{len(files)} files, {len(sl)} slices")
    bad_px, bad_geo, bad_src, bad_common, bad_al = [], [], [], [], []
    for f, r in zip(files, sl.itertuples()):
        ds = pydicom.dcmread(f)
        k = int(r.slice)
        if not np.array_equal(ds.pixel_array, vol[k]):
            bad_px.append(k)
        if not (np.allclose([float(v) for v in ds.ImagePositionPatient], ipp(r), atol=1e-4)
                and [float(v) for v in ds.ImageOrientationPatient] == IOP
                and np.allclose([float(v) for v in ds.PixelSpacing], [sp, sp]) and ds.InstanceNumber == k + 1):
            bad_geo.append(k)
        want = [s for _, s in xc2dcm.sources(r, sop_of)]
        if [it.ReferencedSOPInstanceUID for it in ds.SourceImageSequence] != want:
            bad_src.append(k)
        if not common(ds):
            bad_common.append(k)
        mv = xc2dcm.moved(al, k)
        if (("C192383" in codes(ds)) != (mv or shifted) or any((it.get("SpatialLocationsPreserved") == "NO") != mv
                                                               for it in ds.SourceImageSequence)):
            bad_al.append(k)
    check("pixels equal the volume (pydicom)", not bad_px, f"bad slices {bad_px[:10]}")
    check("IPP, IOP, spacing, InstanceNumber", not bad_geo, f"bad slices {bad_geo[:10]}")
    check("Source Image Sequence = source photos", not bad_src, f"bad slices {bad_src[:10]}")
    check("size, RGB, XC, FoR, series number, study, PatientOrientation, DOI", not bad_common,
          f"bad {bad_common[:10]}")
    if al is not None:
        check("C192383 " + ("on every slice" if shifted else "exactly on the moved slices")
              + ", Spatial Locations Preserved NO exactly on the slices moved in plane", not bad_al,
              f"bad {bad_al[:10]}; {sum(xc2dcm.moved(al, int(r.slice)) for r in sl.itertuples())} moved")
    reader = sitk.ImageSeriesReader()
    reader.SetFileNames([str(f) for f in files])
    img = reader.Execute()
else:
    check("one multi-frame file", len(files) == 1)
    ds = pydicom.dcmread(files[0])
    n = int(ds.NumberOfFrames)
    check("NumberOfFrames", n == len(sl), f"{n}")
    px = ds.pixel_array
    check("pixels equal the volume, frame i = slice k0 + i (pydicom)", np.array_equal(px, vol[k0:k1]))
    del px
    pos = np.array([[float(v) for v in it.PlanePositionSequence[0].ImagePositionPatient]
                    for it in ds.PerFrameFunctionalGroupsSequence])
    want = np.array([ipp(r) for r in sl.itertuples()])
    check("per-frame IPP", np.allclose(pos, want, atol=1e-4))
    normal = np.cross(IOP[:3], IOP[3:])
    check("frames step +1 mm along the normal", np.allclose(np.diff(pos @ normal), 1, atol=1e-4))
    shg = ds.SharedFunctionalGroupsSequence[0]
    check("shared IOP and spacing", [float(v) for v in shg.PlaneOrientationSequence[0].ImageOrientationPatient] == IOP
          and np.allclose([float(v) for v in shg.PixelMeasuresSequence[0].PixelSpacing], [sp, sp]))
    want_src = [s for r in sl.itertuples() for _, s in xc2dcm.sources(r, sop_of)]
    check("Source Image Sequence = source photos in frame order",
          [it.ReferencedSOPInstanceUID for it in ds.SourceImageSequence] == want_src, f"{len(want_src)} items")
    check("size, RGB, XC, FoR, series number, study, PatientOrientation, DOI", common(ds))
    if al is not None:
        mv = [xc2dcm.moved(al, int(r.slice)) for r in sl.itertuples() for _ in xc2dcm.sources(r, sop_of)]
        check("C192383, ImageComments, and Spatial Locations Preserved NO on the sources of moved frames",
              ("C192383" in codes(ds)) == (any(mv) or shifted) and "Segments" in ds.get("ImageComments", "")
              and (not shifted or "shifted as a whole" in ds.ImageComments)
              and [it.get("SpatialLocationsPreserved") == "NO" for it in ds.SourceImageSequence] == mv)
    img = sitk.ReadImage(str(files[0]))

# SimpleITK: voxels and physical points
arr = sitk.GetArrayViewFromImage(img)     # (z, y, x, 3)
check("SimpleITK size and components", arr.shape == (len(sl), 405, 680, 3), f"{arr.shape}")
# SimpleITK may order slices either way along its third axis; find each of its slices' volume index
first = np.array(img.TransformIndexToPhysicalPoint((0, 0, 0)))
last = np.array(img.TransformIndexToPhysicalPoint((0, 0, len(sl) - 1)))
z_of_k = {round(r.ipp_z + shift[2], 3): int(r.slice) for r in sl.itertuples()}
order = [z_of_k.get(round(img.TransformIndexToPhysicalPoint((0, 0, i))[2], 3)) for i in range(len(sl))]
check("SimpleITK slice positions are the slice IPPs", None not in order,
      f"first {first.round(3)}, last {last.round(3)}")
if None not in order:
    same = all(np.array_equal(arr[i], vol[k]) for i, k in enumerate(order))
    check("SimpleITK voxels equal the volume", same)
    p = np.array(img.TransformIndexToPhysicalPoint((5, 7, 0)))
    r0 = sl[sl.slice == order[0]].iloc[0]
    want_p = ipp(r0) + 5 * sp * np.array(IOP[:3]) + 7 * sp * np.array(IOP[3:])
    check("SimpleITK in-plane axes (voxel (5, 7))", np.allclose(p, want_p, atol=1e-3), f"{p.round(3)} vs {want_p.round(3)}")
del arr, img

if a.validate:
    msgs = Counter()
    for f in files:
        out = subprocess.run([str(Path(sys.executable).parent / "dciodvfy"), "-new", str(f)],
                             capture_output=True, text=True).stderr
        for line in out.splitlines():
            if line.startswith(("Error", "Warning")):
                msgs[("dciodvfy", re.sub(r"\[\d+\]", "[n]", line.strip()))] += 1
    srcs = sorted((a.cryo / "sample" / a.subj).glob("*.dcm"))[:5]
    sample_out = files if len(files) <= 50 else files[::len(files) // 50]
    out = subprocess.run([str(Path(sys.executable).parent / "dcentvfy"), *map(str, sample_out), *map(str, srcs)],
                         capture_output=True, text=True)
    # the source photos are streamed, not kept, so dcentvfy cannot resolve the references; a reference
    # counts as resolved if its UID is an instance of the IDC full-colour series (xc_headers.csv)
    idc_uids = set(sop_of.values())
    for line in (out.stderr + out.stdout).splitlines():
        m = re.search(r"Missing SOPInstanceUID that was referenced - ([0-9.]+)", line)
        if m and m.group(1) in idc_uids:
            msgs[("dcentvfy", "Info - referenced source not given to dcentvfy, but present in IDC")] += 1
        elif line.startswith(("Error", "Warning")):
            msgs[("dcentvfy", re.sub(r"\"[^\"]*\"|<[^>]*\.dcm>", "", line.strip()))] += 1
    rows = [dict(tool=t, message=m, count=c) for (t, m), c in sorted(msgs.items())]
    a.validate.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=["tool", "message", "count"]).to_csv(
        a.validate / f"xc_dicom_validation_{a.subj}_{a.form}{tag}.csv", index=False)
    errors = [r for r in rows if r["message"].startswith("Error")]
    for r in rows:
        print(f"      {r['tool']}: {r['count']} x {r['message'][:160]}")
    check("dciodvfy and dcentvfy: no errors", not errors, f"{len(errors)} error kinds")

print("ALL PASS" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
