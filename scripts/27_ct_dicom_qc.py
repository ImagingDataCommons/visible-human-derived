"""Check a DICOM output of 26_ct_to_dicom.py against the grid volume of 25_ct_grid.py.

    27_ct_dicom_qc.py <VHP-F|VHP-M> <coarse|fine> <sf|mf> <ctdicom dir> <headers.pkl>
                      [--crop k0:k1] [--validate <dicom dir> <reports dir>]

* frame size: Rows and Columns equal the grid, and Rows x Columns is a multiple of 8, so that
  the frames of a BINARY SEG on this grid start on byte boundaries (25_ct_grid.py).
* readback: sf with SimpleITK ImageSeriesReader (GDCM), mf with highdicom get_volume() and with
  SimpleITK; HU voxels must equal the NRRD, and origin, spacing and direction must match.
  Volumes are compared in chunks, so a fine-grid volume (3.4 GB) fits in memory.
* provenance: sf: each slice refers to the IDC SOPInstanceUID that the IDC header table gives for its
  NLM image number, with purpose 121322, and SliceLocation is that NLM image number. mf: each frame's
  Frame Label is "NLM image <n>"; Derivation Image is only in the shared group, with an empty Source
  Image Sequence and the stitching (and, if any frame is RESAMPLED, resampling) code; Source Image
  Evidence Sequence lists exactly the IDC instances of the frames' NLM images. The slices made from a
  duplicated source image (vhp.DUPLICATE_CT_SLICES) say so in ImageComments (sf) or FrameComments (mf),
  and no other slice does.
* DICOMweb metadata: every top-level sequence is under 26_ct_to_dicom.METADATA_SEQUENCE_LIMIT (0.9 MiB),
  since Google Cloud Healthcare leaves sequences over about 1 MiB out of metadata responses.
* dataset DOI and Clinical Trial Subject module present, as specified in vhp.trial_context.
* --validate: dciodvfy -new on every file; dcentvfy on the output together with its IDC source
  files (so that references resolve and Patient/Study attributes are compared with the
  originals). Messages, with file names and item indices removed, are counted and written to
  <reports dir>/ct_dicom_validation.csv. Errors fail the check; warnings are listed.
Prints one line per check and exits non-zero if any fails."""
import argparse
import io
import re
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pydicom
import SimpleITK as sitk
from pydicom.dataset import Dataset
from pydicom.filebase import DicomFileLike
from pydicom.filewriter import write_dataset

sys.path.insert(0, str(Path(__file__).parent))
from vhp import DATASET_DOI, SERIES, duplicate_note

import importlib.util
spec = importlib.util.spec_from_file_location("ct2dcm", Path(__file__).parent / "26_ct_to_dicom.py")
ct2dcm = importlib.util.module_from_spec(spec); spec.loader.exec_module(ct2dcm)

ap = argparse.ArgumentParser()
ap.add_argument("subj", choices=list(SERIES))
ap.add_argument("grid", choices=["coarse", "fine"])
ap.add_argument("form", choices=["sf", "mf"])
ap.add_argument("ctdicom", type=Path)
ap.add_argument("headers", type=Path)
ap.add_argument("--crop")
ap.add_argument("--validate", nargs=2, type=Path, metavar=("DICOM_DIR", "REPORTS_DIR"))
a = ap.parse_args()

vol, sp, origin = ct2dcm.read_grid(a.ctdicom, a.subj, a.grid)
k0, k1 = (int(v) for v in a.crop.split(":")) if a.crop else (0, vol.shape[0])
tag = f"_crop{k0}-{k1}" if a.crop else ""
d = a.ctdicom / a.subj / a.grid / (a.form + tag)
files = sorted(d.glob("*.dcm"))
ok = True
CHUNK = 128


def check(name, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {detail}", flush=True)


def equal_chunked(arr, ref):
    """arr, ref: [n, y, x] arrays (ref may be a memmap view); compared CHUNK slices at a time."""
    if arr.shape != ref.shape:
        return False
    return all(np.array_equal(arr[i:i + CHUNK], ref[i:i + CHUNK]) for i in range(0, arr.shape[0], CHUNK))


hdr = pd.read_pickle(a.headers)
hdr = hdr[hdr.SeriesInstanceUID.isin(SERIES[a.subj])]
sop_of_sl = dict(zip(hdr.SliceLocation.astype(float).astype(int), hdr.SOPInstanceUID))
sl0 = min(sop_of_sl)
expect = vol[k0:k1]

h0 = pydicom.dcmread(files[0], stop_before_pixels=True)
check("frame size", (h0.Rows, h0.Columns) == vol.shape[1:] and h0.Rows * h0.Columns % 8 == 0,
      f"{h0.Columns} x {h0.Rows} = {h0.Rows * h0.Columns} pixels, mod 8 = {h0.Rows * h0.Columns % 8}")


def encoded_size(elem):
    """Bytes of one data element in Explicit VR Little Endian."""
    d = Dataset()
    d.add(elem)
    b = io.BytesIO()
    fp = DicomFileLike(b)
    fp.is_little_endian, fp.is_implicit_VR = True, False
    write_dataset(fp, d)
    return len(b.getvalue())


seq_size = {e.keyword: encoded_size(e) for e in h0 if e.VR == "SQ"}
largest = max(seq_size, key=seq_size.get)
check("every sequence under the DICOMweb metadata limit", seq_size[largest] < ct2dcm.METADATA_SEQUENCE_LIMIT,
      f"largest {largest} {seq_size[largest] / 2**20:.2f} MiB, limit {ct2dcm.METADATA_SEQUENCE_LIMIT / 2**20:.2f} MiB")

if a.form == "sf":
    check("instances", len(files) == k1 - k0, f"{len(files)} files")
    r = sitk.ImageSeriesReader()
    r.SetFileNames(r.GetGDCMSeriesFileNames(str(d)))
    img = r.Execute()
    arr = sitk.GetArrayViewFromImage(img)       # [z, y, x], z ascending in patient z
    # slice k is at z = origin_z - k, so ascending z is descending k
    check("sitk voxels", equal_chunked(arr, expect[::-1]), f"shape {arr.shape}")
    check("sitk origin", np.allclose(img.GetOrigin(), [origin[0], origin[1], origin[2] - (k1 - 1)], atol=1e-4),
          f"{img.GetOrigin()}")
    check("sitk spacing", np.allclose(img.GetSpacing(), [sp, sp, 1.0], atol=1e-6), f"{img.GetSpacing()}")
    check("sitk direction", np.allclose(img.GetDirection(), np.eye(3).ravel()), f"{img.GetDirection()}")
    del arr, img
    refs, purposes, dois, frs, series, sources = [], [], set(), set(), set(), set()
    bad_sl, bad_dup = [], []
    for f in files:
        ds = pydicom.dcmread(f, stop_before_pixels=True)
        k = int(ds.InstanceNumber) - 1
        if ds.SliceLocation != sl0 + k:                      # the NLM image number (26, decision B)
            bad_sl.append(k)
        note = duplicate_note(a.subj, sl0 + k)              # on exactly the duplicated slices (decision D)
        if (note in ds.ImageComments) if note else ("copy of NLM image" in ds.ImageComments):
            bad_dup += [] if note else [k]
        elif note:
            bad_dup.append(k)
        si = ds.SourceImageSequence
        refs.append(len(si) == 1 and si[0].ReferencedSOPInstanceUID == sop_of_sl[sl0 + k])
        purposes.append(si[0].PurposeOfReferenceCodeSequence[0].CodeValue == "121322")
        sources.add(si[0].ReferencedSOPInstanceUID)
        o = ds.OtherClinicalTrialProtocolIDsSequence
        dois.add((len(o), o[0].ClinicalTrialProtocolID, o[0].IssuerOfClinicalTrialProtocolID,
                  ds.ClinicalTrialSponsorName, ds.ClinicalTrialProtocolID, ds.ClinicalTrialSubjectID))
        frs.add(ds.FrameOfReferenceUID); series.add(ds.SeriesInstanceUID)
    check("source references", all(refs), f"{sum(refs)}/{len(refs)} match ct_headers SliceLocation")
    check("SliceLocation is the NLM image number", not bad_sl, f"bad {bad_sl[:10]}")
    dups = [n for n in range(sl0 + k0, sl0 + k1) if duplicate_note(a.subj, n)]
    check("duplicated source slices noted in ImageComments, and only those", not bad_dup,
          f"NLM {dups} in range; bad {bad_dup[:10]}")
    check("purpose 121322", all(purposes))
    check("DOI item", dois == {(1, DATASET_DOI, "DOI", "National Library of Medicine",
                                "NLM-Visible-Human-Project", a.subj)}, f"{dois}")
    check("one series, one FoR", len(frs) == 1 and len(series) == 1,
          f"series {next(iter(series))}  FoR {next(iter(frs))}")
else:
    import highdicom as hd
    check("one instance", len(files) == 1, f"{len(files)} files")
    f = files[0]
    # frames are in ascending z: frame i is grid slice k1 - 1 - i (26_ct_to_dicom.write_mf)
    expect_f = expect[::-1]
    im = hd.imread(f, lazy_frame_retrieval=True)
    n = int(im.NumberOfFrames)
    vox_ok = n == k1 - k0
    aff_ok = True
    for s in range(0, n, CHUNK):
        v = im.get_volume(slice_start=s, slice_end=min(s + CHUNK, n), as_indices=True, dtype=np.int32)
        # highdicom returns the volume sorted by position (head first here), whatever the frame order
        vox_ok &= np.array_equal(v.array, expect[s:s + CHUNK])
        affine = np.array([[0, 0, sp, origin[0]], [0, sp, 0, origin[1]],
                           [-1, 0, 0, origin[2] - (k0 + s)], [0, 0, 0, 1]])
        aff_ok &= np.allclose(v.affine, affine, atol=1e-4)
    del im, v
    check("highdicom voxels", vox_ok, f"{n} frames")
    check("highdicom affine", aff_ok)
    img = sitk.ReadImage(str(f))
    arr = sitk.GetArrayViewFromImage(img)
    check("sitk voxels (stored frame order)", equal_chunked(arr, expect_f), f"shape {arr.shape}")
    check("sitk geometry", np.allclose(img.GetOrigin(), [origin[0], origin[1], origin[2] - (k1 - 1)], atol=1e-4)
          and np.allclose(img.GetSpacing(), [sp, sp, 1.0], atol=1e-6)
          and np.allclose(img.GetDirection(), np.eye(3).ravel()),
          f"origin {img.GetOrigin()} spacing {img.GetSpacing()} direction {img.GetDirection()}")
    del arr, img
    ds = pydicom.dcmread(f, stop_before_pixels=True)
    pf = ds.PerFrameFunctionalGroupsSequence
    ipp = np.array([[float(x) for x in g.PlanePositionSequence[0].ImagePositionPatient] for g in pf])
    iop = np.array([float(x) for x in ds.SharedFunctionalGroupsSequence[0]
                    .PlaneOrientationSequence[0].ImageOrientationPatient])
    normal = np.cross(iop[:3], iop[3:])
    steps = np.diff(ipp @ normal)
    check("frames ascend along the normal", len(steps) == 0 or np.allclose(steps, 1.0),
          f"step along normal {np.unique(np.round(steps, 6))}")
    check("per-frame IPP", len(pf) == k1 - k0 and np.allclose(
        ipp, [[origin[0], origin[1], origin[2] - (k1 - 1 - i)] for i in range(len(pf))], atol=1e-4))
    # frame i is grid slice k1 - 1 - i, NLM image sl0 + k1 - 1 - i
    nlm = [sl0 + k1 - 1 - i for i in range(len(pf))]
    labels = [g.FrameContentSequence[0].get("FrameLabel") for g in pf]
    check("Frame Label is the NLM image number", labels == [f"NLM image {m}" for m in nlm],
          f"{labels[0]} ... {labels[-1]}")
    # Derivation Image only in the shared group (26_ct_to_dicom.write_mf), with an empty Source Image Sequence
    sh = ds.SharedFunctionalGroupsSequence[0]
    di = sh.DerivationImageSequence[0] if len(sh.get("DerivationImageSequence", [])) == 1 else None

    def frame_type4(g):
        return (g if "CTImageFrameTypeSequence" in g else sh).CTImageFrameTypeSequence[0].FrameType[3]

    resampled = any(frame_type4(g) == "RESAMPLED" for g in pf)
    codes = [c.CodeValue for c in di.DerivationCodeSequence] if di else None
    check("shared Derivation Image", di is not None and len(di.SourceImageSequence) == 0
          and not any("DerivationImageSequence" in g for g in pf)
          and codes == ["113090"] + (["113085"] if resampled else []), f"codes {codes}")
    # FrameComments on exactly the duplicates
    fcs = [g.FrameContentSequence[0].get("FrameComments") for g in pf]
    want = [duplicate_note(a.subj, m) for m in nlm]
    check("duplicated source slices noted in FrameComments, and only those", fcs == want,
          f"{sum(w is not None for w in want)} in range")
    sources = {sop_of_sl[m] for m in nlm}
    ev = {r.ReferencedSOPInstanceUID for st in ds.SourceImageEvidenceSequence
          for se in st.ReferencedSeriesSequence for r in se.ReferencedSOPSequence}
    check("source evidence: the IDC instance of each frame's NLM image", ev == sources, f"{len(ev)} instances")
    o = ds.OtherClinicalTrialProtocolIDsSequence
    check("DOI item", (len(o), o[0].ClinicalTrialProtocolID, o[0].IssuerOfClinicalTrialProtocolID,
                       ds.ClinicalTrialSponsorName, ds.ClinicalTrialProtocolID, ds.ClinicalTrialSubjectID)
          == (1, DATASET_DOI, "DOI", "National Library of Medicine", "NLM-Visible-Human-Project", a.subj))
    print(f"      series {ds.SeriesInstanceUID}  FoR {ds.FrameOfReferenceUID}  ImageType {list(ds.ImageType)}")

if a.validate:
    dicom_dir, reports = a.validate
    bindir = Path(sys.executable).parent

    def norm(line):
        line = re.sub(r" for file <[^>]*>( versus <[^>]*>)?", "", line)
        return re.sub(r"\[\d+\]", "[n]", line).strip()

    def dciodvfy(f):
        p = subprocess.run([bindir / "dciodvfy", "-new", str(f)], capture_output=True, text=True)
        return [norm(x) for x in (p.stdout + p.stderr).splitlines()
                if x.startswith(("Error", "Warning"))]

    with ThreadPoolExecutor(8) as ex:
        iod = Counter(m for ms in ex.map(dciodvfy, files) for m in ms)
    src_files = []
    for u in SERIES[a.subj]:
        for f in (dicom_dir / a.subj / u).glob("*.dcm"):
            if pydicom.dcmread(f, stop_before_pixels=True,
                               specific_tags=["SOPInstanceUID"]).SOPInstanceUID in sources:
                src_files.append(str(f))
    check("source files found", len(src_files) == len(sources), f"{len(src_files)} of {len(sources)}")
    p = subprocess.run([bindir / "dcentvfy"] + [str(f) for f in files] + src_files, capture_output=True, text=True)
    ent = Counter(norm(x) for x in (p.stdout + p.stderr).splitlines() if x.startswith(("Error", "Warning")))
    rows = [dict(subject=a.subj, grid=a.grid, form=a.form + tag, tool=t, message=m, count=c)
            for t, cnt in (("dciodvfy", iod), ("dcentvfy+sources", ent))
            for m, c in (sorted(cnt.items()) or [("(no messages)", 0)])]
    for t, cnt in (("dciodvfy", iod), ("dcentvfy+sources", ent)):
        errs = sum(c for m, c in cnt.items() if m.startswith("Error"))
        warns = sum(c for m, c in cnt.items() if m.startswith("Warning"))
        check(f"{t} errors", errs == 0, f"{errs} errors, {warns} warnings in {len(files)} file(s)")
        for m, c in sorted(cnt.items()):
            print(f"      {c:6d}  {m[:200]}")
    rep = reports / "ct_dicom_validation.csv"
    new = pd.DataFrame(rows, columns=["subject", "grid", "form", "tool", "message", "count"])
    if rep.exists():
        old = pd.read_csv(rep)
        new = pd.concat([old[~((old.subject == a.subj) & (old.grid == a.grid) & (old.form == a.form + tag))], new],
                        ignore_index=True)
    new.to_csv(rep, index=False)

sys.exit(0 if ok else 1)
