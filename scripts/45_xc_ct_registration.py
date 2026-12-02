"""Write the rough CT alignment of the colour cryosections (43_xc_ct_translation.py) as a DICOM Spatial
Registration object, one per subject, and check it.

    45_xc_ct_registration.py <VHP-F|VHP-M> <fit json> <ctdicom dir> <xcdicom dir> [--validate <reports dir>]

<fit json> is reports/xc_ct_translation_<SUBJ>.json of 43. The CT series (1001, from <ctdicom dir>) and the
colour series 1103 and 1105 (from <xcdicom dir>, written by 34 --aligned and 34 --shifted) are read for
their Frames of Reference, patient and study.

Spatial Registration Storage, Modality REG, series 1107, in the cryosection study of the subject (the study
of 1101-1106). Its own Frame of Reference, the registered coordinate system, is the CT's (1001-1004). The
Registration Sequence has one item per Frame of Reference, each with a RIGID 4 x 4 matrix that maps that
Frame of Reference's patient coordinates (LPS mm) into the CT's:
1. the CT's: identity;
2. the realigned colour series' (1103, 1104): translation by -t, the fit of 43 (p_ct = p_xc - t), coded
   (125024, DCM, "Image Content-based Alignment");
3. the shifted colour series' (1105, 1106): identity, because their positions already carry -t.
The items name Frames of Reference, not images, so each applies to every series in it.

Output: <xcdicom dir>/<SUBJ>/reg/<SUBJ>_xc_to_ct_reg.dcm. Checks: the matrices map the IPP of a 1103 slice to
the IPP of the same 1105 slice; Frames of Reference as above. --validate: dciodvfy -new, and dcentvfy with
one instance each of 1001, 1103 and 1105, written to <reports dir>/xc_ct_registration_validation_<SUBJ>.csv.
"""
import argparse
import datetime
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
from pydicom.dataset import Dataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.uid import ExplicitVRLittleEndian

sys.path.insert(0, str(Path(__file__).parent))
from vhp import trial_context  # noqa: E402

spec = importlib.util.spec_from_file_location("xc2dcm", Path(__file__).parent / "34_xc_to_dicom.py")
xc2dcm = importlib.util.module_from_spec(spec); spec.loader.exec_module(xc2dcm)

SPATIAL_REGISTRATION = "1.2.840.10008.5.1.4.1.1.66.1"
SERIES_NUMBER = 1107
MODEL = "scripts/45_xc_ct_registration.py"
CONTENT_BASED = xc2dcm.code("125024", "DCM", "Image Content-based Alignment")

ap = argparse.ArgumentParser()
ap.add_argument("subj", choices=["VHP-F", "VHP-M"])
ap.add_argument("fit", type=Path)
ap.add_argument("ctdicom", type=Path)
ap.add_argument("xcdicom", type=Path)
ap.add_argument("--validate", type=Path, metavar="REPORTS_DIR")
a = ap.parse_args()
s = a.subj
fit = json.loads(a.fit.read_text())
assert fit["subject"] == s
shift = np.array(fit["ipp_shift_mm"], float)            # -t
ok_regions = [r["dxy_norm_mm"] for r in fit["regions"] if r["fit_ok"]]


def first(folder):
    f = sorted(folder.glob("*.dcm"))[0]
    return f, pydicom.dcmread(f, stop_before_pixels=True)


f_ct, ct = first(a.ctdicom / s / "coarse" / "sf")
f_al, al = first(a.xcdicom / s / "sf_aligned")
f_sh, sh = first(a.xcdicom / s / "sf_shifted")
assert int(ct.SeriesNumber) == 1001 and int(al.SeriesNumber) == 1103 and int(sh.SeriesNumber) == 1105
assert al.StudyInstanceUID == sh.StudyInstanceUID != ct.StudyInstanceUID
assert len({ct.FrameOfReferenceUID, al.FrameOfReferenceUID, sh.FrameOfReferenceUID}) == 3
assert al.FrameOfReferenceUID == xc2dcm.aligned_for_uid(s) and sh.FrameOfReferenceUID == xc2dcm.shifted_for_uid(s)
for g in ("fine",):                                       # one Frame of Reference for both CT grids
    assert first(a.ctdicom / s / g / "sf")[1].FrameOfReferenceUID == ct.FrameOfReferenceUID


def matrix(translation=(0.0, 0.0, 0.0)):
    m = np.eye(4)
    m[:3, 3] = translation
    return m


def item(for_uid, m, comment, codes):
    mi = Dataset()
    mi.FrameOfReferenceTransformationComment = comment
    mi.RegistrationTypeCodeSequence = Sequence(codes)
    mx = Dataset()
    mx.FrameOfReferenceTransformationMatrix = [xc2dcm.fmt(v) for v in m.flatten()]
    mx.FrameOfReferenceTransformationMatrixType = "RIGID"
    mi.MatrixSequence = Sequence([mx])
    it = Dataset()
    it.FrameOfReferenceUID = for_uid
    it.MatrixRegistrationSequence = Sequence([mi])
    return it


M_al = matrix(shift)
sx = ", ".join(xc2dcm.fmt(v) for v in shift)
# FrameOfReferenceTransformationComment is LO, 64 characters. The full account (method, residuals) is in
# the DerivationDescription and ImageComments of 1105/1106 and in REPORT.md.
items = [
    item(ct.FrameOfReferenceUID, matrix(), "Whole-body CT 1001-1004: the registered coordinates", []),
    item(al.FrameOfReferenceUID, M_al,
         f"1103-1104 to CT: translation only, rough (+-{max(ok_regions):.0f} mm in plane)", [CONTENT_BASED]),
    item(sh.FrameOfReferenceUID, matrix(), "1105-1106 to CT: identity, positions already shifted", [])]
for it in items:
    assert len(it.MatrixRegistrationSequence[0].FrameOfReferenceTransformationComment) <= 64

now = datetime.datetime.now()
ds = Dataset()
ds.file_meta = FileMetaDataset()
ds.file_meta.TransferSyntaxUID = ExplicitVRLittleEndian
ds.SOPClassUID = ds.file_meta.MediaStorageSOPClassUID = SPATIAL_REGISTRATION
ds.SOPInstanceUID = ds.file_meta.MediaStorageSOPInstanceUID = xc2dcm.uid(s, "registration", "instance")
ds.InstanceCreationDate, ds.InstanceCreationTime = now.strftime("%Y%m%d"), now.strftime("%H%M%S")
# Patient, General Study: as the colour series (the IDC cryosection study)
for kw in ("PatientName", "PatientID", "PatientBirthDate", "PatientSex", "StudyInstanceUID", "StudyDate",
           "StudyTime", "ReferringPhysicianName", "StudyID", "AccessionNumber", "StudyDescription"):
    setattr(ds, kw, al.get(kw, ""))
trial_context(ds, al.PatientID)
# General Series, Spatial Registration Series
ds.Modality = "REG"
ds.SeriesInstanceUID = xc2dcm.uid(s, "registration", "series")
ds.SeriesNumber = SERIES_NUMBER
ds.SeriesDate, ds.SeriesTime = ds.InstanceCreationDate, ds.InstanceCreationTime
ds.SeriesDescription = "Colour cryosections to whole-body CT, translation only (rough)"
assert len(ds.SeriesDescription) <= 64
ds.BodyPartExamined = "WHOLEBODY"        # as the colour and CT series; Laterality (Type 2C) is then not required
# Frame of Reference: the registered coordinate system is the CT's
ds.FrameOfReferenceUID = ct.FrameOfReferenceUID
ds.PositionReferenceIndicator = ct.get("PositionReferenceIndicator", "")
# General Equipment
ds.Manufacturer = xc2dcm.MANUFACTURER
ds.ManufacturerModelName = MODEL
ds.DeviceSerialNumber = xc2dcm.DEVICE_SERIAL
ds.SoftwareVersions = xc2dcm.git_version()
# Spatial Registration, with the Content Identification macro
ds.ContentDate, ds.ContentTime = ds.InstanceCreationDate, ds.InstanceCreationTime
ds.InstanceNumber = 1
ds.ContentLabel = "XC_TO_CT"
ds.ContentDescription = "Colour cryosections to whole-body CT, rough translation"
ds.ContentCreatorName = ""
ds.RegistrationSequence = Sequence(items)
out = a.xcdicom / s / "reg"
out.mkdir(parents=True, exist_ok=True)
for f in out.glob("*.dcm"):
    f.unlink()
f_reg = out / f"{s}_xc_to_ct_reg.dcm"
ds.save_as(f_reg, enforce_file_format=True)
print(f"{s}: wrote {f_reg}")

# --- checks -----------------------------------------------------------------------------------------------
ok = True


def check(name, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(f"{'PASS' if cond else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""), flush=True)


r = pydicom.dcmread(f_reg)
mats = {it.FrameOfReferenceUID: np.array([float(v) for v in it.MatrixRegistrationSequence[0].MatrixSequence[0]
                                          .FrameOfReferenceTransformationMatrix]).reshape(4, 4)
        for it in r.RegistrationSequence}
check("registered Frame of Reference is the CT's", r.FrameOfReferenceUID == ct.FrameOfReferenceUID)
check("three items: CT, 1103-1104, 1105-1106", list(mats) == [ct.FrameOfReferenceUID, al.FrameOfReferenceUID,
                                                               sh.FrameOfReferenceUID])
p_al = np.r_[[float(v) for v in al.ImagePositionPatient], 1.0]
p_sh = np.r_[[float(v) for v in sh.ImagePositionPatient], 1.0]
check("1103 slice IPP, mapped to the CT, equals the same 1105 slice's IPP mapped to the CT",
      al.InstanceNumber == sh.InstanceNumber and np.allclose(mats[al.FrameOfReferenceUID] @ p_al,
                                                             mats[sh.FrameOfReferenceUID] @ p_sh, atol=1e-3),
      f"{(mats[al.FrameOfReferenceUID] @ p_al)[:3].round(3)}")
check("translation equals -t of the fit", np.allclose(mats[al.FrameOfReferenceUID][:3, 3], -np.array(fit["t_mm"]),
                                                     atol=1e-3))

if a.validate:
    msgs = Counter()
    vfy = Path(sys.executable).parent
    for line in subprocess.run([str(vfy / "dciodvfy"), "-new", str(f_reg)], capture_output=True, text=True).stderr.splitlines():
        if line.startswith(("Error", "Warning")):
            msgs[("dciodvfy", line.strip())] += 1
    res = subprocess.run([str(vfy / "dcentvfy"), str(f_reg), str(f_al), str(f_sh), str(f_ct)],
                         capture_output=True, text=True)
    # The registration object references no instances. The CT and colour instances given for comparison
    # reference their IDC sources, which are not given; 27 and 35 check those references.
    for line in (res.stderr + res.stdout).splitlines():
        if re.search(r"Missing SOPInstanceUID that was referenced", line):
            msgs[("dcentvfy", "Info - a comparison instance references its IDC source, not given (checked by 27/35)")] += 1
        elif line.startswith(("Error", "Warning")):
            msgs[("dcentvfy", re.sub(r"<[^>]*\.dcm>", "", line.strip()))] += 1
    rows = [dict(tool=t, message=m, count=c) for (t, m), c in sorted(msgs.items())]
    pd.DataFrame(rows, columns=["tool", "message", "count"]).to_csv(
        a.validate / f"xc_ct_registration_validation_{s}.csv", index=False)
    for x in rows:
        print(f"      {x['tool']}: {x['count']} x {x['message'][:170]}")
    check("dciodvfy and dcentvfy: no errors", not [x for x in rows if x["message"].startswith("Error")])
print("ALL PASS" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
