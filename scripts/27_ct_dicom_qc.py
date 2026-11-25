"""Check a DICOM output of 26_ct_to_dicom.py against the grid volume of 25_ct_grid.py.

    27_ct_dicom_qc.py <VHP-F|VHP-M> <coarse|fine> <sf|mf> <ctdicom dir> <headers.pkl> [--crop k0:k1]

* readback: sf with SimpleITK ImageSeriesReader (GDCM), mf with highdicom get_volume() and with
  SimpleITK; HU voxels must equal the NRRD, and origin, spacing and direction must match.
* provenance: each slice/frame refers to the IDC SOPInstanceUID that the IDC header table gives
  for its NLM image number (SliceLocation), with purpose 121322.
* dataset DOI and Clinical Trial Subject module present, as specified in vhp.trial_context.
Prints one line per check and exits non-zero if any fails."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pydicom
import SimpleITK as sitk

sys.path.insert(0, str(Path(__file__).parent))
from vhp import DATASET_DOI, SERIES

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
a = ap.parse_args()

vol, sp, origin = ct2dcm.read_grid(a.ctdicom, a.subj, a.grid)
k0, k1 = (int(v) for v in a.crop.split(":")) if a.crop else (0, vol.shape[0])
tag = f"_crop{k0}-{k1}" if a.crop else ""
d = a.ctdicom / a.subj / a.grid / (a.form + tag)
files = sorted(d.glob("*.dcm"))
ok = True


def check(name, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(f"{'PASS' if cond else 'FAIL'}  {name}  {detail}", flush=True)


hdr = pd.read_pickle(a.headers)
hdr = hdr[hdr.SeriesInstanceUID.isin(SERIES[a.subj])]
sop_of_sl = dict(zip(hdr.SliceLocation.astype(float).astype(int), hdr.SOPInstanceUID))
sl0 = min(sop_of_sl)
expect = vol[k0:k1]

if a.form == "sf":
    check("instances", len(files) == k1 - k0, f"{len(files)} files")
    r = sitk.ImageSeriesReader()
    names = r.GetGDCMSeriesFileNames(str(d))
    r.SetFileNames(names)
    img = r.Execute()
    arr = sitk.GetArrayFromImage(img)           # [z, y, x], z ascending in patient z
    # slice k is at z = origin_z - k, so ascending z is descending k
    check("sitk voxels", arr.shape == expect.shape and np.array_equal(arr, expect[::-1]),
          f"shape {arr.shape}")
    check("sitk origin", np.allclose(img.GetOrigin(), [origin[0], origin[1], origin[2] - (k1 - 1)], atol=1e-4),
          f"{img.GetOrigin()}")
    check("sitk spacing", np.allclose(img.GetSpacing(), [sp, sp, 1.0], atol=1e-6), f"{img.GetSpacing()}")
    check("sitk direction", np.allclose(img.GetDirection(), np.eye(3).ravel()), f"{img.GetDirection()}")
    refs, purposes, dois, frs, series = [], [], set(), set(), set()
    for f in files:
        ds = pydicom.dcmread(f, stop_before_pixels=True)
        k = int(ds.InstanceNumber) - 1
        sl = sl0 + k
        si = ds.SourceImageSequence
        refs.append(len(si) == 1 and si[0].ReferencedSOPInstanceUID == sop_of_sl[sl])
        purposes.append(si[0].PurposeOfReferenceCodeSequence[0].CodeValue == "121322")
        o = ds.OtherClinicalTrialProtocolIDsSequence
        dois.add((len(o), o[0].ClinicalTrialProtocolID, o[0].IssuerOfClinicalTrialProtocolID,
                  ds.ClinicalTrialSponsorName, ds.ClinicalTrialProtocolID, ds.ClinicalTrialSubjectID))
        frs.add(ds.FrameOfReferenceUID); series.add(ds.SeriesInstanceUID)
    check("source references", all(refs), f"{sum(refs)}/{len(refs)} match ct_headers SliceLocation")
    check("purpose 121322", all(purposes))
    check("DOI item", dois == {(1, DATASET_DOI, "DOI", "National Library of Medicine",
                                "NLM-Visible-Human-Project", a.subj)}, f"{dois}")
    check("one series, one FoR", len(frs) == 1 and len(series) == 1,
          f"FoR {frs.pop() if len(frs) == 1 else frs}")
else:
    raise SystemExit("mf QC: not implemented yet")

sys.exit(0 if ok else 1)
