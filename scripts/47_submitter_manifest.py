"""Write the IDC submitter instance manifest for the 22 derived series, as staged in a GCS bucket, and check
the bucket against the local files.

    47_submitter_manifest.py <ctdicom dir> <xcdicom dir> <bucket> <out csv> [--bucket-md5 <listing>]

The manifest follows ImagingDataCommons/idc-comet docs/submitter-manifest.md: one row per instance,
operation `addition`, with the analyzed collection (`nlm_visible_human_project`), the dataset's concept DOI
(the same value every instance carries in OtherClinicalTrialProtocolIDsSequence), the SOPInstanceUID, the path
relative to the manifest's folder (the bucket root), and the lowercase hex MD5 of the file.

Layout of the bucket (review/upload_import.sh): ct/<SUBJ>/<coarse|fine>/<sf|mf>/ and
xc/<SUBJ>/<sf|mf|sf_aligned|mf_aligned|sf_shifted|mf_shifted|reg>/.

--bucket-md5: a listing of `<object name> <base64 md5>` lines (gcloud storage objects list ... --format=
"value(name,md5_hash)"). Every local file must then have an object of the same name and MD5 in the bucket,
and the bucket no DICOM object beyond them.
"""
import argparse
import base64
import csv
import hashlib
from pathlib import Path

import pydicom

DOI = "10.5281/zenodo.24544425"
COLLECTION = "nlm_visible_human_project"

ap = argparse.ArgumentParser()
ap.add_argument("ctdicom", type=Path)
ap.add_argument("xcdicom", type=Path)
ap.add_argument("bucket")
ap.add_argument("out", type=Path)
ap.add_argument("--bucket-md5", type=Path)
a = ap.parse_args()

folders = []
for s in ("VHP-F", "VHP-M"):
    folders += [(a.ctdicom / s / g / f, f"ct/{s}/{g}/{f}") for g in ("coarse", "fine") for f in ("sf", "mf")]
    folders += [(a.xcdicom / s / f, f"xc/{s}/{f}")
                for f in ("sf", "mf", "sf_aligned", "mf_aligned", "sf_shifted", "mf_shifted", "reg")]
rows, series = [], {}
for local, rel in folders:
    files = sorted(local.glob("*.dcm"))
    assert files, local
    for f in files:
        ds = pydicom.dcmread(f, stop_before_pixels=True, specific_tags=[
            "SOPInstanceUID", "SeriesInstanceUID", "SeriesNumber", "OtherClinicalTrialProtocolIDsSequence"])
        assert ds.OtherClinicalTrialProtocolIDsSequence[0].ClinicalTrialProtocolID == DOI, f
        h = hashlib.md5()
        with open(f, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 24), b""):
                h.update(chunk)
        rows.append(dict(collection_id=COLLECTION, source_doi=DOI, SOPInstanceUID=ds.SOPInstanceUID,
                         relative_gcs_url=f"./{rel}/{f.name}", operation="addition", instance_hash=h.hexdigest()))
        series.setdefault(rel, (int(ds.SeriesNumber), ds.SeriesInstanceUID, 0))
        n, uid, c = series[rel]
        series[rel] = (n, uid, c + 1)
uids = [r["SOPInstanceUID"] for r in rows]
assert len(uids) == len(set(uids)), "duplicate SOPInstanceUID"
a.out.parent.mkdir(parents=True, exist_ok=True)
with open(a.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(f"{len(rows)} instances in {len(series)} series -> {a.out}")
for rel, (n, uid, c) in series.items():
    print(f"  {rel:24s} series {n}  {c:5d} instances  {uid}")

if a.bucket_md5:
    remote = {}
    for line in a.bucket_md5.read_text().splitlines():
        name, b64 = line.split()
        if name.endswith(".dcm"):
            remote[name] = base64.b64decode(b64).hex()
    local = {r["relative_gcs_url"][2:]: r["instance_hash"] for r in rows}
    missing = [k for k in local if k not in remote]
    differ = [k for k in local if k in remote and remote[k] != local[k]]
    extra = [k for k in remote if k not in local]
    print(f"bucket {a.bucket}: {len(remote)} DICOM objects; missing {len(missing)}, MD5 differs {len(differ)}, "
          f"extra {len(extra)}")
    assert not (missing or differ or extra), (missing[:5], differ[:5], extra[:5])
    print("every file is in the bucket with the same MD5, and the bucket holds nothing else")
