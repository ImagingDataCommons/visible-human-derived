"""Fetch the DICOM header of every CT instance in nlm_visible_human_project
with HTTP range requests (no pixel data) and write one row per instance."""
import io
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import pydicom
import requests
from idc_index import IDCClient

OUT = sys.argv[1]
c = IDCClient()
series = c.sql_query("""
    SELECT PatientID, StudyInstanceUID, StudyDescription, StudyDate,
           SeriesInstanceUID, SeriesNumber, SeriesDescription, instanceCount
    FROM index
    WHERE collection_id = 'nlm_visible_human_project' AND Modality = 'CT'
""")

def to_https(url):
    # s3://bucket/key -> https://bucket.s3.amazonaws.com/key
    b, k = url[5:].split("/", 1)
    return f"https://{b}.s3.amazonaws.com/{k}"

TAGS = ["SOPInstanceUID", "InstanceNumber", "ImagePositionPatient",
        "ImageOrientationPatient", "PixelSpacing", "SliceThickness",
        "SliceLocation", "Rows", "Columns", "AcquisitionNumber",
        "AcquisitionTime", "ContentTime", "FrameOfReferenceUID",
        "ImageComments", "ReconstructionDiameter", "TableHeight",
        "GantryDetectorTilt", "PatientPosition", "ImageType",
        "RescaleIntercept", "RescaleSlope", "BitsStored"]

sess = requests.Session()

def fetch(args):
    series_uid, url = args
    for nbytes in (16384, 65536, None):
        h = {"Range": f"bytes=0-{nbytes - 1}"} if nbytes else {}
        r = sess.get(to_https(url), headers=h, timeout=60)
        r.raise_for_status()
        try:
            ds = pydicom.dcmread(io.BytesIO(r.content), stop_before_pixels=True)
            row = {"SeriesInstanceUID": series_uid}
            for t in TAGS:
                v = ds.get(t)
                row[t] = (list(v) if isinstance(v, pydicom.multival.MultiValue)
                          else (None if v is None else v))
            return row
        except Exception:
            continue
    raise RuntimeError(url)

jobs = []
for s in series.itertuples():
    for u in c.get_series_file_URLs(s.SeriesInstanceUID):
        jobs.append((s.SeriesInstanceUID, u))
print(len(jobs), "instances", file=sys.stderr)
with ThreadPoolExecutor(32) as ex:
    rows = list(ex.map(fetch, jobs))
df = pd.DataFrame(rows).merge(series, on="SeriesInstanceUID")
df.to_pickle(OUT)
print(df.groupby("SeriesInstanceUID").size(), file=sys.stderr)
