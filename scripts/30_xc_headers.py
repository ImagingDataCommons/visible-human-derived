"""Read the headers of every IDC cryosection (XC) instance of the Visible Human, without the pixels.

Each instance is fetched from the public IDC bucket with an HTTP range request for its first
16 KB; the header ends before the Pixel Data element (at about 1.5 KB). The instance list comes
from an anonymous S3 listing of the series folder named by idc-index.

Output:
  <out>/xc_headers.csv   one row per instance, all four XC series (full-colour and 70 mm film,
                         both subjects): UIDs, instance and slice numbers, geometry, pixel
                         format, file size, and the PixelMed private text (0009,1001)

Usage: python -I scripts/30_xc_headers.py work/cryo"""
import io
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import pydicom
import requests
from idc_index import IDCClient

BUCKET = "https://idc-open-data.s3.amazonaws.com"
HEAD = 16384
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
session = requests.Session()
session.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=32))


def list_keys(prefix):
    """(key, size) of every .dcm object under prefix."""
    keys, token = [], None
    while True:
        params = {"list-type": "2", "prefix": prefix}
        if token:
            params["continuation-token"] = token
        r = session.get(BUCKET, params=params, timeout=60)
        r.raise_for_status()
        for k, s in re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>", r.text):
            if k.endswith(".dcm"):
                keys.append((k, int(s)))
        m = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", r.text)
        if not m:
            return keys
        token = m.group(1).replace("&amp;", "&")


def ds_str(v):
    return "\\".join(str(x) for x in v) if isinstance(v, (list, pydicom.multival.MultiValue)) else str(v)


def header(item):
    key, size = item
    for attempt in range(5):
        try:
            r = session.get(f"{BUCKET}/{key}", headers={"Range": f"bytes=0-{HEAD - 1}"}, timeout=60)
            r.raise_for_status()
            break
        except requests.RequestException:
            if attempt == 4:
                raise
    raw = r.content
    i = raw.find(b"\xe0\x7f\x10\x00OB")  # (7FE0,0010) explicit VR
    assert i > 0, key
    ds = pydicom.dcmread(io.BytesIO(raw[:i]), stop_before_pixels=True)
    row = dict(key=key, file_size=size, transfer_syntax=str(ds.file_meta.TransferSyntaxUID))
    for kw in ["SOPClassUID", "SOPInstanceUID", "StudyInstanceUID", "SeriesInstanceUID", "FrameOfReferenceUID",
               "PatientID", "SeriesDescription", "StudyID", "StudyDate", "ContentDate", "ImageType",
               "InstanceNumber", "SliceLocation", "ImagePositionPatient", "ImageOrientationPatient",
               "PixelSpacing", "SpacingBetweenSlices", "SliceThickness", "PositionReferenceIndicator",
               "Rows", "Columns", "SamplesPerPixel", "PhotometricInterpretation", "PlanarConfiguration",
               "BitsStored", "LossyImageCompression", "Manufacturer", "ManufacturerModelName",
               "PatientOrientation"]:
        v = ds.get(kw)
        row[kw] = "" if v is None else ds_str(v)
    priv = ds.get((0x0009, 0x1001))
    row["private_0009_1001"] = "" if priv is None else ds_str(priv.value)
    row["pixel_data_offset"] = i
    return row


idc = IDCClient()
series = idc.sql_query("""select PatientID, SeriesInstanceUID, SeriesDescription, instanceCount, series_aws_url
    from index where collection_id = 'nlm_visible_human_project' and Modality = 'XC'
    order by PatientID, SeriesDescription""")
rows = []
with ThreadPoolExecutor(32) as pool:
    for s in series.itertuples():
        prefix = re.match(r"s3://idc-open-data/([^/]+)/", s.series_aws_url).group(1) + "/"
        keys = list_keys(prefix)
        print(f"{s.PatientID} {s.SeriesDescription}: {len(keys)} objects (index: {s.instanceCount})", flush=True)
        assert len(keys) == s.instanceCount
        rows += list(pool.map(header, keys))

df = pd.DataFrame(rows)
df["InstanceNumber"] = df["InstanceNumber"].astype(int)
df = df.sort_values(["PatientID", "SeriesDescription", "InstanceNumber"])
df.to_csv(out / "xc_headers.csv", index=False)
print(f"wrote {out / 'xc_headers.csv'}: {len(df)} rows")
