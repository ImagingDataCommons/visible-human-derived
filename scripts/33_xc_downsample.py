"""Downsample the IDC full-colour cryosection series of one subject to a 1 mm RGB volume.

Each source instance (2048 x 1216 RGB, 0.33 mm VHP-M, 0.3333 mm VHP-F) is streamed from the public IDC
bucket, block-averaged 3 x 3 in-plane, and dropped. The output grid is 680 x 405 pixels: source columns
0-2039 and rows 0-1214 (the last 8 columns and 1 row, camera frame, are dropped), so that Columns x Rows is
a multiple of 8. Output pixel (r, c) is the mean of source rows 3r..3r+2 and columns 3c..3c+2, centred on
source pixel (3r+1, 3c+1).

Slices:
  VHP-M  one per source photo (1 mm apart), at the photo's position.
  VHP-F  one per NLM mm: the mean of that mm's photos (a, b, c at SL = mm, mm + 1/3, mm + 2/3), at the
         middle photo's position, SL = mm + 1/3. Photos that are black (all channels max < 8) are left out;
         if all photos of a mm are black (mm 2329), the slice is their (black) mean.
Values are rounded to the nearest integer (uint8). Slice 0 is the most superior (smallest SliceLocation).

The volume is written to a raw memmap as it fills, and every finished slice is appended to the provenance
CSV, so an interrupted run resumes where it stopped. Instances already in <cryo>/sample/<SUBJ>/ are read
from there instead of being downloaded.

Input:  <cryo>/xc_headers.csv (30_xc_headers.py)
Output: <cryo>/<SUBJ>_xc_rgb_1mm.u8           raw uint8 (slices, 405, 680, 3), C order
        <cryo>/<SUBJ>_xc_rgb_1mm.json         geometry and source UIDs
        <cryo>/<SUBJ>_xc_rgb_1mm_slices.csv   per output slice: position, source instances, black photos

Usage: python -I scripts/33_xc_downsample.py work/cryo VHP-M [--mm FIRST LAST]
  --mm limits the run to output slices whose NLM mm (VHP-M: SliceLocation) is in FIRST..LAST."""
import argparse
import csv
import io
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pydicom
import requests

BUCKET = "https://idc-open-data.s3.amazonaws.com"
F = 3                      # block factor
NC, NR = 680, 405          # output columns, rows
BLACK = 8                  # a photo whose every channel is below this is black

ap = argparse.ArgumentParser()
ap.add_argument("cryo", type=Path)
ap.add_argument("subject")
ap.add_argument("--mm", type=int, nargs=2)
ap.add_argument("--workers", type=int, default=8)
a = ap.parse_args()

h = pd.read_csv(a.cryo / "xc_headers.csv", dtype={"InstanceNumber": int, "SliceLocation": float})
h = h[(h.PatientID == a.subject) & (h.SeriesDescription == "Fullcolor - direct digital")]
h = h.sort_values("SliceLocation").reset_index(drop=True)
for col in ["ImageOrientationPatient", "PixelSpacing", "Rows", "Columns", "FrameOfReferenceUID",
            "SeriesInstanceUID", "StudyInstanceUID", "PlanarConfiguration", "SamplesPerPixel"]:
    assert h[col].nunique() == 1, col
assert (h.Rows == 1216).all() and (h.Columns == 2048).all()
ps = float(str(h.PixelSpacing[0]).split("\\")[0])

# output slices: groups of source photos
h["mm"] = np.floor(h.SliceLocation + 1e-6).astype(int)
if a.subject == "VHP-F":
    groups = [(mm, g) for mm, g in h.groupby("mm")]
    centre = {mm: mm + 1 / 3 for mm, _ in groups}
else:
    assert (np.abs(h.SliceLocation - h.mm) < 1e-6).all() and h.mm.is_unique
    groups = [(mm, h[h.mm == mm]) for mm in h.mm]
    centre = {mm: float(mm) for mm, _ in groups}
NS = len(groups)

stem = a.cryo / f"{a.subject}_xc_rgb_1mm"
raw, meta_f, prov_f = stem.with_suffix(".u8"), stem.with_suffix(".json"), Path(f"{stem}_slices.csv")
meta = dict(subject=a.subject, shape=[NS, NR, NC, 3], dtype="uint8", order="C (slice, row, column, RGB)",
            block=F, source_pixel_spacing=ps, pixel_spacing=F * ps,
            slice_spacing=1.0,
            image_orientation_patient=[1, 0, 0, 0, -1, 0],
            # IPP of output pixel (0, 0) of slice k: source IPP (0, 0, -SL) moved to source pixel (1, 1)
            ipp_xy=[ps * 1, -ps * 1],
            slice_location=[centre[mm] for mm, _ in groups],
            source_series_uid=h.SeriesInstanceUID[0], study_uid=h.StudyInstanceUID[0],
            frame_of_reference_uid=h.FrameOfReferenceUID[0],
            source_rows_used=[0, F * NR - 1], source_columns_used=[0, F * NC - 1])
meta_f.write_text(json.dumps(meta, indent=1))

mode = "r+" if raw.exists() else "w+"
vol = np.memmap(raw, dtype=np.uint8, mode=mode, shape=(NS, NR, NC, 3))
done = set()
if prov_f.exists():
    done = set(pd.read_csv(prov_f).slice.tolist())
FIELDS = ["slice", "mm", "slice_location", "ipp_z", "n_photos", "n_black", "instance_numbers",
          "black_instance_numbers", "sop_instance_uids"]
new_file = not prov_f.exists()
prov = open(prov_f, "a", newline="")
writer = csv.DictWriter(prov, FIELDS)
if new_file:
    writer.writeheader()
lock = threading.Lock()
session = requests.Session()
session.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=a.workers))
local = a.cryo / "sample" / a.subject
stats = dict(bytes=0, photos=0, t0=time.time())


def photo(r):
    """RGB pixels (1216, 2048, 3) of one source instance."""
    f = local / f"{r.InstanceNumber}.dcm"
    if f.exists() and f.stat().st_size == r.file_size:
        ds = pydicom.dcmread(f)
    else:
        for attempt in range(6):
            try:
                resp = session.get(f"{BUCKET}/{r.key}", timeout=300)
                resp.raise_for_status()
                if len(resp.content) == r.file_size:
                    break
            except requests.RequestException:
                pass
            time.sleep(5 * (attempt + 1))
        else:
            raise RuntimeError(f"failed to fetch {r.key}")
        with lock:
            stats["bytes"] += len(resp.content)
        ds = pydicom.dcmread(io.BytesIO(resp.content))
    assert ds.SOPInstanceUID == r.SOPInstanceUID
    px = ds.pixel_array
    assert px.shape == (1216, 2048, 3) and px.dtype == np.uint8
    return px


def block(px):
    return px[:F * NR, :F * NC].reshape(NR, F, NC, F, 3).astype(np.float32).sum(axis=(1, 3))


def run(item):
    k, (mm, g) = item
    acc, acc_black = np.zeros((NR, NC, 3), np.float32), np.zeros((NR, NC, 3), np.float32)
    n, black = 0, []
    for r in g.itertuples():
        px = photo(r)
        if px.max() < BLACK:
            black.append(r.InstanceNumber)
            acc_black += block(px)
            continue
        acc += block(px)
        n += 1
    if not n:              # every photo of this position is black: the slice is their (black) mean
        acc = acc_black
    out = np.rint(acc / (F * F * (n or len(black)))).astype(np.uint8)
    vol[k] = out
    with lock:
        vol.flush()
        writer.writerow(dict(slice=k, mm=mm, slice_location=round(centre[mm], 4), ipp_z=round(-centre[mm], 4),
                             n_photos=n, n_black=len(black),
                             instance_numbers=";".join(str(i) for i in g.InstanceNumber),
                             black_instance_numbers=";".join(str(i) for i in black),
                             sop_instance_uids=";".join(g.SOPInstanceUID)))
        prov.flush()
        stats["photos"] += len(g)
        if stats["photos"] % 100 < len(g):
            dt = time.time() - stats["t0"]
            print(f"  {stats['photos']} photos, {stats['bytes'] / 1e9:.2f} GB downloaded, "
                  f"{stats['bytes'] / 1e6 / max(dt, 1):.1f} MB/s, {dt / 60:.1f} min", flush=True)


todo = [(k, (mm, g)) for k, (mm, g) in enumerate(groups)
        if k not in done and (a.mm is None or a.mm[0] <= mm <= a.mm[1])]
print(f"{a.subject}: {NS} output slices, {len(done)} done before, {len(todo)} to do "
      f"({sum(len(g) for _, (_, g) in todo)} photos)", flush=True)
with ThreadPoolExecutor(a.workers) as pool:
    list(pool.map(run, todo))
prov.close()
n_done = len(pd.read_csv(prov_f))
print(f"{a.subject}: {n_done} of {NS} slices done; {stats['bytes'] / 1e9:.2f} GB downloaded in "
      f"{(time.time() - stats['t0']) / 60:.1f} min -> {raw}", flush=True)
