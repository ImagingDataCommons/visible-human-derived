"""Download a sample of the IDC cryosection instances of one subject, to fit the mapping between
them and the DU cryosection stack (32_xc_match.py).

The instances are taken in SliceLocation order (rank = 0-based position in the series): every
<step>-th one plus the last (step 0: none), plus the ranks given with --ranks (start:stop:step,
Python range), plus the slice locations given with --at. Files already present are skipped.

Input:  <cryo>/xc_headers.csv (30_xc_headers.py)
Output: <cryo>/sample/<SUBJ>/<InstanceNumber>.dcm            full-colour series
        <cryo>/sample/<SUBJ>_film/<InstanceNumber>.dcm       70 mm film series (--film)

Usage: python -I scripts/31_xc_sample.py work/cryo VHP-F 100
       python -I scripts/31_xc_sample.py work/cryo VHP-F 0 --ranks 2900:3001:10
       python -I scripts/31_xc_sample.py work/cryo VHP-F 0 --film --at 2402 2502"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests

BUCKET = "https://idc-open-data.s3.amazonaws.com"
ap = argparse.ArgumentParser()
ap.add_argument("cryo", type=Path)
ap.add_argument("subject")
ap.add_argument("step", type=int)
ap.add_argument("--ranks", nargs="*", default=[])
ap.add_argument("--at", type=float, nargs="*", default=[])
ap.add_argument("--film", action="store_true")
a = ap.parse_args()

series = "70mm film - digitized" if a.film else "Fullcolor - direct digital"
h = pd.read_csv(a.cryo / "xc_headers.csv", dtype={"InstanceNumber": int, "SliceLocation": float})
h = h[(h.PatientID == a.subject) & (h.SeriesDescription == series)]
h = h.sort_values("SliceLocation").reset_index(drop=True)
pick = set(range(0, len(h), a.step)) | {len(h) - 1} if a.step else set()
for r in a.ranks:
    pick |= set(range(*map(int, r.split(":")))) & set(h.index)
for sl in a.at:
    i = int(np.argmin(np.abs(h.SliceLocation.values - sl)))
    assert abs(h.SliceLocation[i] - sl) < 0.01, (sl, h.SliceLocation[i])
    pick.add(i)
todo = h.loc[sorted(pick)]
out = a.cryo / "sample" / (a.subject + ("_film" if a.film else ""))
out.mkdir(parents=True, exist_ok=True)


def fetch(r):
    f = out / f"{r.InstanceNumber}.dcm"
    if f.exists() and f.stat().st_size == r.file_size:
        return 0
    data = requests.get(f"{BUCKET}/{r.key}", timeout=600).content
    assert len(data) == r.file_size, (r.key, len(data))
    tmp = f.with_suffix(".part")
    tmp.write_bytes(data)
    tmp.rename(f)
    return len(data)


with ThreadPoolExecutor(8) as pool:
    n = sum(pool.map(fetch, todo.itertuples()))
print(f"{a.subject} {series}: {len(todo)} instances, {n / 1e9:.2f} GB downloaded to {out}")
