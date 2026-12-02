"""Write where each IDC CT series lies in the whole-body CT, the translations of the stitch (04_stitch.py,
25_ct_grid.py), which vhp.stitch_geometry recomputes from the per-series volumes each time and nothing saved,
and check them against the DICOM.

    48_ct_stitch_offsets.py <series dir> <ctdicom dir> <reports dir>

Writes <reports dir>/ct_stitch_<SUBJ>.csv, one row per IDC CT series, in stitch order (head first):
* series, SeriesInstanceUID, first_nlm, last_nlm, slices: the slices of the whole-body CT (series 1001-1004)
  that come from that IDC series. Slice k of the whole-body CT is NLM image first_nlm (of series 0) + k.
* junction_dy_px, junction_dx_px: the shift of the series relative to the one above it, in 0.9375 mm pixels
  (rows, columns), from the cross-correlation of the two slices adjacent across the junction (0 for series 0).
* offset_dy_px, offset_dx_px: the same, accumulated relative to series 0.
* tx_mm, ty_mm, tz_mm: the translation from the patient coordinates of the whole-body CT (LPS mm) to the
  patient coordinates of the IDC series, p_series = p_wholebody + t. There is no rotation and no scaling.
  Series 0 has t = 0 in x and y: the whole-body CT is in its coordinates, in a new Frame of Reference.

Check: every slice of the coarse single-frame series 1001 whose IDC source has 0.9375 mm pixels (an exact copy)
must lie where t puts its source: (IPP_source - IPP_derived - t) in x and y is the series' whole-pixel offset
in the grid, and in z it is 0. The IDC source positions are those of data/ct_headers.pkl.
"""
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pydicom

sys.path.insert(0, str(Path(__file__).parent))
from vhp import SERIES, SPACING, stitch_geometry

series_dir, ctdicom, reports = (Path(p) for p in sys.argv[1:4])
hdr = pd.read_pickle(Path(__file__).parent.parent / "data" / "ct_headers.pkl").set_index("SOPInstanceUID")

for subj in SERIES:
    g = stitch_geometry(subj, series_dir)
    metas = [np.load(series_dir / f"{u}.meta.npy", allow_pickle=True).item() for u in g["uids"]]
    xmin = min(o[1] for o in g["offs"]); ymin = min(o[0] for o in g["offs"])
    const0 = metas[0]["z"][0] + metas[0]["sl"][0]          # z = const - NLM number, in each series
    rows, prev = [], (0, 0)
    for i, (u, m, o, t) in enumerate(zip(g["uids"], metas, g["offs"], g["t"])):
        assert np.allclose(np.asarray(m["z"]) + np.asarray(m["sl"]), m["z"][0] + m["sl"][0])
        rows.append(dict(series=i, SeriesInstanceUID=u, first_nlm=int(m["sl"][0]), last_nlm=int(m["sl"][-1]),
                         slices=len(m["sl"]), junction_dy_px=o[0] - prev[0], junction_dx_px=o[1] - prev[1],
                         offset_dy_px=o[0], offset_dx_px=o[1], tx_mm=round(float(t[0]), 6),
                         ty_mm=round(float(t[1]), 6), tz_mm=round(float(m["z"][0] + m["sl"][0] - const0), 6)))
        prev = o

    # check against the DICOM of series 1001 and the IDC source positions
    by_nlm = {}
    for r in rows:
        for n in range(r["first_nlm"], r["last_nlm"] + 1):
            by_nlm[n] = r
    files = sorted((ctdicom / subj / "coarse" / "sf").glob("*.dcm"))
    assert len(files) == g["nz"], (len(files), g["nz"])
    checked = {r["series"]: 0 for r in rows}
    for f in files:
        ds = pydicom.dcmread(f, stop_before_pixels=True, specific_tags=[
            "ImagePositionPatient", "SliceLocation", "SourceImageSequence"])
        r = by_nlm[int(ds.SliceLocation)]
        p = np.array(ds.ImagePositionPatient, float)
        assert np.allclose(p[:2], [g["X0"], g["Y0"]]), (f.name, p)
        src = hdr.loc[ds.SourceImageSequence[0].ReferencedSOPInstanceUID]
        assert int(src.SliceLocation) == int(ds.SliceLocation)
        q = np.array([float(v) for v in src.ImagePositionPatient])
        d = q - p - [r["tx_mm"], r["ty_mm"], r["tz_mm"]]
        assert abs(d[2]) < 1e-3, (f.name, d)
        if abs(float(src.PixelSpacing[0]) - SPACING) < 1e-6:
            assert np.allclose(d[:2] / SPACING, [r["offset_dx_px"] - xmin, r["offset_dy_px"] - ymin], atol=1e-3), \
                (f.name, d / SPACING)
            checked[r["series"]] += 1
    assert all(checked.values()), checked

    out = reports / f"ct_stitch_{subj}.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{subj}: {out}")
    for r in rows:
        print(f"  series {r['series']} NLM {r['first_nlm']}-{r['last_nlm']}: junction "
              f"({r['junction_dy_px']}, {r['junction_dx_px']}) px, t = ({r['tx_mm']}, {r['ty_mm']}, {r['tz_mm']}) mm; "
              f"{checked[r['series']]} exact-copy slices of 1001 checked against their IDC source")
