"""Export the realignment of the colour cryosections (41_xc_realign.py) as a per-segment table, show how to
apply it, and check that applying it to the as-acquired DICOM reproduces the realigned DICOM.

    46_xc_realign_apply.py <VHP-F|VHP-M> <cryo dir> <xcdicom dir> <reports dir> [--n 12]

Writes <reports dir>/xc_realign_segments_<SUBJ>.csv, one row per segment:
* segment, first_mm, last_mm, first_slice, last_slice, slices, reference: which slices the row applies to.
  Slice k is NLM mm k + 1001, InstanceNumber k + 1 in the single-frame series and frame k + 1 in the
  multi-frame ones.
* theta_deg, dy_px, dx_px, c_row, c_col: the transform G as 41 defines it, a rotation by theta about C followed
  by a shift, on (row, column) pixel coordinates of the 1 mm grid (405 x 680):
      G p = R(theta) (p - C) + C + (dy, dx),   R(theta) = [cos -sin; sin cos].
* g00 ... g12: the same G as a 2 x 3 matrix, [g00 g01 g02; g10 g11 g12] applied to (row, column, 1).
* l00 ... l12: the same transform in patient coordinates (LPS mm, x and y; z is unchanged), applied to
  (x, y, 1).
Values are given at full precision.

What G means: the realigned slice at pixel p shows the as-acquired slice at pixel G p (bilinear, per RGB
channel, 0 outside the image, rounded to uint8). Hence:
* to realign an as-acquired slice (series 1101/1102) into a realigned one (1103/1104): realign_slice() below,
  which is scipy.ndimage.affine_transform(slice[..., c], G[:2, :2], offset=G[:2, 2], order=1, cval=0);
* to map a point between the series' Frames of Reference: an anatomical point at P_1103 (LPS mm in the
  realigned series) lies at P_1101 = L P_1103 in the as-acquired one, with L the l-matrix of the point's
  slice. The inverse goes the other way. aligned_to_raw() and raw_to_aligned() below do this.
* to go on to the series shifted to the CT (1105/1106): P_1105 = P_1103 + ipp_shift_mm, from
  reports/xc_ct_translation_<SUBJ>.json (43). The Spatial Registration object (series 1107) holds the same
  transform. P_1105 is roughly P_CT (REPORT.md, "Colour cryosections shifted to the CT").

Checks:
* G rebuilt from the table equals the matrix 41 recorded for every slice (to the 6 decimals of that file);
* the l-matrix agrees with G and the slice geometry;
* --n moved slices: the pixels of a 1101 DICOM slice, realigned with the table, equal the 1103 DICOM slice.

Using the functions from other code:
    import importlib.util
    spec = importlib.util.spec_from_file_location("xcra", "scripts/46_xc_realign_apply.py")
    xcra = importlib.util.module_from_spec(spec); spec.loader.exec_module(xcra)
    tab = xcra.load_table("reports/xc_realign_segments_VHP-M.csv")
    aligned = xcra.realign_slice(raw_rgb, tab, k)             # raw_rgb: 1101 slice k, (405, 680, 3) uint8
    p_1101 = xcra.aligned_to_raw(tab, k, [x, y, z])         # a point of the realigned slice k, in 1101's mm
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage


def g_matrix(theta_deg, dy, dx, c_row, c_col):
    """G as a 3 x 3 homogeneous matrix on (row, column, 1)."""
    t = np.deg2rad(theta_deg)
    R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    C = np.array([c_row, c_col])
    G = np.eye(3)
    G[:2, :2] = R
    G[:2, 2] = C - R @ C + [dy, dx]
    return G


def pixel_to_lps(ipp_x, ipp_y, ps):
    """(row, column, 1) -> (x, y, 1) for IOP (1,0,0, 0,-1,0): columns run along +x, rows along -y."""
    return np.array([[0.0, ps, ipp_x], [-ps, 0.0, ipp_y], [0.0, 0.0, 1.0]])


def load_table(path):
    return pd.read_csv(path).set_index("segment")


def row_of(tab, k):
    r = tab[(tab.first_slice <= k) & (tab.last_slice >= k)]
    assert len(r) == 1, f"slice {k} not in exactly one segment"
    return r.iloc[0]


def G_of(tab, k):
    r = row_of(tab, k)
    return np.array([[r.g00, r.g01, r.g02], [r.g10, r.g11, r.g12], [0.0, 0.0, 1.0]])


def L_of(tab, k):
    r = row_of(tab, k)
    return np.array([[r.l00, r.l01, r.l02], [r.l10, r.l11, r.l12], [0.0, 0.0, 1.0]])


def realign_slice(raw_rgb, tab, k):
    """An as-acquired slice k (1101), (rows, columns, 3) uint8, as the realigned slice k (1103)."""
    if row_of(tab, k).reference:
        return np.array(raw_rgb, copy=True)
    G = G_of(tab, k)
    src = np.asarray(raw_rgb, dtype=np.float32)
    out = np.empty(raw_rgb.shape, np.uint8)
    for ch in range(3):
        o = ndimage.affine_transform(src[..., ch], G[:2, :2], offset=G[:2, 2], order=1, mode="constant", cval=0.0)
        out[..., ch] = np.clip(np.rint(o), 0, 255).astype(np.uint8)
    return out


def aligned_to_raw(tab, k, p):
    """A point (x, y, z) in LPS mm of realigned slice k (1103) -> the same anatomy in the as-acquired series (1101)."""
    q = L_of(tab, k) @ [p[0], p[1], 1.0]
    return np.array([q[0], q[1], p[2]])


def raw_to_aligned(tab, k, p):
    q = np.linalg.solve(L_of(tab, k), [p[0], p[1], 1.0])
    return np.array([q[0], q[1], p[2]])


def main():
    import pydicom

    ap = argparse.ArgumentParser()
    ap.add_argument("subj", choices=["VHP-F", "VHP-M"])
    ap.add_argument("cryo", type=Path)
    ap.add_argument("xcdicom", type=Path)
    ap.add_argument("reports", type=Path)
    ap.add_argument("--n", type=int, default=12)
    a = ap.parse_args()
    s = a.subj
    meta = json.loads((a.cryo / f"{s}_xc_rgb_1mm_aligned.json").read_text())
    al = meta["alignment"]
    c_row, c_col = al["centre_row_col"]
    ps = meta["pixel_spacing"]
    P2L = pixel_to_lps(meta["ipp_xy"][0], meta["ipp_xy"][1], ps)
    per = pd.read_csv(a.cryo / f"{s}_xc_rgb_1mm_aligned_slices.csv")

    rows = []
    for g in al["segments"]:
        ks = per.slice[per.segment == g["segment"]]
        G = g_matrix(g["theta"], g["dy"], g["dx"], c_row, c_col)
        L = P2L @ G @ np.linalg.inv(P2L)
        rows.append(dict(segment=g["segment"], first_mm=g["first_mm"], last_mm=g["last_mm"], first_slice=int(ks.min()),
                         last_slice=int(ks.max()), slices=len(ks), reference=g["reference"], theta_deg=g["theta"],
                         dy_px=g["dy"], dx_px=g["dx"], c_row=c_row, c_col=c_col,
                         g00=G[0, 0], g01=G[0, 1], g02=G[0, 2], g10=G[1, 0], g11=G[1, 1], g12=G[1, 2],
                         l00=L[0, 0], l01=L[0, 1], l02=L[0, 2], l10=L[1, 0], l11=L[1, 1], l12=L[1, 2]))
        assert len(ks) == g["slices"] and (np.diff(ks) == 1).all()
    out = a.reports / f"xc_realign_segments_{s}.csv"
    pd.DataFrame(rows).to_csv(out, index=False, float_format="%.17g")
    tab = load_table(out)
    print(f"{s}: wrote {out} ({len(rows)} segments)")

    ok = True

    def check(name, cond, detail=""):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'PASS' if cond else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))

    rec = per[["m00", "m01", "m02", "m10", "m11", "m12"]].to_numpy()
    reb = np.array([G_of(tab, k)[:2].ravel() for k in per.slice])
    check("G from the table equals 41's matrix on every slice", np.abs(rec - reb).max() < 2e-6,
          f"max difference {np.abs(rec - reb).max():.1e}")
    rng = np.random.default_rng(0)
    pts = np.c_[rng.uniform(0, 404, 50), rng.uniform(0, 679, 50), np.ones(50)]
    worst = 0.0
    for k in (int(r.first_slice) for r in tab.itertuples()):
        lps_al = (P2L @ pts.T).T
        via_l = np.array([aligned_to_raw(tab, k, [x, y, 0.0])[:2] for x, y, _ in lps_al])
        via_g = (P2L @ G_of(tab, k) @ pts.T).T[:, :2]
        back = np.array([raw_to_aligned(tab, k, [x, y, 0.0])[:2] for x, y in via_l])
        worst = max(worst, np.abs(via_l - via_g).max(), np.abs(back - lps_al[:, :2]).max())
    check("l-matrix = G in patient coordinates, and its inverse", worst < 1e-9, f"max error {worst:.1e} mm")

    moved = [int(k) for k in per.slice[~per.segment.isin(tab.index[tab.reference])]]
    ks = sorted(int(k) for k in rng.choice(moved, size=min(a.n, len(moved)), replace=False))
    bad = []
    for k in ks:
        raw = pydicom.dcmread(a.xcdicom / s / "sf" / f"{k:04d}.dcm").pixel_array
        want = pydicom.dcmread(a.xcdicom / s / "sf_aligned" / f"{k:04d}.dcm").pixel_array
        if not np.array_equal(realign_slice(raw, tab, k), want):
            bad.append(k)
    check(f"{len(ks)} moved slices: 1101 DICOM realigned with the table = 1103 DICOM", not bad,
          f"slices {ks}; differing {bad}")
    print("ALL PASS" if ok else "SOME CHECKS FAILED")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
