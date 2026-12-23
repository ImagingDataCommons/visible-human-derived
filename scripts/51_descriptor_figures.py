"""Make Figures 2-5 of the dataset descriptor (paper/descriptor.md) in paper/figures/, from the volumes in work/.

    .venv/bin/python -I scripts/51_descriptor_figures.py work reports paper/figures

The figures are drawn at the text width of the PDF (6.0 in), so the type sizes here are the printed sizes. They
have no axes and no titles: panels carry letters, or short row and column headings, and the captions in
descriptor.md say what each panel shows. The report figures of the same views (04, 28, 42, 43 in reports/) are
left as they are.

  fig2_wholebody_ct.png  whole-body CT, coarse grid (work/ctdicom/<S>_coarse_ct.nrrd, series 1001): coronal slice,
                         midline sagittal slice, coronal MIP, for VHP-F and VHP-M; the junctions of the IDC series
                         in red (work/ctdicom/<S>_coarse_slices.csv). The views of 04_stitch.py.
  fig3_ct_grids.png      VHP-F: three IDC source slices and the same slices on the coarse and fine grids, 100 mm
                         crops centred on the densest bone; the picks of 28_ct_grid_eval.py.
  fig4_realign.png       VHP-M, NLM mm 1181-1460: coronal and sagittal cuts as acquired and realigned
                         (work/cryo/<S>_xc_rgb_1mm[_aligned].u8), events dotted; the view of 42_xc_realign_detail.py.
  fig5_xc_ct_head_thorax.png, fig6_xc_ct_abdomen_thighs.png, fig7_xc_ct_legs_feet.png
                         the realigned cryosections moved by -t (reports/xc_ct_translation_<S>.json) onto the coarse
                         CT, as a checkerboard of 50 mm squares, by the six body regions of 43_xc_ct_translation.py
                         (Table 7), two per figure: for each region and subject an axial and a long-axis slice
                         (sagittal, or coronal; through the right leg for the thighs, legs and feet), cropped to the
                         CT body; full resolution, nearest neighbour.

figures.json records what each figure shows (slices, rows, columns, t), for the captions and the number
check (52). Figure 1 is drawn in HTML: paper/figures/src/fig1_structure.html, rendered by paper/figures/src/render.sh.
"""
import argparse
import importlib.util
import itertools
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pydicom
from scipy import ndimage

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from vhp import SERIES, stitch_geometry  # noqa: E402

spec = importlib.util.spec_from_file_location("ct2dcm", Path(__file__).parent / "26_ct_to_dicom.py")
ct2dcm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ct2dcm)

ap = argparse.ArgumentParser()
ap.add_argument("work", type=Path)
ap.add_argument("reports", type=Path)
ap.add_argument("out", type=Path)
a = ap.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
CTD, CRYO = a.work / "ctdicom", a.work / "cryo"
PARAMS = {}                     # what each figure shows, written to figures.json for the captions and 52

TEXT_W = 6.0                    # in: text width of the PDF (pandoc's typst template: US Letter, 1.25 in margins)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "savefig.dpi": 300})
LETTER = dict(fontsize=10, fontweight="bold", va="bottom", ha="left")


def letter(ax, s):
    ax.text(0, 1.006, s, transform=ax.transAxes, **LETTER)


def save(fig, name):
    fig.savefig(a.out / name, facecolor="white")
    plt.close(fig)
    print(f"wrote {a.out / name}")


def junction_rows(subj):
    sl = pd.read_csv(CTD / f"{subj}_coarse_slices.csv", usecols=["k", "series_idx"]).sort_values("k")
    return sl.k.values[1:][np.diff(sl.series_idx.values) != 0]          # first slice of each later IDC series


# ---------------------------------------------------------------- Figure 2: whole-body CT
views = []
for subj in ("VHP-F", "VHP-M"):
    vol, sp, org = ct2dcm.read_grid(CTD, subj, "coarse")
    nz, ny, nx = vol.shape
    body_rows = np.zeros(ny, bool)
    mip = np.full((nz, nx), -1024, np.int16)
    for k0 in range(0, nz, 64):                                          # in slabs, to bound memory
        slab = np.asarray(vol[k0:k0 + 64])
        body_rows |= (slab > -500).any(axis=(0, 2))
        mip[k0:k0 + 64] = slab.max(axis=1)
    cy = int(np.median(np.nonzero(body_rows)[0]))                       # as in 04_stitch.py
    views.append((subj, sp, nz, junction_rows(subj),
                  [(np.asarray(vol[:, cy, :]), nx, (-400, 800)), (np.asarray(vol[:, :, nx // 2]), ny, (-400, 800)),
                   (mip, nx, (-400, 1500))]))
    PARAMS.setdefault("fig2", {})[subj] = dict(coronal_row=cy, sagittal_column=nx // 2,
                                               junction_slices=[int(k) for k in junction_rows(subj)])
    print(f"Figure 2 {subj}: {PARAMS['fig2'][subj]}")
widths = [n * sp for (_, sp, _, _, pan) in views for (_, n, _) in pan]
hmax = max(nz for (_, _, nz, _, _) in views)
gap = 0.06 * np.mean(widths)
scale = TEXT_W / (sum(widths) + gap * 6)                                 # in per mm
top = 0.22
fig = plt.figure(figsize=(TEXT_W, hmax * scale + top))
x, n = 0.0, 0
for gi, (subj, sp, nz, junc, pan) in enumerate(views):
    if gi:
        x += gap
    for img, ncol, (lo, hi) in pan:
        w = ncol * sp
        ax = fig.add_axes([x * scale / TEXT_W, 0, w * scale / TEXT_W, hmax * scale / (hmax * scale + top)])
        ax.imshow(img, cmap="gray", vmin=lo, vmax=hi, extent=(0, w, nz, 0), interpolation="antialiased")
        ax.set_xlim(0, w); ax.set_ylim(hmax, 0); ax.axis("off")
        for k in junc:
            ax.axhline(k, color="#e0201b", lw=0.7)
        ax.text(0, -12, "abcdef"[n], **LETTER)
        x += w + gap
        n += 1
save(fig, "fig2_wholebody_ct.png")

# ---------------------------------------------------------------- Figure 3: grid crops (VHP-F), as 28_ct_grid_eval.py
subj = "VHP-F"
g = stitch_geometry(subj, a.work / "series")
grids = {gr: ct2dcm.read_grid(CTD, subj, gr) for gr in ("coarse", "fine")}
sl = pd.read_csv(CTD / f"{subj}_coarse_slices.csv", dtype={"source_sop": str})
path_of = {}
for u in SERIES[subj]:
    for f in (a.work / "dicom" / subj / u).glob("*.dcm"):
        path_of[pydicom.dcmread(f, stop_before_pixels=True, specific_tags=["SOPInstanceUID"]).SOPInstanceUID] = f


def pick(series_idx, ps, frac):
    ks = sl[(sl.series_idx == series_idx) & (sl.native_spacing == ps)].k.values
    return int(ks[int(frac * (len(ks) - 1))])


blk = sl.groupby(["series_idx", "native_spacing"]).k.size().rename("n").reset_index()
finest = blk[blk.native_spacing == blk.native_spacing.min()].iloc[0]
legs = blk[blk.series_idx >= 1].sort_values("n").iloc[-1]
picks = [("Head", pick(finest.series_idx, finest.native_spacing, 0.6)),
         ("Leg", pick(legs.series_idx, legs.native_spacing, 0.4)),
         ("Trunk", pick(0, 0.9375, 0.6))]
fig, axs = plt.subplots(3, 3, figsize=(TEXT_W, TEXT_W * 0.98), gridspec_kw=dict(wspace=0.03, hspace=0.03,
                                                                              left=0.05, right=1, top=0.955, bottom=0))
sp_c, sp_f = grids["coarse"][1], grids["fine"][1]
for col, head in enumerate(["IDC source", f"Coarse grid, {sp_c:.4g} mm", f"Fine grid, {sp_f:.4g} mm"]):
    axs[0, col].set_title(head, fontsize=8.5, pad=4)
for row, (name, k) in enumerate(picks):
    r = sl.iloc[k]
    ds = pydicom.dcmread(path_of[r.source_sop])
    hu = ds.pixel_array.astype(np.float64) * float(ds.RescaleSlope) + float(ds.RescaleIntercept)
    ipp = [float(v) for v in ds.ImagePositionPatient]
    ps = float(ds.PixelSpacing[0])
    tx, ty = g["t"][int(r.series_idx)]
    bone = hu > 300
    half = bone.copy()
    if row == 1:
        half[:, hu.shape[1] // 2:] = False
    if row == 2:
        half[:, : hu.shape[1] // 4] = False
        half[:, 3 * hu.shape[1] // 4:] = False
    dens = ndimage.gaussian_filter(half.astype(float), 10 / ps)
    jj, ii = np.unravel_index(np.argmax(dens), dens.shape)
    cx, cy = ipp[0] + ii * ps - tx, ipp[1] + jj * ps - ty
    panels = [(hu, ipp[0] - tx, ipp[1] - ty, ps)] + [(np.asarray(grids[gr][0][k]), grids[gr][2][0], grids[gr][2][1],
                                                      grids[gr][1]) for gr in ("coarse", "fine")]
    PARAMS.setdefault("fig3", {})[name] = dict(nlm_image=int(r.slice_location), native_spacing_mm=ps,
                                               centre_mm=[round(cx, 2), round(cy, 2)])
    print(f"Figure 3 {name}: {PARAMS['fig3'][name]}")
    for col, (img, x0, y0, s) in enumerate(panels):
        ax = axs[row, col]
        ax.imshow(img, cmap="gray", vmin=-300, vmax=1500, interpolation="nearest",
                  extent=(x0 - s / 2, x0 + (img.shape[1] - 0.5) * s, y0 + (img.shape[0] - 0.5) * s, y0 - s / 2))
        ax.set_xlim(cx - 50, cx + 50); ax.set_ylim(cy + 50, cy - 50)
        ax.set_xticks([]); ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
    axs[row, 0].set_ylabel(f"{name}, {ps:.4g} mm", fontsize=8.5, labelpad=4)
save(fig, "fig3_ct_grids.png")

# ---------------------------------------------------------------- Figure 4: realignment detail (VHP-M)
subj, (m0, m1, row_i, col_i, (c0, c1), (r0, r1)) = "VHP-M", (1181, 1460, 200, 340, (150, 530), (60, 360))
meta = json.loads((CRYO / f"{subj}_xc_rgb_1mm.json").read_text())
shape = tuple(meta["shape"])
ps = meta["pixel_spacing"]
vols = [np.memmap(CRYO / f"{subj}_xc_rgb_1mm{suf}.u8", dtype=np.uint8, mode="r", shape=shape) for suf in ("", "_aligned")]
k_of = {int(np.floor(s + 1e-6)): i for i, s in enumerate(meta["slice_location"])}
events = pd.read_csv(a.reports / f"xc_boundaries_{subj}.csv").last_a.values
k0, k1 = k_of[m0], k_of[m1] + 1
cuts = [[np.asarray(v[k0:k1, row_i, c0:c1]) for v in vols], [np.asarray(v[k0:k1, r0:r1, col_i]) for v in vols]]
wmm = [(c1 - c0) * ps, (r1 - r0) * ps]
hmm = m1 - m0 + 1
gapx = 0.02 * TEXT_W
pw = (TEXT_W - gapx) / 2                                                 # panel width, in
ph = [pw * hmm / w for w in wmm]                                         # panel heights, in
lh = 0.2                                                                 # room for the letters, in
H = sum(ph) + 2 * lh
fig = plt.figure(figsize=(TEXT_W, H))
y = H
for ri in range(2):
    y -= lh + ph[ri]
    for ci in range(2):
        ax = fig.add_axes([ci * (pw + gapx) / TEXT_W, y / H, pw / TEXT_W, ph[ri] / H])
        ax.imshow(cuts[ri][ci], extent=(0, wmm[ri], m1 + 0.5, m0 - 0.5), interpolation="nearest", aspect="auto")
        ax.axis("off")
        for e in events:
            if m0 <= e < m1:
                ax.axhline(e + 0.5, color="white", lw=0.8, ls=(0, (1.5, 2)))
        letter(ax, "abcd"[2 * ri + ci])
PARAMS["fig4"] = dict(subject=subj, nlm_mm=[m0, m1], coronal_row=row_i, sagittal_column=col_i,
                      events=[int(e) for e in events if m0 <= e < m1])
save(fig, "fig4_realign.png")

# ---------------------------------------------------------------- Figures 5-7: cryosections on the CT, by region
# The six body regions of 43_xc_ct_translation.py (Table 7), two per figure. For each region and subject, an axial
# slice and a long-axis slice, cropped to the CT body, as a checkerboard of CT and the realigned cryosection moved by
# -t, at full resolution (nearest neighbour). Each row is at one scale; a region whose four panels would be too small
# gets one row per subject, if the figure still fits a page.
SQUARE = 50.0                   # mm
MARGIN = 15.0                   # mm of air kept around the body
LONG_MAX = 300.0                # mm: the long-axis panels show at most this much, centred on the axial slice
BODY_HU = -400                  # the CT body threshold of 43
REGION_FIGS = [("fig5", "fig5_xc_ct_head_thorax.png", ("head", "thorax")),
               ("fig6", "fig6_xc_ct_abdomen_thighs.png", ("abdomen, pelvis", "thighs")),
               ("fig7", "fig7_xc_ct_legs_feet.png", ("legs", "feet"))]
LONG = {"head": "sagittal", "thorax": "coronal", "abdomen, pelvis": "coronal", "thighs": "coronal, right leg",
        "legs": "sagittal, right leg", "feet": "sagittal, right leg"}
AXIAL_AT = {"head": 0.45, "thorax": 0.45, "abdomen, pelvis": 0.4, "thighs": 0.4, "legs": 0.4, "feet": 0.55}
GAP, SUBJ_GAP, ROW_GAP, TOP, PAD = 0.1, 0.22, 0.26, 0.2, 0.1   # in
MAX_H = 7.2                     # in: a figure must fit a page with its caption


class Overlay:
    """the coarse CT of a subject and the realigned cryosection moved by -t, sampled on CT planes"""

    def __init__(self, subj):
        self.vol, self.sp, self.org = ct2dcm.read_grid(CTD, subj, "coarse")     # p = org + (i sp, j sp, -k)
        self.nz, self.ny, self.nx = self.vol.shape
        self.nlm = pd.read_csv(CTD / f"{subj}_coarse_slices.csv")["slice_location"].to_numpy()  # NLM image number
        tr = json.loads((a.reports / f"xc_ct_translation_{subj}.json").read_text())
        self.t = t = np.asarray(tr["t_mm"])                                         # p_xc = p_ct + t
        self.regions = {r["region"]: r for r in tr["regions"]}
        meta = json.loads((CRYO / f"{subj}_xc_rgb_1mm_aligned.json").read_text())
        self.xz, self.xy, self.xx, _ = meta["shape"]
        self.xc = np.memmap(CRYO / f"{subj}_xc_rgb_1mm_aligned.u8", np.uint8, "r", shape=(self.xz, self.xy, self.xx, 3))
        assert meta["image_orientation_patient"] == [1, 0, 0, 0, -1, 0]
        xps, dz = meta["pixel_spacing"], meta["slice_spacing"]
        x0, y0, z0 = meta["ipp_xy"][0], meta["ipp_xy"][1], -meta["slice_location"][0]   # p = (x0 + i ps, y0 - j ps, z0 - k dz)
        org, sp = self.org, self.sp
        self.kx = np.rint((z0 - (org[2] - np.arange(self.nz) + t[2])) / dz).astype(int)     # cryosection slice per CT slice
        self.ix = np.rint((org[0] + np.arange(self.nx) * sp + t[0] - x0) / xps).astype(int)  # ... column per CT column
        self.jx = np.rint((y0 - (org[1] + np.arange(self.ny) * sp + t[1])) / xps).astype(int)  # ... row per CT row

    def krange(self, region):
        ztop, zbot = self.regions[region]["ct_z_mm"]
        return int(np.rint(self.org[2] - ztop)), int(np.rint(self.org[2] - zbot))

    def axial(self, k, rows, cols):
        ct = np.asarray(self.vol[k][np.ix_(rows, cols)])
        rgb = np.zeros(ct.shape + (3,), np.uint8)
        if 0 <= self.kx[k] < self.xz:
            jj, ii = self.jx[rows], self.ix[cols]
            okr, okc = (jj >= 0) & (jj < self.xy), (ii >= 0) & (ii < self.xx)
            rgb[np.ix_(np.flatnonzero(okr), np.flatnonzero(okc))] = self.xc[self.kx[k]][np.ix_(jj[okr], ii[okc])]
        return ct, rgb, (rows * self.sp, cols * self.sp)

    def coronal(self, j, ks, cols):
        ct = np.asarray(self.vol[ks[0]:ks[-1] + 1, j, :])[:, cols]
        rgb = np.zeros(ct.shape + (3,), np.uint8)
        jj, ii = self.jx[j], self.ix[cols]
        ok = (ii >= 0) & (ii < self.xx)
        for n, k in enumerate(ks):
            if 0 <= self.kx[k] < self.xz and 0 <= jj < self.xy:
                rgb[n, ok] = self.xc[self.kx[k], jj][ii[ok]]
        return ct, rgb, (ks * 1.0, cols * self.sp)

    def sagittal(self, i, ks, rows):
        ct = np.asarray(self.vol[ks[0]:ks[-1] + 1, :, i])[:, rows]
        rgb = np.zeros(ct.shape + (3,), np.uint8)
        ii, jj = self.ix[i], self.jx[rows]
        ok = (jj >= 0) & (jj < self.xy)
        for n, k in enumerate(ks):
            if 0 <= self.kx[k] < self.xz and 0 <= ii < self.xx:
                rgb[n, ok] = self.xc[self.kx[k], :, ii][jj[ok]]
        return ct, rgb, (ks * 1.0, rows * self.sp)

    def body(self, k):
        """2D CT body mask of slice k, without small pieces (packing, table edges)"""
        return clean(ndimage.binary_opening(np.asarray(self.vol[k]) > BODY_HU, iterations=3))

    def span(self, idx, n):
        m = int(np.ceil(MARGIN / self.sp))
        return np.arange(max(idx.min() - m, 0), min(idx.max() + m + 1, n))


def clean(m):
    lab, n = ndimage.label(m)
    if n == 0:
        return m
    size = ndimage.sum(m, lab, range(1, n + 1))
    return np.isin(lab, np.flatnonzero(size > 0.05 * size.max()) + 1)


def checker(ct, rgb, coords):
    """squares fixed in patient coordinates (mm from the CT origin), so the panels of a region agree"""
    v, u = np.meshgrid(coords[0], coords[1], indexing="ij")
    grey = (np.clip((ct.astype(np.float32) + 200) / 600, 0, 1) * 255).astype(np.uint8)[..., None].repeat(3, -1)
    return np.where(((v // SQUARE + u // SQUARE) % 2 == 0)[..., None], grey, rgb)


def region_panels(ov, region):
    """the axial and the long-axis panel of a region: (image, width mm, height mm, mark), and what they show. The
    mark is where the other panel's plane cuts this one: ("row" | "col", index)."""
    k0, k1 = ov.krange(region)
    ka = int(np.rint(k0 + AXIAL_AT[region] * (k1 - k0)))
    mk, half = int(np.ceil(MARGIN)), int(LONG_MAX // 2)
    ks = np.arange(max(k0 - mk, ka - half, 0), min(k1 + mk, ka + half, ov.nz))
    body = np.zeros((ov.ny, ov.nx), bool)
    for k in range(k0, k1, 4):
        body |= ov.body(k)
    body = clean(body)
    m = ov.body(ka)
    if LONG[region].endswith("right leg"):
        mid = int(np.nonzero(body)[1].mean())            # LPS x grows to the patient's left: right = left of the midline
        body[:, mid:] = False
        m[:, mid:] = False
    rows_b, cols_b = np.nonzero(body)
    ra, ca = np.nonzero(m)
    a_rows, a_cols = ov.span(ra, ov.ny), ov.span(ca, ov.nx)
    if LONG[region].startswith("sagittal"):
        i = int(np.rint(cols_b.mean()))
        lct, lrgb, lc = ov.sagittal(i, ks, ov.span(rows_b, ov.ny))
        where, a_mark = dict(plane="sagittal", ct_column=i), ("col", i - a_cols[0])
    else:
        j = int(np.rint(rows_b.mean()))
        lct, lrgb, lc = ov.coronal(j, ks, ov.span(cols_b, ov.nx))
        where, a_mark = dict(plane="coronal", ct_row=j), ("row", j - a_rows[0])
    act, argb, ac = ov.axial(ka, a_rows, a_cols)
    where.update(right_leg=LONG[region].endswith("right leg"), region_ct_slices=[k0, k1], axial_ct_slice=ka,
                 axial_nlm_image=int(ov.nlm[ka]), long_axis_ct_slices=[int(ks[0]), int(ks[-1])],
                 long_axis_mm=int(len(ks)))
    return [(checker(act, argb, ac), act.shape[1] * ov.sp, act.shape[0] * ov.sp, a_mark),
            (checker(lct, lrgb, lc), lct.shape[1] * ov.sp, lct.shape[0] * 1.0, ("row", ka - ks[0]))], where


def layout(per, split):
    """the rows of a region: one row of four panels, or one row per subject at one scale"""
    if not split:
        four = per["VHP-F"] + per["VHP-M"]
        return [(four, (TEXT_W - PAD - 2 * GAP - SUBJ_GAP) / sum(q[1] for q in four), {0: "VHP-F", 2: "VHP-M"})]
    sc = min((TEXT_W - PAD - GAP) / sum(q[1] for q in per[s]) for s in per)
    return [(per[s], sc, {0: s}) for s in ("VHP-F", "VHP-M")]


def fig_height(rows):
    return TOP + sum(max(q[2] for q in p) * sc for p, sc, _ in rows) + ROW_GAP * (len(rows) - 1) + PAD


def mark(ax, img, m):
    """a small black triangle outside the left or bottom edge"""
    h, w = img.shape[:2]
    kw = dict(color="black", markersize=3.5, clip_on=False, linestyle="none")
    if m[0] == "row":
        ax.plot([-0.5 - 0.03 * w], [m[1]], marker=">", **kw)
    else:
        ax.plot([m[1]], [h - 0.5 + 0.03 * h], marker="^", **kw)


ovs = {s: Overlay(s) for s in ("VHP-F", "VHP-M")}
for key, fname, regions in REGION_FIGS:
    PARAMS[key] = {"square_mm": SQUARE, "margin_mm": MARGIN, "long_axis_max_mm": LONG_MAX}
    pers = []
    for region in regions:
        per = {}
        for s in ("VHP-F", "VHP-M"):
            per[s], where = region_panels(ovs[s], region)
            PARAMS[key].setdefault(region, {})[s] = where
            print(f"Figure {key[3:]} {region} {s}: {where}")
        pers.append(per)
    best = None                 # the splits that make the smallest scale largest, within the page
    for splits in itertools.product((False, True), repeat=len(pers)):
        rows = [r for per, sp_ in zip(pers, splits) for r in layout(per, sp_)]
        if fig_height(rows) <= MAX_H and (best is None or min(r[1] for r in rows) > best[0]):
            best = (min(r[1] for r in rows), splits, rows)
    smallest, splits, rows = best
    PARAMS[key]["one_row_per_subject"] = [r for r, sp_ in zip(regions, splits) if sp_]
    H = fig_height(rows)
    fig = plt.figure(figsize=(TEXT_W, H))
    y, n = H - TOP, 0
    for panels, scale, names in rows:
        x = 0.0
        for pi, (img, w, h, m) in enumerate(panels):
            if pi == 2:
                x += SUBJ_GAP - GAP
            wi, hi = w * scale, h * scale
            ax = fig.add_axes([x / TEXT_W, (y - hi) / H, wi / TEXT_W, hi / H])
            ax.imshow(img, interpolation="antialiased", aspect="auto")     # the axes box has the mm aspect
            ax.set_xlim(-0.5, img.shape[1] - 0.5); ax.set_ylim(img.shape[0] - 0.5, -0.5)
            ax.axis("off")
            mark(ax, img, m)
            ax.text(0, 1 + 0.03 / hi, "abcdefgh"[n], transform=ax.transAxes, **LETTER)
            if pi in names:
                ax.text(0.17 / wi, 1 + 0.03 / hi, names[pi], transform=ax.transAxes, fontsize=8, va="bottom")
            n += 1
            x += wi + GAP
        y -= max(q[2] for q in panels) * scale + ROW_GAP
    print(f"Figure {key[3:]}: {TEXT_W} x {H:.2f} in, smallest scale {smallest:.4f} in/mm")
    save(fig, fname)
(a.out / "figures.json").write_text(json.dumps(PARAMS, indent=1) + "\n")
print(f"wrote {a.out / 'figures.json'}")
