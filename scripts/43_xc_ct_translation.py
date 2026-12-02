"""Rough alignment of the realigned colour cryosection volume to the whole-body CT: one 3D translation, no
rotation, so CT and cryosections can be shown together. Fitted by mutual information on block means of about 4 mm.

    43_xc_ct_translation.py <VHP-F|VHP-M> <cryo dir> <ctdicom dir> <out dir> <reports dir>

Inputs:
* <cryo dir>/<SUBJ>_xc_rgb_1mm_aligned.{u8,json} (41_xc_realign.py), which has the geometry of series 1103;
* <ctdicom dir>/<SUBJ>_coarse_ct.nrrd (25_ct_grid.py), in HU, which has the geometry of series 1001.

Steps:
1. Block means of 4 x 4 pixels x 4 slices: CT HU; cryosection luma and RGB; and the fraction of tissue pixels
   in the cryosection (red above blue: the gel is blue and the background black).
2. z from the NLM numbering (user decision, 2026-12-01): the male technical report says CT and anatomic slices
   were renumbered to correspond, so CT image n and cryosection mm n are one level. For VHP-F, whose slice of
   mm n sits at the middle photo (n + 1/3), the same is assumed. The offset is checked to be constant over every
   number both have. x and y start from the median difference of the body centroids at matching numbers.
3. Mattes mutual information, CT fixed and cryosection luma moving, at 16, 8 and 4 mm: x and y, with z fixed.
   For the record, also with z free (the first version of this fit, used before the decision), and with a
   rotation about z (the slice normal); neither is used.
4. Roughness: the in-plane translation is refitted with the CT masked to each of six body regions (fractions
   of the body length) and reported as the difference from the global translation. z is not refitted per
   region, because a slab of near-uniform anatomy barely constrains it.

Outputs:
* <out dir>/<SUBJ>_xc_to_ct_translation.tfm: ITK TranslationTransform in LPS mm, from CT to cryosection points
  (fixed to moving, as ITK registration writes it): p_xc = p_ct + t. Slicer applies it to the cryosection
  volume to put that volume on the CT. A shifted cryosection series has IPP_new = IPP - t.
* <out dir>/<SUBJ>_xc_to_ct_inplane.tfm: the comparison fit with rotation about z (Euler3DTransform).
* <out dir>/<SUBJ>_xc_aligned.nhdr: a detached NRRD header for the realigned RGB volume (the .u8 file is
  referenced, not copied), with the geometry of series 1103, for loading in Slicer.
* <reports dir>/xc_ct_translation_<SUBJ>.{json,png}
"""
import argparse
import json
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import SimpleITK as sitk

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

B = 4                                             # block size: pixels in-plane and slices
MAX_REGION_MM = 30                                # a region's in-plane shift above this is a failed fit
REGIONS = [("head", 0.0, 0.13), ("thorax", 0.13, 0.32), ("abdomen, pelvis", 0.32, 0.52),
           ("thighs", 0.52, 0.74), ("legs", 0.74, 0.93), ("feet", 0.93, 1.0)]

ap = argparse.ArgumentParser()
ap.add_argument("subj", choices=["VHP-F", "VHP-M"])
ap.add_argument("cryo", type=Path)
ap.add_argument("ctdicom", type=Path)
ap.add_argument("out", type=Path)
ap.add_argument("reports", type=Path)
a = ap.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
s = a.subj


def image(arr, origin, spacing, D):
    im = sitk.GetImageFromArray(np.ascontiguousarray(arr))
    im.SetOrigin([float(v) for v in origin])
    im.SetSpacing([float(v) for v in spacing])
    im.SetDirection([float(v) for v in D.flatten()])
    return im


def block_grid(origin, spacing, D):
    """Origin and spacing of the block-mean grid: block (0,0,0) is centred on pixels 0..B-1."""
    spacing = np.asarray(spacing, float)
    return origin + D @ ((B - 1) / 2 * spacing), spacing * B


# --- cryosection: block means of luma, RGB and tissue fraction --------------------------------------------
meta = json.loads((a.cryo / f"{s}_xc_rgb_1mm_aligned.json").read_text())
nz, ny, nx, _ = meta["shape"]
xc = np.memmap(a.cryo / f"{s}_xc_rgb_1mm_aligned.u8", np.uint8, "r", shape=(nz, ny, nx, 3))
sl = np.asarray(meta["slice_location"])
assert np.allclose(np.diff(sl), meta["slice_spacing"]), "slices are not evenly spaced"
assert meta["image_orientation_patient"] == [1, 0, 0, 0, -1, 0]
ps, dz = meta["pixel_spacing"], meta["slice_spacing"]
xc_origin = np.array([meta["ipp_xy"][0], meta["ipp_xy"][1], -sl[0]])     # IPP of slice 0, as in 34
xc_D = np.diag([1.0, -1.0, -1.0])        # columns: column (i), row (j) and slice (k) directions, LPS
mz, my, mx = nz // B, ny // B, nx // B
luma = np.zeros((mz, my, mx), np.float32)
rgb = np.zeros((mz, my, mx, 3), np.float32)
tissue = np.zeros((mz, my, mx), np.float32)
for k in range(mz):
    blk = np.asarray(xc[k * B:(k + 1) * B, :my * B, :mx * B], np.float32).reshape(B, my, B, mx, B, 3)
    m = blk.mean(axis=(0, 2, 4))
    rgb[k] = m
    luma[k] = m @ np.array([0.299, 0.587, 0.114], np.float32)
    r, g, b = blk[..., 0], blk[..., 1], blk[..., 2]
    tissue[k] = ((r > b + 15) & (r + g + b > 90)).mean(axis=(0, 2, 4))
xcb_origin, xcb_sp = block_grid(xc_origin, [ps, ps, dz], xc_D)

# --- CT: block means of HU ---------------------------------------------------------------------------------
ct = sitk.ReadImage(str(a.ctdicom / f"{s}_coarse_ct.nrrd"))
ct_D = np.array(ct.GetDirection()).reshape(3, 3)
cta = sitk.GetArrayViewFromImage(ct)
cz, cy, cx = (n // B for n in cta.shape)
ctb = np.zeros((cz, cy, cx), np.float32)
for k in range(cz):
    ctb[k] = np.asarray(cta[k * B:(k + 1) * B, :cy * B, :cx * B], np.float32).reshape(B, cy, B, cx, B).mean(axis=(0, 2, 4))
ctb_origin, ctb_sp = block_grid(np.array(ct.GetOrigin()), ct.GetSpacing(), ct_D)


# --- start: z from the area profile, x and y from the centroids ------------------------------------------
def profile(mask, origin, sp, D):
    area = mask.sum(axis=(1, 2)) * sp[0] * sp[1]
    cent = np.full((mask.shape[0], 3), np.nan)
    for k in range(mask.shape[0]):
        jj, ii = np.nonzero(mask[k])
        if len(ii) > 10:
            cent[k] = (origin + (np.c_[ii, jj, np.full(len(ii), k)] * sp) @ D.T).mean(0)
    z = origin[2] + D[2, 2] * sp[2] * np.arange(mask.shape[0])
    return area, cent, z


ct_body = ctb > -400
xc_body = tissue > 0.5
a_ct, c_ct, z_ct = profile(ct_body, ctb_origin, ctb_sp, ct_D)
a_xc, c_xc, z_xc = profile(xc_body, xcb_origin, xcb_sp, xc_D)
o_xc = np.argsort(z_xc)                                   # np.interp needs increasing x
best = (-2.0, 0.0)
for tz in np.arange(-1500.0, 1500.0, 1.0):                # p_xc = p_ct + t
    zq = z_ct + tz
    inside = (zq >= z_xc.min()) & (zq <= z_xc.max())
    if inside.sum() < 0.7 * min(len(z_ct), len(z_xc)):
        continue
    u, v = a_ct[inside], np.interp(zq[inside], z_xc[o_xc], a_xc[o_xc])
    ncc = float(np.corrcoef(u, v)[0, 1])
    if ncc > best[0]:
        best = (ncc, tz)
ncc_z, tz_profile = best                                  # kept for the record only

# z from the NLM numbering: CT image n (25's slice table) and cryosection mm n are one level
ct_sl = pd.read_csv(a.ctdicom / f"{s}_coarse_slices.csv", usecols=["k", "slice_location", "z"])
z_xc_of_mm = dict(zip(np.floor(sl + 1e-6).astype(int), -sl))           # cryosection z = -SliceLocation (34)
offs = np.array([z_xc_of_mm[n] - z for n, z in zip(ct_sl.slice_location.astype(int), ct_sl.z) if n in z_xc_of_mm])
assert len(offs) > 1000 and np.ptp(offs) < 1e-6, "CT and cryosection numbering offset not constant"
tz_num = float(offs.mean())
zq = z_ct + tz_num
use = (a_ct > 0.2 * a_ct.max()) & (zq >= z_xc.min()) & (zq <= z_xc.max())
cx_at = np.interp(zq[use], z_xc[o_xc], c_xc[o_xc, 0])
cy_at = np.interp(zq[use], z_xc[o_xc], c_xc[o_xc, 1])
t0 = np.array([np.nanmedian(cx_at - c_ct[use, 0]), np.nanmedian(cy_at - c_ct[use, 1]), tz_num])
print(f"{s}: z from the NLM numbering, t_z = {tz_num:.3f} mm over {len(offs)} numbers "
      f"(area profile alone: {tz_profile:.0f}, NCC {ncc_z:.3f}); start t = {np.round(t0, 1)} mm")

# --- mutual information ------------------------------------------------------------------------------------
fixed = image(ctb, ctb_origin, ctb_sp, ct_D)
moving = image(luma, xcb_origin, xcb_sp, xc_D)
body_img = image(ct_body.astype(np.uint8), ctb_origin, ctb_sp, ct_D)
fmask = sitk.BinaryDilate(body_img, [5, 5, 5])            # about 2 cm of air around the body
centre = np.nanmean(c_ct[use], axis=0)


def register(weights, t_init, angle=0.0, mask=fmask, lr=8.0, levels=(4, 2, 1)):
    tf = sitk.Euler3DTransform()
    tf.SetCenter([float(v) for v in centre])
    tf.SetRotation(0.0, 0.0, angle)
    tf.SetTranslation([float(v) for v in t_init])
    R = sitk.ImageRegistrationMethod()
    R.SetMetricAsMattesMutualInformation(32)
    R.SetMetricSamplingStrategy(R.RANDOM)
    R.SetMetricSamplingPercentage(0.3, 1)
    R.SetMetricFixedMask(mask)
    R.SetInterpolator(sitk.sitkLinear)
    R.SetOptimizerAsRegularStepGradientDescent(learningRate=lr, minStep=0.02, numberOfIterations=400,
                                               relaxationFactor=0.6)
    R.SetOptimizerScalesFromPhysicalShift()
    R.SetOptimizerWeights(weights)
    R.SetShrinkFactorsPerLevel(list(levels))
    R.SetSmoothingSigmasPerLevel([{4: 2, 2: 1, 1: 0}[f] for f in levels])
    R.SmoothingSigmasAreSpecifiedInPhysicalUnitsOff()
    R.SetInitialTransform(tf, inPlace=True)
    R.Execute(fixed, moving)
    return tf, R.GetMetricValue()


def metric_at(t):
    R = sitk.ImageRegistrationMethod()
    R.SetMetricAsMattesMutualInformation(32)
    R.SetMetricSamplingStrategy(R.NONE)
    R.SetMetricFixedMask(fmask)
    R.SetInterpolator(sitk.sitkLinear)
    R.SetInitialTransform(sitk.TranslationTransform(3, [float(v) for v in t]))
    return R.MetricEvaluate(fixed, moving)


tf_t, m_t = register([0, 0, 0, 1, 1, 0], t0)            # x and y; z stays at the numbering
t = np.array(tf_t.GetTranslation())
assert t[2] == tz_num
tf_free, m_free = register([0, 0, 0, 1, 1, 1], t0)       # for the record: z free
t_free = np.array(tf_free.GetTranslation())
tf_r, m_r = register([0, 0, 1, 1, 1, 0], t)               # for the record: plus rotation about z
angle_z = float(np.degrees(tf_r.GetAngleZ()))
print(f"{s}: translation t = {np.round(t, 2)} mm, MI {metric_at(t0):.4f} -> {metric_at(t):.4f}")
print(f"{s}: with z free: t = {np.round(t_free, 2)} mm, MI {metric_at(t_free):.4f}")
print(f"{s}: with rotation about z: {angle_z:+.2f} deg, t = {np.round(tf_r.GetTranslation(), 1)} mm, "
      f"MI {m_r:.4f} (translation only {m_t:.4f})")

# --- roughness: translation per body region -----------------------------------------------------------------
rows_body = np.flatnonzero(a_ct > 0.02 * a_ct.max())
k_top, k_bot = rows_body[0], rows_body[-1]
regions = []
for name, f0, f1 in REGIONS:
    k0, k1 = int(k_top + f0 * (k_bot - k_top)), int(k_top + f1 * (k_bot - k_top))
    slab = np.zeros_like(ct_body, np.uint8)
    slab[k0:k1 + 1] = 1
    m = sitk.And(fmask, image(slab, ctb_origin, ctb_sp, ct_D))
    # In-plane only, small steps, from the global fit. Along z a slab of near-uniform anatomy (the thighs)
    # barely constrains the fit, and with large steps the thorax, where the CT's 480 mm reconstruction
    # circle cuts off the arms and the cryosections do not, jumped far. A shift above MAX_REGION_MM is
    # reported as a failed fit, not as a residual.
    tf_reg, m_reg = register([0, 0, 0, 1, 1, 0], t, mask=m, lr=2.0, levels=(2, 1))
    d = (np.array(tf_reg.GetTranslation()) - t)[:2]
    ok = bool(np.linalg.norm(d) <= MAX_REGION_MM)
    zr = (z_ct[k0], z_ct[k1])
    regions.append(dict(region=name, ct_z_mm=[round(float(v), 1) for v in zr], fit_ok=ok,
                        dxy_mm=[round(float(v), 1) for v in d], dxy_norm_mm=round(float(np.linalg.norm(d)), 1)))
    print(f"  {name:16s} CT z {zr[0]:7.1f}..{zr[1]:7.1f}: region - global, in-plane = {np.round(d, 1)} "
          f"(|{np.linalg.norm(d):.1f}| mm){'' if ok else '  FIT FAILED'}")

# --- outputs -----------------------------------------------------------------------------------------------
sitk.WriteTransform(sitk.TranslationTransform(3, [float(v) for v in t]), str(a.out / f"{s}_xc_to_ct_translation.tfm"))
sitk.WriteTransform(tf_r, str(a.out / f"{s}_xc_to_ct_inplane.tfm"))
data = (a.cryo / f"{s}_xc_rgb_1mm_aligned.u8").resolve()
fmt = lambda v: "(" + ",".join(f"{x:.10g}" for x in v) + ")"  # noqa: E731
(a.out / f"{s}_xc_aligned.nhdr").write_text(
    "NRRD0004\n"
    f"# realigned colour cryosections of {s}, geometry of series 1103 (41_xc_realign.py, 34_xc_to_dicom.py)\n"
    "type: uint8\ndimension: 4\nspace: left-posterior-superior\n"
    f"sizes: 3 {nx} {ny} {nz}\n"
    f"space directions: none {fmt(xc_D[:, 0] * ps)} {fmt(xc_D[:, 1] * ps)} {fmt(xc_D[:, 2] * dz)}\n"
    "kinds: RGB-color domain domain domain\nendian: little\nencoding: raw\n"
    f"space origin: {fmt(xc_origin)}\n"
    f"data file: {data}\n")
report = dict(
    subject=s,
    convention="ITK fixed-to-moving: p_xc = p_ct + t, LPS mm; a shifted cryosection series has IPP - t",
    fixed=f"{s}_coarse_ct.nrrd (series 1001 geometry), {B}x{B}x{B} block means",
    moving=f"{s}_xc_rgb_1mm_aligned (series 1103 geometry), luma, {B}x{B}x{B} block means",
    z_from="NLM numbering: CT image n and cryosection mm n are one level (fixed; x and y fitted)",
    t_z_numbering_mm=round(tz_num, 4), numbers_compared=int(len(offs)),
    t_free_z_mm=[round(float(v), 2) for v in t_free], mattes_mi_free_z=round(metric_at(t_free), 4),
    t_z_area_profile_mm=float(tz_profile), area_profile_ncc=round(ncc_z, 4),
    start_t_mm=[round(float(v), 2) for v in t0],
    t_mm=[round(float(v), 2) for v in t], ipp_shift_mm=[round(float(-v), 2) for v in t],
    mattes_mi_start=round(metric_at(t0), 4), mattes_mi_final=round(metric_at(t), 4),
    inplane_rotation=dict(angle_z_deg=round(angle_z, 2), t_mm=[round(float(v), 2) for v in tf_r.GetTranslation()],
                          centre_mm=[round(float(v), 2) for v in centre], mattes_mi=round(m_r, 4),
                          mattes_mi_translation_only=round(m_t, 4)),
    regions=regions)
(a.reports / f"xc_ct_translation_{s}.json").write_text(json.dumps(report, indent=1))

# Figure: CT, the cryosection on the CT grid, and a checkerboard; coronal and sagittal through the body centre.
tf_fig = sitk.TranslationTransform(3, [float(v) for v in t])
on_ct = np.stack([sitk.GetArrayFromImage(sitk.Resample(image(rgb[..., c], xcb_origin, xcb_sp, xc_D), fixed, tf_fig,
                                                       sitk.sitkLinear, 0.0)) for c in range(3)], -1) / 255
grey = np.clip((ctb + 200) / 600, 0, 1)[..., None].repeat(3, -1)
idx = np.rint(np.linalg.solve(ct_D * ctb_sp, centre - ctb_origin)).astype(int)    # (i, j, k) of the centre
cuts = {"coronal": (grey[:, idx[1], :], on_ct[:, idx[1], :], ctb_sp[0]),
        "sagittal": (grey[:, :, idx[0]], on_ct[:, :, idx[0]], ctb_sp[1])}
fig, axs = plt.subplots(2, 3, figsize=(12, 15))
for r, (name, (g, c, sp_h)) in enumerate(cuts.items()):
    kk, hh = np.meshgrid(np.arange(g.shape[0]), np.arange(g.shape[1]), indexing="ij")
    check = ((kk * ctb_sp[2] // 40 + hh * sp_h // 40) % 2 == 0)[..., None]
    for col, (im, title) in enumerate([(g, "CT"), (c, "cryosection, shifted by -t"),
                                        (np.where(check, g, c), "checkerboard, 40 mm")]):
        axs[r, col].imshow(im, aspect=ctb_sp[2] / sp_h, interpolation="nearest")
        axs[r, col].set_title(f"{s} {name}: {title}", fontsize=9)
        axs[r, col].axis("off")
fig.suptitle(f"{s}: translation-only fit, t = {np.round(t, 1)} mm (CT -> cryosection, LPS)", fontsize=11)
fig.tight_layout()
fig.savefig(a.reports / f"xc_ct_translation_{s}.png", dpi=80)
print(f"wrote {a.out}/{s}_xc_to_ct_translation.tfm, _inplane.tfm, _xc_aligned.nhdr; "
      f"{a.reports}/xc_ct_translation_{s}.json, .png")
