"""Make the figures of the dataset descriptor (paper/descriptor.md) in paper/figures/.

    51_descriptor_figures.py <reports dir> <out dir>

  fig1_structure.png    schematic: the IDC sources, the derived series by Frame of Reference and study, and what the
                        Spatial Registration object relates (drawn here)
  fig2_wholebody_ct.png the whole-body CT of VHP-F and VHP-M side by side (reports/<S>_wholebody_preview.png)
  fig5_xc_ct.png        the shifted cryosections on the CT, VHP-F and VHP-M side by side
                        (reports/xc_ct_translation_<S>.png)

  fig3_ct_grids.png     reports/ct_grid_crops_VHP-F.png, copied
  fig4_realign.png      reports/xc_realign_detail_VHP-M.png, copied
"""
import argparse
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from PIL import Image, ImageDraw, ImageFont

ap = argparse.ArgumentParser()
ap.add_argument("reports", type=Path)
ap.add_argument("out", type=Path)
a = ap.parse_args()
a.out.mkdir(parents=True, exist_ok=True)


def side_by_side(paths, labels, out, gap=30, label_size=36):
    ims = [Image.open(p).convert("RGB") for p in paths]
    h = max(im.height for im in ims)
    ims = [im.resize((round(im.width * h / im.height), h)) if im.height != h else im for im in ims]
    top = label_size + 20
    canvas = Image.new("RGB", (sum(im.width for im in ims) + gap * (len(ims) - 1), h + top), "white")
    draw = ImageDraw.Draw(canvas)
    try:
        font = ImageFont.truetype("Helvetica.ttc", label_size)
    except OSError:
        font = ImageFont.load_default()
    x = 0
    for im, lab in zip(ims, labels):
        canvas.paste(im, (x, top))
        draw.text((x + 10, 5), lab, fill="black", font=font)
        x += im.width + gap
    canvas.save(out, optimize=True)
    print(f"wrote {out} {canvas.size}")


side_by_side([a.reports / "VHP-F_wholebody_preview.png", a.reports / "VHP-M_wholebody_preview.png"],
             ["a  VHP-F", "b  VHP-M"], a.out / "fig2_wholebody_ct.png")
side_by_side([a.reports / "xc_ct_translation_VHP-F.png", a.reports / "xc_ct_translation_VHP-M.png"],
             ["a  VHP-F", "b  VHP-M"], a.out / "fig5_xc_ct.png")

shutil.copyfile(a.reports / "ct_grid_crops_VHP-F.png", a.out / "fig3_ct_grids.png")
shutil.copyfile(a.reports / "xc_realign_detail_VHP-M.png", a.out / "fig4_realign.png")

# ---------------------------------------------------------------- Figure 1: structure of the release
fig, ax = plt.subplots(figsize=(11, 6.2))
ax.set_xlim(0, 110)
ax.set_ylim(0, 62)
ax.axis("off")
GREY, CT, XC, REG = "#e8e8e8", "#d6e4f0", "#f3e1cc", "#e3d9ef"


def box(x, y, w, h, text, color, size=9.5, weight="normal", ls="-"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=color, ec="#444",
                                lw=1.0, ls=ls))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, weight=weight, wrap=True)


def arrow(x0, y0, x1, y1, text="", dashed=False, dx=0, dy=1.2, rad=0.0):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=14, lw=1.2, color="#333",
                                 ls="--" if dashed else "-", connectionstyle=f"arc3,rad={rad}"))
    if text:
        ax.text((x0 + x1) / 2 + dx, (y0 + y1) / 2 + dy, text, ha="center", va="bottom", fontsize=8.5,
                style="italic", color="#222")


# studies (background)
ax.add_patch(FancyBboxPatch((33, 41), 75, 19, boxstyle="round,pad=0.3,rounding_size=2", fc="#f4f8fb", ec="#7a9cc0",
                            lw=1.0, ls=":"))
ax.text(35, 58.2, "CT study (that of the first head-first IDC CT series)", fontsize=9, color="#3d6a99", weight="bold")
ax.add_patch(FancyBboxPatch((33, 1), 75, 36, boxstyle="round,pad=0.3,rounding_size=2", fc="#fcf8f3", ec="#c49a6c",
                            lw=1.0, ls=":"))
ax.text(35, 34.6, "Cryosection study (that of the IDC photographs)", fontsize=9, color="#8a5a2b", weight="bold")

# IDC sources
ax.text(11, 60, "IDC sources", ha="center", fontsize=9.5, weight="bold")
box(1, 44, 20, 10, "CT series:\n2 (VHP-F) or 3 (VHP-M)\npieces, each with its\nown Frame of Reference", GREY, 8.5)
box(1, 12, 20, 8, "Full-colour photographs\n2048 × 1216 px, 0.33 mm\n(FoR 2)", GREY, 8.5)

# derived series
box(40, 44, 50, 10, "1001 / 1002   CT, coarse grid (0.9375 mm)\n1003 / 1004   CT, fine grid (finest native)\n"
    "CT Image / Enhanced CT", CT, 9)
ax.text(54, 42.0, "Frame of Reference 1 (new)", ha="center", fontsize=8.5, color="#3d6a99")
box(40, 12, 18, 8, "1101 / 1102\nas acquired", XC, 9)
box(64, 12, 18, 8, "1103 / 1104\nrealigned", XC, 9)
box(88, 12, 18, 8, "1105 / 1106\nshifted to the CT", XC, 9)
for x, t in ((49, "FoR 2 (IDC photographs)"), (73, "FoR 3 (new)"), (97, "FoR 4 (new)")):
    ax.text(x, 9.6, t, ha="center", fontsize=8.5, color="#8a5a2b")
box(59, 24.5, 28, 6.5, "1107  Spatial Registration\nFoR 3 → 1: −t;   FoR 4 → 1: identity", REG, 8.5)

arrow(21.5, 49, 39.5, 49, "stitch,\nresample in plane")
arrow(21.5, 16, 39.5, 16, "3 × 3 mean\n(VHP-F: 3 photos)")
arrow(58.5, 16, 63.5, 16)
arrow(82.5, 16, 87.5, 16)
ax.text(61, 5.6, "piecewise rigid\nrealignment", ha="center", fontsize=8.5, style="italic")
ax.text(85, 6.4, "translation −t", ha="center", fontsize=8.5, style="italic")
# what the registration object relates
arrow(73, 20.6, 73, 24.0, dashed=True)
arrow(97, 20.6, 87.6, 27.5, dashed=True, rad=0.25)
arrow(73, 31.6, 73, 43.4, dashed=True)
ax.text(1, 1.5, "Each subject (VHP-F, VHP-M) has this structure; FoR numbers\nare per subject. The single-frame and "
        "multi-frame forms\nof a version share a Frame of Reference.", fontsize=8, color="#555")
fig.savefig(a.out / "fig1_structure.png", dpi=200, bbox_inches="tight")
print(f"wrote {a.out / 'fig1_structure.png'}")
