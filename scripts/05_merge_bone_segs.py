"""Merge the BoneHub per-region Slicer segmentations of one VHP subject into a
single labelmap volume.

Input: <hf>/visible_human_3d_models/CT/Segmentation/{01_Male,02_Female}/*.seg.nrrd
(11 files per subject, all on the subject's CT grid; each file may itself hold
several layers). Every bone gets one global label value, the same for both
subjects (labels.csv). Bones whose voxels overlap are put on different layers
(greedy colouring of the overlap graph), so each layer is a plain labelmap.

Output per subject:
  <SUBJ>_bones.seg.nrrd           Slicer segmentation (4D if more than one layer)
  <SUBJ>_bones_layer<k>.nrrd      the same layers as plain 3D labelmaps
  <SUBJ>_overlaps.csv             overlapping bone pairs and voxel counts
and labels.csv (label value, name, region) shared by both subjects."""
import csv
import re
import sys
from pathlib import Path

import nrrd
import numpy as np
from scipy import ndimage

hf, outdir = Path(sys.argv[1]), Path(sys.argv[2])
outdir.mkdir(parents=True, exist_ok=True)
SEGDIR = hf / "visible_human_3d_models/CT/Segmentation"
SUBJECTS = {"01_Male": "VHP-M", "02_Female": "VHP-F"}
REGIONS = ["SKULL", "SPINAL_COLUMN", "THORAX",
           "UPPER_EXTREMITY_LEFT", "HAND_LEFT", "UPPER_EXTREMITY_RIGHT", "HAND_RIGHT",
           "LOWER_EXTREMITY_LEFT", "FOOT_LEFT", "LOWER_EXTREMITY_RIGHT", "FOOT_RIGHT"]


def natural(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def read_segments(path):
    """Yield (name, color, offset, cropped bool mask) for each segment."""
    data, h = nrrd.read(str(path))
    if data.ndim == 3:
        data = data[None]
    n = sum(1 for k in h if re.fullmatch(r"Segment\d+_Name", k))
    by_layer = {}
    for i in range(n):
        by_layer.setdefault(int(h[f"Segment{i}_Layer"]), []).append(i)
    for layer, idx in by_layer.items():
        lab = data[layer]
        objs = ndimage.find_objects(lab)
        for i in idx:
            lv = int(h[f"Segment{i}_LabelValue"])
            sl = objs[lv - 1] if lv <= len(objs) else None
            name = h[f"Segment{i}_Name"]
            if sl is None:
                print(f"  {path.name}: {name} is empty, skipped")
                continue
            color = [float(c) for c in h[f"Segment{i}_Color"].split()]
            yield name, color, np.array([s.start for s in sl]), lab[sl] == lv
    return h


def first_header(files):
    return nrrd.read_header(str(files[0]))


# ---- collect segments of both subjects ----
subjects = {}
for sdir, tag in SUBJECTS.items():
    files = [SEGDIR / sdir / f"{r}.seg.nrrd" for r in REGIONS]
    segs = []
    for f in files:
        for name, color, off, mask in read_segments(f):
            segs.append(dict(name=name, region=f.name.split(".")[0], color=color,
                             off=off, mask=mask, nvox=int(mask.sum())))
    names = [s["name"] for s in segs]
    assert len(names) == len(set(names)), "duplicate segment names"
    subjects[tag] = dict(segs=segs, header=first_header(files))
    print(tag, len(segs), "segments")

# ---- one global label table (same value for a bone in both subjects) ----
rank = {r: i for i, r in enumerate(REGIONS)}
table = {}
for tag in subjects:
    for s in subjects[tag]["segs"]:
        table.setdefault(s["name"], s["region"])
order = sorted(table, key=lambda n: (rank[table[n]], natural(n)))
label_of = {n: i + 1 for i, n in enumerate(order)}
assert len(order) < 256
with open(outdir / "labels.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["label", "name", "region"] + [f"in_{t}" for t in subjects])
    present = {t: {s["name"] for s in subjects[t]["segs"]} for t in subjects}
    for n in order:
        w.writerow([label_of[n], n, table[n]] + [int(n in present[t]) for t in subjects])


def overlap(a, b):
    lo = np.maximum(a["off"], b["off"])
    hi = np.minimum(a["off"] + a["mask"].shape, b["off"] + b["mask"].shape)
    if np.any(hi <= lo):
        return 0
    sa = tuple(slice(l - o, h - o) for l, h, o in zip(lo, hi, a["off"]))
    sb = tuple(slice(l - o, h - o) for l, h, o in zip(lo, hi, b["off"]))
    return int(np.count_nonzero(a["mask"][sa] & b["mask"][sb]))


for tag, subj in subjects.items():
    segs, h = subj["segs"], subj["header"]
    shape = tuple(int(x) for x in h["sizes"][-3:])

    # ---- overlap graph ----
    nb = {i: set() for i in range(len(segs))}
    pairs = []
    for i in range(len(segs)):
        for j in range(i + 1, len(segs)):
            v = overlap(segs[i], segs[j])
            if v:
                nb[i].add(j), nb[j].add(i)
                pairs.append((segs[i]["name"], segs[j]["name"], v,
                              v / segs[i]["nvox"], v / segs[j]["nvox"]))
    with open(outdir / f"{tag}_overlaps.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["bone_a", "bone_b", "overlap_voxels", "frac_of_a", "frac_of_b"])
        for p in sorted(pairs, key=lambda p: -p[2]):
            w.writerow([p[0], p[1], p[2], f"{p[3]:.4f}", f"{p[4]:.4f}"])

    # ---- greedy layer assignment (most-connected first) ----
    layer = {}
    for i in sorted(nb, key=lambda i: (-len(nb[i]), label_of[segs[i]["name"]])):
        used = {layer[j] for j in nb[i] if j in layer}
        layer[i] = next(k for k in range(len(segs)) if k not in used)
    nlayers = max(layer.values()) + 1

    vol = np.zeros((nlayers,) + shape, np.uint8)
    for i, s in enumerate(segs):
        sl = tuple(slice(o, o + n) for o, n in zip(s["off"], s["mask"].shape))
        v = vol[layer[i]][sl]
        assert not np.any(v[s["mask"]]), "overlap within a layer"
        v[s["mask"]] = label_of[s["name"]]
    print(f"{tag}: {len(pairs)} overlapping pairs, "
          f"{sum(p[2] for p in pairs)} voxels; {nlayers} layer(s), "
          f"{[sum(1 for i in layer if layer[i] == k) for k in range(nlayers)]} bones per layer")

    # ---- write: Slicer segmentation ----
    sd = np.asarray(h["space directions"], float)[-3:]
    sh = {"type": "unsigned char", "space": h["space"], "encoding": "gzip",
          "space origin": np.asarray(h["space origin"], float)}
    if nlayers > 1:
        sh["kinds"] = ["list", "domain", "domain", "domain"]
        sh["space directions"] = np.vstack([np.full(3, np.nan), sd])
        data = vol
    else:
        sh["kinds"] = ["domain", "domain", "domain"]
        sh["space directions"] = sd
        data = vol[0]
    for k in ("Segmentation_MasterRepresentation", "Segmentation_ReferenceImageExtentOffset"):
        sh[k] = h[k]
    sh["Segmentation_ContainedRepresentationNames"] = "Binary labelmap|"
    srt = sorted(range(len(segs)), key=lambda i: label_of[segs[i]["name"]])
    for k, i in enumerate(srt):
        s = segs[i]
        lo, hi = s["off"], s["off"] + s["mask"].shape - 1
        p = f"Segment{k}_"
        sh[p + "ID"] = s["name"]
        sh[p + "Name"] = s["name"]
        sh[p + "NameAutoGenerated"] = "0"
        sh[p + "Color"] = " ".join(f"{c:g}" for c in s["color"])
        sh[p + "ColorAutoGenerated"] = "0"
        sh[p + "LabelValue"] = str(label_of[s["name"]])
        sh[p + "Layer"] = str(layer[i])
        sh[p + "Extent"] = " ".join(f"{a} {b}" for a, b in zip(lo, hi))
        sh[p + "Tags"] = f"Region:{s['region']}|"
    nrrd.write(str(outdir / f"{tag}_bones.seg.nrrd"), data, sh)

    # ---- write: plain 3D labelmap per layer ----
    for k in range(nlayers):
        nrrd.write(str(outdir / f"{tag}_bones_layer{k}.nrrd"), vol[k],
                   {"type": "unsigned char", "space": h["space"], "encoding": "gzip",
                    "kinds": ["domain"] * 3, "space directions": sd,
                    "space origin": sh["space origin"]})
