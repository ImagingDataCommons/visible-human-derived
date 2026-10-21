"""Merge the University of Denver (DU) musculoskeletal segmentations of one VHP subject
into a single layered labelmap on the grid they were drawn on (the cryosection grid).

Input (14_du_fetch.py), the "Original Segmentation Masks" in 3D Slicer format:
  F/.../Combined/VHF_{Left_Segmentation,Right_Segmentation,Both_Segmentation}.seg.nrrd
  M/.../Full/VHM_{Left_Segmentation,Right_Segmentation,Both_Segmentation}.seg.nrrd
The Left and Right files hold the bones, cartilage, ligaments and muscles of one leg each.
From the Both file only the two fat structures are used; its other two segments (All,
Inner) are envelopes of everything else. The DU spellings vary between subjects and
files; du_structures.csv gives one name, label value and SNOMED CT coding per structure,
the same in both subjects. Structures that share voxels go on different layers (greedy
colouring of the overlap graph, as in 05_merge_bone_segs.py).

The geometry is kept as shipped: LPS axes, VHP-F 0.666 x 0.666 x 0.333 mm, VHP-M
0.3333 x 0.3333 x 1 mm, cropped to the union of the kept segments. It is not consistent
with the DU CT; 18_du_register.py finds the actual relation.

Output to <out>:
  <SUBJ>_msk_native.seg.nrrd   Slicer segmentation, segment tags carry the SNOMED codes
  <SUBJ>_msk_overlaps.csv      overlapping structure pairs
  msk_labels.csv               label value, name, tissue, side, coding, DU source name per subject"""
import csv
import re
import sys
from pathlib import Path

import nrrd
import numpy as np
from scipy import ndimage

du, outdir = Path(sys.argv[1]), Path(sys.argv[2])
outdir.mkdir(parents=True, exist_ok=True)
TABLE = Path(__file__).with_name("du_structures.csv")
SLICER = "Original Segmentation Masks and Aligned Scans-Slicer"
SUBJECTS = {
    "VHP-F": du / "F" / SLICER / "Combined" / "VHF_{}_Segmentation.seg.nrrd",
    "VHP-M": du / "M" / SLICER / "Full" / "VHM_{}_Segmentation.seg.nrrd",
}
# DU spellings -> the du_name used in du_structures.csv
ALIASES = {"Bone_Calcaneous": "Bone_Calcaneus", "Muscle_Illiacus": "Muscle_Iliacus",
           "Muscle_QuadratisFemoris": "Muscle_QuadratusFemoris",
           "Muscle_Semitendonosus": "Muscle_Semitendinosus",
           "Muscle_GluetusMinimus": "Muscle_GluteusMinimus",
           "Muscle_OnturatorInternus": "Muscle_ObturatorInternus",
           "Cartilage_TibiaLat": "Cartilage_TibiaLateral", "Cartilage_TibiaMed": "Cartilage_TibiaMedial"}
LEFT, RIGHT = ("SCT", "7771000", "Left"), ("SCT", "24028007", "Right")

rows = list(csv.DictReader(open(TABLE)))
by_du = {r["du_name"]: r for r in rows}


def structure(du_name):
    """(table row, side or None) for a DU segment name, or None for segments not kept."""
    n = re.sub(r"^VHM_", "", du_name)
    if n in by_du:                                    # sacrum, coccyx, fat
        return by_du[n], None
    m = re.fullmatch(r"(Left|Right)_(.+)", n)
    if m:
        tok = ALIASES.get(m.group(2), m.group(2))
        return by_du[tok], m.group(1).upper()
    return None


def read_segments(path, keep):
    """Yield (DU name, colour, global lattice offset, cropped bool mask), for names keep() accepts."""
    data, h = nrrd.read(str(path))
    data = data if data.ndim == 4 else data[None]
    n = sum(1 for k in h if re.fullmatch(r"Segment\d+_Name", k))
    sp = np.diag(np.asarray(h["space directions"], float)[-3:])
    org = np.asarray(h["space origin"], float)
    objs = [ndimage.find_objects(data[k]) for k in range(data.shape[0])]
    for i in range(n):
        name = h[f"Segment{i}_Name"]
        if not keep(name):
            continue
        ly, lv = int(h[f"Segment{i}_Layer"]), int(h[f"Segment{i}_LabelValue"])
        sl = objs[ly][lv - 1] if lv <= len(objs[ly]) else None
        assert sl is not None, f"{path.name}: {name} is empty"
        color = [float(c) for c in h[f"Segment{i}_Color"].split()]
        yield name, color, org, sp, np.array([s.start for s in sl]), data[ly][sl] == lv


def tag(r, side):
    """Slicer terminology entry: context~category~type~type modifier~region context~region~region modifier."""
    mod = {"LEFT": LEFT, "RIGHT": RIGHT}.get(side, ("", "", ""))
    return ("TerminologyEntry:Segmentation category and type - DICOM master list"
            f"~SCT^{r['category_code']}^{r['category_meaning']}"
            f"~SCT^{r['type_code']}^{r['type_meaning']}"
            f"~{mod[0]}^{mod[1]}^{mod[2]}"
            "~Anatomic codes - DICOM master list~^^~^^|"
            f"Tissue:{r['tissue']}|")


# ---- one global label table: unlateral structures, then left, then right ----
order = [(r, None) for r in rows if r["lateral"] == "0" and r["tissue"] != "FAT"]
order += [(r, s) for s in ("LEFT", "RIGHT") for r in rows if r["lateral"] == "1"]
order += [(r, None) for r in rows if r["tissue"] == "FAT"]
label_name = [r["name"] + (f"_{s}" if s else "") for r, s in order]
label_of = {n: i + 1 for i, n in enumerate(label_name)}
assert len(label_of) < 256

subjects = {}
for tag_s, pattern in SUBJECTS.items():
    segs = []
    for part in ("Left", "Right", "Both"):
        keep = (lambda nm: structure(nm) is not None) if part != "Both" else \
               (lambda nm: "Fat" in nm and structure(nm) is not None)
        for name, color, org, sp, off, mask in read_segments(Path(str(pattern).format(part)), keep):
            r, side = structure(name)
            segs.append(dict(du=name, name=r["name"] + (f"_{side}" if side else ""), row=r, side=side,
                             color=color, org=org, sp=sp, off=off, mask=mask, nvox=int(mask.sum())))
        print(f"{tag_s}: {part} read, {len(segs)} segments so far", flush=True)
    names = [s["name"] for s in segs]
    assert len(names) == len(set(names)), "duplicate structures"
    sp = segs[0]["sp"]
    assert all(np.allclose(s["sp"], sp) for s in segs)
    # put every segment on one lattice: index = (origin - ref origin) / spacing + offset
    ref = segs[0]["org"]
    for s in segs:
        d = (s["org"] - ref) / sp
        assert np.allclose(d, np.rint(d), atol=1e-3), (s["du"], d)
        s["off"] = s["off"] + np.rint(d).astype(int)
    lo = np.min([s["off"] for s in segs], axis=0)
    hi = np.max([s["off"] + s["mask"].shape for s in segs], axis=0)
    for s in segs:
        s["off"] = s["off"] - lo
    subjects[tag_s] = dict(segs=segs, sp=sp, origin=ref + lo * sp, shape=tuple(hi - lo))
    print(f"{tag_s}: {len(segs)} structures, grid {tuple(hi - lo)} at {sp}", flush=True)

with open(outdir / "msk_labels.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["label", "name", "tissue", "side", "category_code", "category_meaning",
                "type_code", "type_meaning", "modifier_code", "modifier_meaning"]
               + [f"du_name_{t}" for t in subjects] + ["note"])
    du_of = {t: {s["name"]: s["du"] for s in subjects[t]["segs"]} for t in subjects}
    for (r, side), n in zip(order, label_name):
        mod = {"LEFT": LEFT, "RIGHT": RIGHT}.get(side, ("", "", ""))
        w.writerow([label_of[n], n, r["tissue"], side or "", r["category_code"], r["category_meaning"],
                    r["type_code"], r["type_meaning"], mod[1], mod[2]]
                   + [du_of[t].get(n, "") for t in subjects] + [r["note"]])


def overlap(a, b):
    lo = np.maximum(a["off"], b["off"])
    hi = np.minimum(a["off"] + a["mask"].shape, b["off"] + b["mask"].shape)
    if np.any(hi <= lo):
        return 0
    sa = tuple(slice(l - o, h - o) for l, h, o in zip(lo, hi, a["off"]))
    sb = tuple(slice(l - o, h - o) for l, h, o in zip(lo, hi, b["off"]))
    return int(np.count_nonzero(a["mask"][sa] & b["mask"][sb]))


for tag_s, subj in subjects.items():
    segs, shape = subj["segs"], subj["shape"]
    nb = {i: set() for i in range(len(segs))}
    pairs = []
    for i in range(len(segs)):
        for j in range(i + 1, len(segs)):
            v = overlap(segs[i], segs[j])
            if v:
                nb[i].add(j), nb[j].add(i)
                pairs.append((segs[i]["name"], segs[j]["name"], v, v / segs[i]["nvox"], v / segs[j]["nvox"]))
    with open(outdir / f"{tag_s}_msk_overlaps.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["structure_a", "structure_b", "overlap_voxels", "frac_of_a", "frac_of_b"])
        for p in sorted(pairs, key=lambda p: -p[2]):
            w.writerow([p[0], p[1], p[2], f"{p[3]:.4f}", f"{p[4]:.4f}"])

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
    print(f"{tag_s}: {len(pairs)} overlapping pairs, {sum(p[2] for p in pairs)} voxels; {nlayers} layers, "
          f"{[sum(1 for i in layer if layer[i] == k) for k in range(nlayers)]} structures per layer", flush=True)

    sd = np.diag(subj["sp"])
    sh = {"type": "unsigned char", "space": "left-posterior-superior", "encoding": "gzip",
          "space origin": subj["origin"], "kinds": ["list", "domain", "domain", "domain"],
          "space directions": np.vstack([np.full(3, np.nan), sd]),
          "Segmentation_MasterRepresentation": "Binary labelmap",
          "Segmentation_ContainedRepresentationNames": "Binary labelmap|",
          "Segmentation_ReferenceImageExtentOffset": "0 0 0"}
    for k, i in enumerate(sorted(range(len(segs)), key=lambda i: label_of[segs[i]["name"]])):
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
        sh[p + "Tags"] = tag(s["row"], s["side"])
    del segs, subj["segs"]
    nrrd.write(str(outdir / f"{tag_s}_msk_native.seg.nrrd"), vol, sh, compression_level=4)
    del vol
