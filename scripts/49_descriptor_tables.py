"""Make the tables of the dataset descriptor (paper/descriptor.md) from the released DICOM files, so that no
number in them is typed by hand.

    49_descriptor_tables.py <ctdicom dir> <xcdicom dir> <manifest csv> <out dir> [--xc-headers <csv>]

Reads every instance header of the 22 series (no pixel data) in the folders 47_submitter_manifest.py lists,
and the submitter manifest. Writes to <out dir>:

  series_inventory.csv   one row per series: subject, folder, series number and description, SOP class,
                         modality, instances, frames, rows x columns, pixel spacing, Frame of Reference label,
                         study label, SoftwareVersions, bytes
  series_inventory.md    the same as a pandoc pipe table (Table 1 of the descriptor), with a legend of the
                         Frame of Reference labels
  totals.json            counts and sizes the text quotes, and the checks below

Checks, which stop the script if they fail:
  * every instance is in the manifest and every manifest row is a local instance, with the same SOPInstanceUID;
  * every instance of a series has the same SeriesInstanceUID, study, Frame of Reference, rows, columns and
    pixel spacing;
  * 22 series and 18,058 instances in all;
  * with --xc-headers (work/cryo/xc_headers.csv, from 30_xc_headers.py): the Frame of Reference of the colour
    series as acquired (1101/1102) is that of an IDC cryosection series of the same subject.

Sizes are given both in GB (10^9 bytes) and GiB (2^30 bytes); the text uses GB.
"""
import argparse
import csv
import json
from collections import Counter, OrderedDict
from pathlib import Path

import pydicom

ap = argparse.ArgumentParser()
ap.add_argument("ctdicom", type=Path)
ap.add_argument("xcdicom", type=Path)
ap.add_argument("manifest", type=Path)
ap.add_argument("out", type=Path)
ap.add_argument("--xc-headers", type=Path)
a = ap.parse_args()

SUBJECTS = ("VHP-F", "VHP-M")
CT = [("coarse", "sf"), ("coarse", "mf"), ("fine", "sf"), ("fine", "mf")]
XC = ["sf", "mf", "sf_aligned", "mf_aligned", "sf_shifted", "mf_shifted", "reg"]
TAGS = ["SOPInstanceUID", "SOPClassUID", "SeriesInstanceUID", "SeriesNumber", "SeriesDescription", "Modality",
        "StudyInstanceUID", "FrameOfReferenceUID", "Rows", "Columns", "NumberOfFrames", "PixelSpacing",
        "SharedFunctionalGroupsSequence", "SoftwareVersions", "RegistrationSequence"]

folders = []
for s in SUBJECTS:
    folders += [(s, a.ctdicom / s / g / f, f"ct/{s}/{g}/{f}") for g, f in CT]
    folders += [(s, a.xcdicom / s / f, f"xc/{s}/{f}") for f in XC]

manifest = {}
with open(a.manifest, newline="") as fh:
    for r in csv.DictReader(fh):
        manifest[r["relative_gcs_url"][2:]] = r["SOPInstanceUID"]


def pixel_spacing(ds):
    if "PixelSpacing" in ds:
        return tuple(float(v) for v in ds.PixelSpacing)
    sh = ds.get("SharedFunctionalGroupsSequence")
    if sh and "PixelMeasuresSequence" in sh[0]:
        return tuple(float(v) for v in sh[0].PixelMeasuresSequence[0].PixelSpacing)
    return None


rows, seen = [], set()
for subj, local, rel in folders:
    files = sorted(local.glob("*.dcm"))
    assert files, local
    per = Counter()
    nbytes = frames = 0
    first = None
    for f in files:
        ds = pydicom.dcmread(f, stop_before_pixels=True, specific_tags=TAGS)
        key = f"{rel}/{f.name}"
        assert manifest.get(key) == ds.SOPInstanceUID, (key, "not in the manifest or a different SOPInstanceUID")
        seen.add(key)
        sig = (ds.SeriesInstanceUID, ds.StudyInstanceUID, ds.get("FrameOfReferenceUID"), ds.get("Rows"),
               ds.get("Columns"), pixel_spacing(ds), str(ds.SOPClassUID), int(ds.SeriesNumber))
        per[sig] += 1
        nbytes += f.stat().st_size
        frames += int(ds.get("NumberOfFrames", 1)) if "Rows" in ds else 0
        if first is None:
            first = ds
    assert len(per) == 1, (rel, "instances differ in series, study, Frame of Reference or geometry", per)
    ds = first
    ps = pixel_spacing(ds)
    rows.append(OrderedDict(
        subject=subj,
        folder=rel,
        series_number=int(ds.SeriesNumber),
        series_description=str(ds.get("SeriesDescription", "")),
        sop_class=ds.SOPClassUID.name,
        modality=ds.Modality,
        instances=len(files),
        frames=frames,
        rows=ds.get("Rows", ""),
        columns=ds.get("Columns", ""),
        pixel_spacing_mm=f"{ps[0]:g}" if ps and ps[0] == ps[1] else (f"{ps[0]:g} x {ps[1]:g}" if ps else ""),
        frame_of_reference_uid=ds.get("FrameOfReferenceUID", ""),
        registered_frames_of_reference=" ".join(it.FrameOfReferenceUID for it in ds.get("RegistrationSequence", [])),
        study_instance_uid=ds.StudyInstanceUID,
        series_instance_uid=ds.SeriesInstanceUID,
        software_versions=str(ds.get("SoftwareVersions", "")),
        bytes=nbytes,
    ))
    print(f"{rel:24s} {rows[-1]['series_number']}  {len(files):5d} instances  {frames:5d} frames  {nbytes / 1e9:6.2f} GB")

missing = sorted(set(manifest) - seen)
assert not missing, ("manifest rows with no local file", missing[:5])

# Frame of Reference and study labels, per subject, in order of first use: CT, then the colour versions.
FOR_NAMES = ["whole-body CT (new)", "cryosections as acquired (that of the IDC cryosection series)", "cryosections realigned (new)",
             "cryosections shifted to the CT (new)"]
legend = []
for subj in SUBJECTS:
    order = []
    for r in rows:
        if r["subject"] == subj and r["frame_of_reference_uid"] and r["frame_of_reference_uid"] not in order:
            order.append(r["frame_of_reference_uid"])
    assert len(order) == len(FOR_NAMES), (subj, order)
    labels = {u: f"{subj[-1]}{i + 1}" for i, u in enumerate(order)}
    for r in rows:
        if r["subject"] == subj:
            r["frame_of_reference"] = labels.get(r["frame_of_reference_uid"], "")
            r["registered"] = ", ".join(labels[u] for u in r["registered_frames_of_reference"].split())
    for u, name in zip(order, FOR_NAMES):
        users = sorted({r["series_number"] for r in rows if r["subject"] == subj and r["frame_of_reference_uid"] == u})
        legend.append((labels[u], subj, name, users))
    studies = {r["study_instance_uid"] for r in rows if r["subject"] == subj}
    assert len(studies) == 2, (subj, "expected the CT study and the cryosection study", studies)

if a.xc_headers:
    idc_for = {}
    with open(a.xc_headers, newline="") as fh:
        for r in csv.DictReader(fh):
            idc_for.setdefault(r["FrameOfReferenceUID"], set()).add((r["PatientID"], r["SeriesInstanceUID"]))
    for r in rows:
        if r["folder"].split("/")[-1] in ("sf", "mf") and r["folder"].startswith("xc/"):
            users = idc_for.get(r["frame_of_reference_uid"], set())
            assert users and all(p == r["subject"] for p, _ in users), (r["folder"], "FoR not that of an IDC XC series")
    print("the colour series as acquired share the Frame of Reference of an IDC cryosection series of the subject")

a.out.mkdir(parents=True, exist_ok=True)
with open(a.out / "series_inventory.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

SHORT = {"CT Image Storage": "CT Image", "Enhanced CT Image Storage": "Enhanced CT",
         "Secondary Capture Image Storage": "Secondary Capture",
         "Multi-frame True Color Secondary Capture Image Storage": "MF True Color SC",
         "Spatial Registration Storage": "Spatial Registration"}
CONTENT = {"coarse": "CT, coarse grid", "fine": "CT, fine grid", "sf": "XC as acquired", "mf": "XC as acquired",
           "sf_aligned": "XC realigned", "mf_aligned": "XC realigned", "sf_shifted": "XC shifted to CT",
           "mf_shifted": "XC shifted to CT", "reg": "XC → CT registration"}


def for_cell(r):
    """Frame of Reference number within the subject; for a registration, moving → registered (CT)."""
    own = r["frame_of_reference"][1:]
    if not r["registered"]:
        return own
    moving = [x[1:] for x in r["registered"].split(", ") if x[1:] != own]
    return f"{', '.join(moving)} → {own}"


def spacing(r):
    ps = r["pixel_spacing_mm"]
    return f"{float(ps):.1f}" if ps in ("1", "1.0") else ps


def pair(f, m):
    return f if f == m else f"{f} / {m}"


# One row per series number, VHP-F and VHP-M side by side; the columns' widths follow the dashes.
md = ["| Series | Content | IOD | Instances | Columns × Rows | Pixel spacing (mm) | FoR | Size (GB) |",
      "|-----:|:-----------------|:-----------------|--------------:|:-------------------|---------------:|:-------|------------:|"]
by_number = OrderedDict()
for r in rows:
    by_number.setdefault(r["series_number"], {})[r["subject"]] = r
for number, pr in by_number.items():
    f, m = pr["VHP-F"], pr["VHP-M"]
    key = f["folder"].split("/")
    kind = key[2]
    assert f["sop_class"] == m["sop_class"] and for_cell(f) == for_cell(m), number
    assert CONTENT[kind] == CONTENT[m["folder"].split("/")[2]], number
    if f["rows"]:
        cr = pair(f"{f['columns']} × {f['rows']}", f"{m['columns']} × {m['rows']}")
        ps = pair(spacing(f), spacing(m))
        size = pair(f"{f['bytes'] / 1e9:.2f}", f"{m['bytes'] / 1e9:.2f}")
    else:
        cr, ps, size = "—", "—", "<0.01"
    inst = pair(f"{f['instances']:,}", f"{m['instances']:,}")
    md.append(f"| {number} | {CONTENT[kind]} | {SHORT[f['sop_class']]} | {inst} | {cr} | {ps} | {for_cell(f)} | {size} |")

slices = {s: sorted({r["frames"] for r in rows if r["subject"] == s and r["frames"]}) for s in SUBJECTS}
ct_n = {s: next(r["frames"] for r in rows if r["subject"] == s and r["folder"].startswith("ct/")) for s in SUBJECTS}
xc_n = {s: next(r["frames"] for r in rows if r["subject"] == s and r["folder"].startswith("xc/") and r["frames"])
        for s in SUBJECTS}
assert all(len(v) == 2 for v in slices.values()), slices
names = OrderedDict()
for lab, subj, name, users in legend:
    names.setdefault(lab[1:], (name.replace(f"{subj} ", ""), users))
md.append("")
md.append(
    "Table: The 22 series of VHP-WholeBody-Volumes, from the released files. Where VHP-F and VHP-M differ, "
    "values are given as VHP-F / VHP-M. Single-frame series have one instance per slice; multi-frame series are "
    f"one instance. Every CT volume has {ct_n['VHP-F']:,} / {ct_n['VHP-M']:,} slices, and every cryosection "
    f"(XC) volume {xc_n['VHP-F']:,} / {xc_n['VHP-M']:,}. IOD: MF True Color SC is Multi-frame True Color "
    "Secondary Capture. Size in GB (10^9^ bytes). Frames of Reference (FoR), one set per subject: "
    + "; ".join(f"**{k}**, {name}" for k, (name, users) in names.items())
    + ". For series 1107 the FoR column gives the Frames of Reference it registers → the registered one. "
    "{#tbl:series}")
(a.out / "series_inventory.md").write_text("\n".join(md) + "\n")

total_bytes = sum(r["bytes"] for r in rows)
totals = OrderedDict(
    series=len(rows),
    instances=sum(r["instances"] for r in rows),
    frames=sum(r["frames"] for r in rows),
    bytes=total_bytes,
    GB=round(total_bytes / 1e9, 2),
    GiB=round(total_bytes / 2**30, 2),
    manifest_bytes=a.manifest.stat().st_size,
    bytes_with_manifest=total_bytes + a.manifest.stat().st_size,
    per_subject={s: OrderedDict(series=sum(r["subject"] == s for r in rows),
                                instances=sum(r["instances"] for r in rows if r["subject"] == s),
                                bytes=sum(r["bytes"] for r in rows if r["subject"] == s),
                                GB=round(sum(r["bytes"] for r in rows if r["subject"] == s) / 1e9, 2))
                 for s in SUBJECTS},
    largest_file_bytes={r["folder"]: r["bytes"] for r in rows if r["instances"] == 1 and r["frames"]},
    software_versions=dict(Counter(r["software_versions"] for r in rows)),
)
assert totals["series"] == 22 and totals["instances"] == 18058, totals
(a.out / "totals.json").write_text(json.dumps(totals, indent=2) + "\n")
print(json.dumps({k: v for k, v in totals.items() if k != "largest_file_bytes"}, indent=2))
print(f"wrote {a.out}/series_inventory.csv, series_inventory.md, totals.json")
