"""Make the validation tables of the dataset descriptor (paper/descriptor.md) from the QC tables in reports/, so
that no number in them is typed by hand.

    50_descriptor_report_tables.py <reports dir> <out dir>

Writes to <out dir>, as pandoc pipe tables with captions:

  grid_eval.md        round-trip RMSE of the two CT grids by source block   (reports/ct_grid_eval.csv)
  realign_events.md   the transform across each event of the realignment, and the NCC across it before and after
                      (reports/xc_boundaries_<S>.csv, reports/xc_realign_<S>.csv)
  ct_shift.md         the translation to the CT and its per-region refits    (reports/xc_ct_translation_<S>.json)
  validators.md       every message of dciodvfy and dcentvfy on the 22 series, with the series it occurs in
                      (reports/ct_dicom_validation.csv, reports/xc_dicom_validation_*.csv,
                       reports/xc_ct_registration_validation_<S>.csv)

It stops if any validator message is an error.
"""
import argparse
import csv
import json
import re
from collections import OrderedDict
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("reports", type=Path)
ap.add_argument("out", type=Path)
a = ap.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
SUBJECTS = ("VHP-F", "VHP-M")


def read(name):
    with open(a.reports / name, newline="") as fh:
        return list(csv.DictReader(fh))


def num(v, fmt="{:+.2f}"):
    """A signed number with a true minus sign, and no negative zero."""
    if abs(v) < 0.005 and "2f" in fmt:
        return "0.00"
    text = fmt.format(v)
    return text.replace("-", "−")


def rng(values, fmt="{:.0f}"):
    lo, hi = min(values), max(values)
    return fmt.format(lo) if fmt.format(lo) == fmt.format(hi) else f"{fmt.format(lo)}–{fmt.format(hi)}"


# ---------------------------------------------------------------- Table: CT grid round trip
rows = read("ct_grid_eval.csv")
md = ["| Subject | Source block | Native pixel (mm) | Slices | Coarse grid RMSE (HU) | Fine grid RMSE (HU) |",
      "|:------|:----------------------|:--------------|------:|---------------:|---------------:|"]
for s in SUBJECTS:
    sub = [r for r in rows if r["subject"] == s]
    fine = float(next(r["grid_spacing"] for r in sub if r["grid"] == "fine"))
    blocks = OrderedDict([("head (finest native)", lambda n: n == fine),
                          ("intermediate", lambda n: fine < n < 0.9375),
                          ("trunk and limbs at 0.9375 mm", lambda n: n == 0.9375)])
    for name, test in blocks.items():
        b = [r for r in sub if test(float(r["native_spacing"]))]
        if not b:
            continue
        natives = sorted({float(r["native_spacing"]) for r in b})
        slices = sum(int(r["slices"]) for r in b if r["grid"] == "coarse")
        co = [float(r["rmse_mean"]) for r in b if r["grid"] == "coarse"]
        fi = [float(r["rmse_mean"]) for r in b if r["grid"] == "fine"]
        nat = "–".join(f"{v:g}" for v in (natives[0], natives[-1])) if len(natives) > 1 else f"{natives[0]:g}"
        md.append(f"| {s} | {name} | {nat} | {slices:,} | {rng(co)} | {rng(fi)} |")
md += ["", "Table: Round trip of the CT grids. Every 5th slice of each source block is interpolated from the grid "
       "back to the pixel centres of its source slice and compared with the source inside the body. RMSE is the "
       "mean over the sampled slices; a range spans the IDC series of the block. 0 means the slices are copied "
       "exactly (`reports/ct_grid_eval.csv`). {#tbl:grid}"]
(a.out / "grid_eval.md").write_text("\n".join(md) + "\n")

# ---------------------------------------------------------------- Table: realignment events
md = ["| Subject | Event (NLM mm, last / first) | Kind | Transform from | θ (°) | dy, dx (px) | Clean-slice estimate where DU is used | NCC as acquired → realigned |",
      "|:------|:---------|:------|:------|-----:|:----------|:-----------------|:----------|"]
for s in SUBJECTS:
    ncc = {r["event"]: r for r in read(f"xc_realign_{s}.csv")}
    for r in read(f"xc_boundaries_{s}.csv"):
        n = ncc[r["event"]]
        est = ""
        if r["source"] == "DU":
            est = f"{num(float(r['s_theta']))}°; {num(float(r['s_dy']))}, {num(float(r['s_dx']))}"
        kind = "block boundary" if r["kind"] == "block" else r["kind"]
        src = "University of Denver" if r["source"] == "DU" else "clean slices"
        event = r["event"].replace("|", " / ")
        md.append(f"| {s} | {event} | {kind} | {src} | {num(float(r['theta']))} | "
                  f"{num(float(r['dy']))}, {num(float(r['dx']))} | {est} | "
                  f"{float(n['ncc_acquired']):.2f} → {float(n['ncc_realigned']):.2f} |")
md += ["", "Table: The transform S across each event of the realigned cryosections, about the centre C "
       "(VHP-F (173, 353), VHP-M (202, 339.5), (row, column) in pixels of the 1 mm grid), and the gradient NCC of "
       "the nearest clean pair of slices across the event before and after realignment. Where the University of "
       "Denver block transform is used, the clean-slice estimate is given for comparison "
       "(`reports/xc_boundaries_<subject>.csv`, `reports/xc_realign_<subject>.csv`). {#tbl:realign}"]
(a.out / "realign_events.md").write_text("\n".join(md) + "\n")

# ---------------------------------------------------------------- Table: shift to the CT
tr = {s: json.loads((a.reports / f"xc_ct_translation_{s}.json").read_text()) for s in SUBJECTS}
fmt_t = lambda t: "(" + ", ".join(num(v, "{:.2f}") for v in t) + ")"
md = ["| | VHP-F | VHP-M |", "|:-------------------------|:---------------|:---------------|"]
md.append("| Translation t (mm, LPS), used | " + " | ".join(fmt_t(tr[s]["t_mm"]) for s in SUBJECTS) + " |")
md.append("| Mattes MI, start → fit | " + " | ".join(
    f"{num(tr[s]['mattes_mi_start'], '{:.3f}')} → {num(tr[s]['mattes_mi_final'], '{:.3f}')}" for s in SUBJECTS) + " |")
md.append("| z of a fit with z free (mm) | " + " | ".join(num(tr[s]['t_free_z_mm'][2], "{:.2f}") for s in SUBJECTS) + " |")
md.append("| Rotation about the normal, fitted for comparison only | " + " | ".join(
    f"{num(tr[s]['inplane_rotation']['angle_z_deg'])}°" for s in SUBJECTS) + " |")
regions = [r["region"] for r in tr["VHP-F"]["regions"]]
assert regions == [r["region"] for r in tr["VHP-M"]["regions"]]
for i, name in enumerate(regions):
    cells = []
    for s in SUBJECTS:
        r = tr[s]["regions"][i]
        cells.append(f"{r['dxy_norm_mm']:.1f}" if r["fit_ok"] else f"failed ({r['dxy_norm_mm']:.1f})")
    md.append(f"| Region refit, {name}: in-plane difference (mm) | " + " | ".join(cells) + " |")
md += ["", "Table: The translation of the realigned cryosections to the CT (p~cryosection~ = p~CT~ + t), and its "
       "roughness. z is fixed by the NLM numbering; x and y are fitted by Mattes mutual information on 4 mm block "
       "means. Each region refit fits x and y again with the CT masked to one body region and gives the in-plane "
       "distance from the global translation; a refit of more than 30 mm is reported as failed "
       "(`reports/xc_ct_translation_<subject>.json`). {#tbl:shift}"]
(a.out / "ct_shift.md").write_text("\n".join(md) + "\n")

# ---------------------------------------------------------------- Table: validator messages
found = OrderedDict()  # (tool, message) -> set of series labels


def add(tool, message, label):
    tool = "dcentvfy" if tool.startswith("dcentvfy") else tool
    assert not message.startswith("Error"), (tool, message, label)
    if message.startswith("(no messages)") or message.startswith("Info"):
        return
    m = re.search(r"Element=<(\w+)>", message) or re.search(r"</(\w+)\(", message)
    if "Missing attribute" in message:
        key = (tool, "Missing value needed to build a DICOMDIR")
    else:
        key = (tool, re.sub(r" - Element=.*", "", message).replace("Warning - ", ""))
    found.setdefault(key, OrderedDict()).setdefault(label, set())
    if m:
        found[key][label].add(m.group(1))


series_ct = {("coarse", "sf"): 1001, ("coarse", "mf"): 1002, ("fine", "sf"): 1003, ("fine", "mf"): 1004}
for r in read("ct_dicom_validation.csv"):
    add(r["tool"], r["message"], (r["subject"], series_ct[(r["grid"], r["form"])]))
series_xc = {"sf": 1101, "mf": 1102, "sf_aligned": 1103, "mf_aligned": 1104, "sf_shifted": 1105, "mf_shifted": 1106}
for s in SUBJECTS:
    for k, n in series_xc.items():
        for r in read(f"xc_dicom_validation_{s}_{k}.csv"):
            add(r["tool"], r["message"], (s, n))
    for r in read(f"xc_ct_registration_validation_{s}.csv"):
        add(r["tool"], r["message"], (s, 1107))

WHY = {
    "Attribute present in one instance but not the other": "The DOI and the Clinical Trial Subject module are "
    "Patient-level attributes that the IDC source instances do not have; unavoidable with the DOI where IDC puts it.",
    "Attribute is empty (zero length) in one instance": "PatientSex is empty in the IDC cryosection photographs "
    "and M or F in the IDC CT, and each derived series copies its source; the registration object relates both.",
    "Missing value needed to build a DICOMDIR": "StudyDate and StudyTime are empty in the IDC cryosection study of "
    "VHP-F, and the derived series keep that study.",
}


def series_text(labels):
    out = []
    for s in SUBJECTS:
        nums = sorted(n for (subj, n) in labels if subj == s)
        if nums:
            out.append(f"{s} {', '.join(map(str, nums))}")
    return "; ".join(out)


md = ["| Tool | Warning | Series | Reason |", "|:------|:----------------|:------------|:------------------------|"]
for (tool, msg), labels in found.items():
    elements = sorted(set().union(*labels.values()))
    why = next(v for k, v in WHY.items() if msg.startswith(k))
    text = msg + (f" ({', '.join(elements)})" if elements else "")
    md.append(f"| {tool} | {text} | {series_text(labels)} | {why} |")
md += ["", "Table: Every warning of dciodvfy and dcentvfy (dicom3tools) on the 22 released series; neither reported "
       "an error. dcentvfy was run with the IDC source instances (CT) or a sample of them (cryosections). "
       "Informational messages about source instances not given to dcentvfy are left out; those references were "
       "checked against IDC instead (`reports/*validation*.csv`). {#tbl:validators}"]
(a.out / "validators.md").write_text("\n".join(md) + "\n")
print(f"wrote {a.out}/grid_eval.md, realign_events.md, ct_shift.md, validators.md")
