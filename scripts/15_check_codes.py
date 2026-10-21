"""Check the SNOMED CT codes in du_structures.csv against the public FHIR terminology
server tx.fhir.org: every code must exist and be active, and its display name is
printed next to the meaning used here, for review. Category and laterality codes
are checked too.

Output: <out>/msk_codes_check.csv (code, meaning used here, SNOMED display and fully
specified name, active)."""
import csv
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

table, out = Path(sys.argv[1]), Path(sys.argv[2])
LOOKUP = "https://tx.fhir.org/r4/CodeSystem/$lookup"
MODIFIERS = {"7771000": "Left", "24028007": "Right"}


def lookup(code):
    q = urllib.parse.urlencode({"system": "http://snomed.info/sct", "code": code, "_format": "json"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(f"{LOOKUP}?{q}", timeout=60) as r:
                d = json.load(r)
            break
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None, None, False
            time.sleep(5)
        except urllib.error.URLError:
            time.sleep(5)
    else:
        raise RuntimeError(f"lookup of {code} failed")
    params = d["parameter"]
    display = next(x["valueString"] for x in params if x["name"] == "display")
    fsn = next((v["valueString"] for x in params if x["name"] == "designation"
                for v in x["part"] if v["name"] == "value" and v["valueString"].endswith(")")), "")
    inactive = any(x["name"] == "property" and {"name": "code", "valueCode": "inactive"} in x["part"]
                   and {"name": "value", "valueBoolean": True} in x["part"] for x in params)
    return display, fsn, not inactive


codes = {}
for r in csv.DictReader(open(table)):
    codes.setdefault(r["category_code"], r["category_meaning"])
    codes.setdefault(r["type_code"], r["type_meaning"])
codes.update(MODIFIERS)
rows = []
for code, meaning in codes.items():
    display, fsn, active = lookup(code)
    rows.append(dict(code=code, meaning_here=meaning, snomed_display=display or "NOT FOUND",
                     snomed_fsn=fsn, active=active))
    print(f"{code:>10}  {meaning:45s} | {fsn}{'' if active else '  (INACTIVE)'}", flush=True)
    time.sleep(0.3)
with open(out / "msk_codes_check.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
bad = [r for r in rows if r["snomed_display"] == "NOT FOUND" or not r["active"]]
print(f"{len(rows)} codes, {len(bad)} not found or inactive")
