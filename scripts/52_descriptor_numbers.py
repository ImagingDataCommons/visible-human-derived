"""Check the numbers in the descriptor's text against the project's sources.

Every number in paper/descriptor.md (outside code, comments, citations and the generated tables) is looked up
in the sources: REPORT.md, README.md, PLAN.md, paper/tables/*, reports/*.csv|json and the view ranges of
scripts/42_xc_realign_detail.py, and paper/figures/figures.json (what each figure shows, from 51). An integer must occur
there as written; a decimal must equal a source value rounded to the same number of places. Numbers that are
not found are listed with their line, for a reader to check by hand. Matching is a typo net, not proof: a
number found in a source may still be used in the wrong place.

The sections "Use of an AI coding assistant" and "Appendix A" are skipped: their numbers come from the session
transcripts, which are not in the repository.

Usage: .venv/bin/python -I scripts/52_descriptor_numbers.py paper/descriptor.md . [--all]
"""
import argparse
import json
import re
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

NUM = re.compile(r"(?<![\w.\-/#:])[−\-+]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?(?![\w/])")
SKIP_SECTIONS = ("## Use of an AI coding assistant", "# Appendix A")


def norm(tok):
    """'−1,234.50' -> Decimal('-1234.50'), or None for things like '1,2' that are lists, not numbers."""
    t = tok.replace("−", "-").lstrip("+")
    if "," in t and not re.fullmatch(r"-?\d{1,3}(,\d{3})+(\.\d+)?", t):
        return None
    try:
        return Decimal(t.replace(",", ""))
    except ArithmeticError:
        return None


def places(d):
    return max(0, -d.as_tuple().exponent)


def strip_text(md):
    """Text to check, as (line number, line) pairs, with code, comments, citations, links and paths removed."""
    out, in_code, in_comment, skip = [], False, False, False
    for i, line in enumerate(md.splitlines(), 1):
        if line.startswith("```"):
            in_code = not in_code
            continue
        if in_code:
            continue
        if "<!--" in line:
            in_comment = "-->" not in line.split("<!--", 1)[1]
            line = line.split("<!--", 1)[0]
        elif in_comment:
            if "-->" in line:
                in_comment = False
                line = line.split("-->", 1)[1]
            else:
                continue
        if line.startswith("#"):
            skip = line.startswith(SKIP_SECTIONS)
        if skip:
            continue
        line = re.sub(r"`[^`]*`", " ", line)                       # code spans: paths, commits, attributes
        line = re.sub(r"\[@[^\]]*\]|@[\w:-]+", " ", line)           # citations and cross-references
        line = re.sub(r"\]\([^)]*\)|<https?://[^>]*>|https?://\S+", " ", line)
        line = re.sub(r"\b10\.\d{4,}/\S+", " ", line)                # DOIs
        line = re.sub(r"\{#[^}]*\}|\{[^}]*width=[^}]*\}", " ", line)
        line = re.sub(r"\b(?:DCM|NCIt|CID|HHSN)\s*\w+|\bC\d{5,}\b|\bv\d+\b|\b\d+(?:\.\d+)+\.\d+\b", " ", line)
        out.append((i, line))
    return out


def source_values(root):
    files = [root / "REPORT.md", root / "README.md", root / "PLAN.md"]
    files += sorted((root / "paper/tables").glob("*"))
    files += sorted((root / "reports").glob("*.csv")) + sorted((root / "reports").glob("*.json"))
    files += [root / "scripts/42_xc_realign_detail.py"]    # the slice ranges of the realignment figure
    files += sorted((root / "paper/figures").glob("*.json"))  # what the figures show (51)
    ints, decs = set(), []
    for f in files:
        text = f.read_text(encoding="utf-8", errors="replace")
        if f.suffix == ".json":
            text = json.dumps(json.loads(text))
        for tok in NUM.findall(text):
            d = norm(tok)
            if d is None:
                continue
            for v in (d, abs(d)):
                if places(v) == 0:
                    ints.add(v)
                decs.append(v)
    return ints, decs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("descriptor")
    ap.add_argument("root", help="repository root")
    ap.add_argument("--all", action="store_true", help="also list small integers and years")
    a = ap.parse_args()
    root = Path(a.root)
    ints, decs = source_values(root)
    by_places = {}
    for v in decs:
        for p in range(1, 7):
            if places(v) >= p:
                by_places.setdefault(p, set()).add(abs(v).quantize(Decimal(1).scaleb(-p), ROUND_HALF_UP))
    checked, missing = 0, []
    for i, line in strip_text(Path(a.descriptor).read_text(encoding="utf-8")):
        for m in NUM.finditer(line):
            d = norm(m.group())
            if d is None:
                continue
            p = places(d)
            if p == 0 and not a.all and (abs(d) <= 12 or 1990 <= d <= 2030):
                continue
            checked += 1
            if p == 0:
                ok = abs(d) in ints or d in ints
            else:
                ok = abs(d) in by_places.get(p, ())
            if not ok:
                missing.append((i, m.group(), line.strip()))
    print(f"{checked} numbers checked, {len(missing)} not found in the sources")
    for i, tok, line in missing:
        print(f"  line {i}: {tok:>10}  | {line[:110]}")


if __name__ == "__main__":
    main()
