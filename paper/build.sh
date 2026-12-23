#!/usr/bin/env bash
# Build the dataset descriptor from descriptor.md.
#
#   paper/build.sh            # PDF and HTML into paper/build/
#   paper/build.sh html       # HTML only (needs pandoc only)
#
# Needs pandoc >= 3.1.2. The PDF needs a PDF engine. It uses typst if it is installed (pandoc
# --pdf-engine=typst), otherwise tectonic, otherwise xelatex. The citation style is
# csl/nature-doi-url.csl, adapted from csl/nature.csl (CC BY-SA 3.0, from the Citation Style Language project):
# it ends every reference with its DOI, or with its URL and access date, and gives software its version and URL.
set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"
cd "$here"
mkdir -p build

command -v pandoc >/dev/null || { echo "pandoc not found (brew install pandoc)" >&2; exit 1; }

common=(
  descriptor.md
  --lua-filter=filters/include.lua
  --citeproc
  --bibliography=references.bib
  --csl=csl/nature-doi-url.csl
  --resource-path=.:figures:tables
  --fail-if-warnings
)

pandoc "${common[@]}" --standalone --embed-resources -o build/descriptor.html
echo "wrote build/descriptor.html"

[[ "${1:-}" == "html" ]] && exit 0

if command -v typst >/dev/null; then
  engine=typst
elif command -v tectonic >/dev/null; then
  engine=tectonic
elif command -v xelatex >/dev/null; then
  engine=xelatex
else
  echo "no PDF engine found (typst, tectonic or xelatex); HTML only" >&2
  exit 1
fi

pandoc "${common[@]}" --pdf-engine="$engine" -o build/descriptor.pdf
echo "wrote build/descriptor.pdf (engine: $engine)"
