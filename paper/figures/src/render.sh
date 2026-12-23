#!/usr/bin/env bash
# Render paper/figures/src/fig1_structure.html to paper/figures/fig1_structure.png (3x), cropped to the figure.
# Needs Chrome or Chromium (set CHROME to its binary) and the repository's .venv (Pillow).
# The page loads the Inter font from Google Fonts. Same method as docs/diagram/render.sh.
set -euo pipefail
cd "$(dirname "$0")"
CHROME="${CHROME:-/Applications/Google Chrome.app/Contents/MacOS/Google Chrome}"
tmp="$(mktemp -d)"
"$CHROME" --headless=new --disable-gpu --hide-scrollbars --force-device-scale-factor=3 \
  --virtual-time-budget=20000 --window-size=1000,900 \
  --screenshot="$tmp/full.png" "file://$PWD/fig1_structure.html" 2>/dev/null
../../../.venv/bin/python -I - "$tmp/full.png" ../fig1_structure.png <<'EOF'
import sys
from PIL import Image, ImageChops
im = Image.open(sys.argv[1]).convert("RGB")
bbox = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
pad = 3 * 10
box = (0, 0, im.width, min(im.height, bbox[3] + pad))
im.crop(box).save(sys.argv[2], optimize=True)
print(sys.argv[2], im.crop(box).size)
EOF
rm -rf "$tmp"
