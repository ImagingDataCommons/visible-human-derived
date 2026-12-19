#!/usr/bin/env bash
# Render docs/diagram/structure.html to docs/diagram/structure.png (2x), cropped to the figure.
# Needs Chrome or Chromium (set CHROME to its binary) and the repository's .venv (Pillow).
# The page loads the Inter font from Google Fonts.
set -euo pipefail
cd "$(dirname "$0")"
CHROME="${CHROME:-/Applications/Google Chrome.app/Contents/MacOS/Google Chrome}"
tmp="$(mktemp -d)"
"$CHROME" --headless=new --disable-gpu --hide-scrollbars --force-device-scale-factor=2 \
  --virtual-time-budget=20000 --window-size=1800,1600 \
  --screenshot="$tmp/full.png" "file://$PWD/structure.html" 2>/dev/null
../../.venv/bin/python -I - "$tmp/full.png" structure.png <<'EOF'
import sys
from PIL import Image, ImageChops
im = Image.open(sys.argv[1]).convert("RGB")
bbox = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
pad = 2 * 24
box = (0, 0, im.width, min(im.height, bbox[3] + pad))
im.crop(box).save(sys.argv[2], optimize=True)
print(sys.argv[2], im.crop(box).size)
EOF
rm -rf "$tmp"
