#!/usr/bin/env bash
# build.sh: the whole rebuild in one command (CDB, Dec 8: "how can we implement this in our workflow automatically?"):
# every slide from its generator, then the layout check (white space above and below the content of each slide,
# rule breakers flagged), then the handout if svgbeamer is on the PATH. The computed figures (heterostrain_map.py,
# tunneling_maps.py, energetics_figure.py, suspended_maps.py) need their data and are rebuilt separately.
# Usage, from anywhere: tools/build.sh [svgbeamer versions, default: handout]
set -euo pipefail
cd "$(dirname "$0")/.."
for g in figures slides slides2 slides3 slides4 slides_backup; do
  python3 "tools/$g.py" > /dev/null
done
echo "slides rebuilt"
python3 tools/layout_check.py
if command -v svgbeamer > /dev/null; then
  svgbeamer "${@:-handout}"
else
  echo "svgbeamer is not on the PATH: the handout was not built"
fi
