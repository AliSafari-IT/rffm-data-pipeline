#!/usr/bin/env bash
# project1 regression (local only; project1 is private real data and never committed).
#
# Rebuilds all derivable maps of project1 in Docker, from its base maps, and compares
# them with ArcView's grids: the 26 maps in ArcView/Ascii and, for the intermediate
# maps, the Spatial Analyst work grids in ArcView/Temp. A second check feeds each step
# ArcView's own inputs (regression/arcview_components.py). Writes report.md and
# report.json, numbers only, to the output folder (outside the repository by default).
#
#   scripts/regress-project1.sh [PROJECT1_DIR] [OUTPUT_DIR] [extra rffm-maps prepare args]
set -euo pipefail

repo="$(cd "$(dirname "$0")/.." && pwd)"
project="$(cd "${1:-$repo/../testbasins/project1}" && pwd)"
out="${2:-${XDG_CACHE_HOME:-$HOME/.cache}/rffm-data-pipeline/regression/project1}"
config="${REGRESSION_CONFIG:-project1.toml}"
image="${IMAGE:-rffm-data-pipeline:local}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
case "$out/" in "$repo"/*) echo "output must be outside the repository: $out" >&2; exit 2;; esac

docker build -q -f "$repo/docker/Dockerfile" -t "$image" "$repo" >/dev/null
run() {
  docker run --rm -u "$(id -u):$(id -g)" \
    -v "$project:/project1:ro" -v "$repo/regression:/regression:ro" -v "$out:/out" \
    "$@"
}

echo "== prepare ($config)"
rm -rf "$out/maps"
run "$image" prepare "/regression/$config" -o /out/maps

echo "== export ArcView intermediates"
run --entrypoint bash "$image" -c '
  set -e; mkdir -p /out/arcview_intermediate
  for pair in flowdir:grid1 flowacc:grid3 streamnet:grid4 streamorder:grid5 radius:grid7 \
              manning:grid21 velocity:grid27; do
    gdal_translate -q -of AAIGrid "/project1/ArcView/Temp/${pair#*:}" \
      "/out/arcview_intermediate/${pair%%:*}.asc"
  done
  rm -f /out/arcview_intermediate/*.prj /out/arcview_intermediate/*.aux.xml'

echo "== compare"
run "$image" compare /out/maps /project1/ArcView/Ascii \
  --title "project1 end to end: ArcView/Ascii maps" \
  --markdown /out/report_maps.md --json /out/report_maps.json >/dev/null
run "$image" compare /out/maps/intermediate /out/arcview_intermediate \
  --title "project1 end to end: intermediate maps (ArcView/Temp)" \
  --markdown /out/report_intermediate.md --json /out/report_intermediate.json >/dev/null

echo "== components"
run -w /regression --entrypoint python3 "$image" arcview_components.py /project1/ArcView \
  /out/report_components.md >/dev/null

{
  echo "## project1 regression"
  echo
  echo "Run $(date -u +%Y-%m-%dT%H:%MZ), config regression/$config, $(run --entrypoint qgis_process "$image" --version 2>/dev/null | head -1)."
  echo
  cat "$out/report_maps.md"; echo
  cat "$out/report_intermediate.md"; echo
  cat "$out/report_components.md"
} > "$out/report.md"
rm -rf "$out/arcview_intermediate"
echo "report: $out/report.md"
