#!/usr/bin/env bash
# Run the offline analysis steps in order (downloads and WoRMS are separate: see README).
set -euo pipefail
CFG=${1:?usage: run_all.sh config/my_run.json [threads]}
THREADS=${2:-2}
DIR=$(cd "$(dirname "$0")" && pwd)
python "$DIR/scripts/03_extract_regions.py" "$CFG"
python "$DIR/scripts/04_pcr_genomes.py" "$CFG"
python "$DIR/scripts/05_scan_barcodes.py" "$CFG"
python "$DIR/scripts/06_offtarget.py" "$CFG"
python "$DIR/scripts/07_resolution.py" "$CFG" "$THREADS"
python "$DIR/scripts/08_summarise.py" "$CFG"
python "$DIR/scripts/09_figures.py" "$CFG"
