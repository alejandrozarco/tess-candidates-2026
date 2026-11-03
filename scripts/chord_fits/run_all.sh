#!/bin/bash
# run_all.sh: every per-sector fit, the tables, the prediction check and the figures of sections 6.13-6.15.
# From the repository root: bash scripts/chord_fits/run_all.sh [--download]
set -e
PY=${PY:-python}
if [ "$1" = "--download" ]; then
  $PY scripts/chord_fits/download_lcs.py wasp167 104024556
  $PY scripts/chord_fits/download_lcs.py toi2954 464328419
  $PY scripts/chord_fits/download_lcs.py epic202092782 337079474
fi
f() { t=$1; p=$2; shift 2; $PY scripts/chord_fits/fit_sectors.py $t $p "$@"; }
f wasp167 spoc native bin10 bin30 pw12 ldlane ldclaret7000 hw0.25 kba
f wasp167 tspoc native ldlane
f wasp167 qlp native pw12
f toi2954 spoc native bin10 bin30 ldlane kba
f toi2954 tspoc native
f toi2954 qlp native ldlane kba
f epic202092782 spoc native bin10 bin30 ldclaret8000 ldlane kba
f epic202092782 tspoc native ldclaret8000
f epic202092782 qlp native ldclaret8000
$PY scripts/chord_fits/make_tables.py wasp167 toi2954 epic202092782
$PY scripts/chord_fits/check_predictions.py wasp167 toi2954 epic202092782
$PY scripts/chord_fits/make_figures_chord.py
