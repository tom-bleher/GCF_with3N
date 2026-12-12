#!/usr/bin/env bash
# Event input for ePIC's early-science light ions (arXiv:2608.05377, Table 2; 1.5 fb^-1 per nucleon each): electron
# scattering off SRC pairs in d at 9x130 and 3He at 9x166, Q2 > 3 GeV^2 and xB > 1.2. Inside eic-shell:
#
#   tools/build_eic.sh
#   tools/campaigns/early_science.sh WORKDIR OUTDIR GCF<major>.<minor>.<patch>    # or --dev instead of the tag, to test
#
# About 20k events of nearly equal weight per Q2 range, at least 7 times what that luminosity gives before acceptance.
# Change the table, and the release, rather than the files.
set -euo pipefail
[[ $# == 3 ]] || { sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 2; }
WORK=$1 OUT=$2 TAG=$3
TOOLS=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[[ $TAG == --dev ]] && TAG=(--dev) || TAG=(--tag "$TAG")
RUNS=()
#    beams ion Q2    seed
while read -r beams ion q2 seed; do
  run=$WORK/${ion}_${beams}_q2_${q2/:/_}
  "$TOOLS/run_eic_sim.sh" --stage hepmc --beams "$beams" --ion "$ion" --q2 "$q2" --attempts 5000000 --unweight 20000 \
    --seed "$seed" --out "$run"
  RUNS+=("$run")
done <<'TABLE'
9x130 d   3:5   101
9x130 d   5:12  102
9x130 d   12:25 103
9x166 He3 3:5   201
9x166 He3 5:12  202
9x166 He3 12:25 203
TABLE
"$TOOLS/campaign_files.py" "${RUNS[@]}" --out "$OUT" "${TAG[@]}"
