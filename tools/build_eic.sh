#!/usr/bin/env bash
# Build what the EIC chain needs with eic-shell's own compiler and ROOT, for running tools/run_eic_sim.sh
# entirely inside the container (no host ROOT or GENIE):
#
#   eic-shell
#   tools/build_eic.sh [JOBS]
#
# Builds genQE (the 2N generator the chain uses, without GENIE), the generator suite, tools/deexcite and
# tools/hadronize, into $GCF_EIC_BUILD (default build/eic) and tools/{deexcite,hadronize}/build. The GENIE
# generators (genQE_FSI, genQE_3N_FSI) are not built: the container has no GENIE, so those samples still need the
# host build of ./install.sh.
set -euo pipefail
GCF=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
: "${GCF_EIC_BUILD:=$GCF/build/eic}"
JOBS=${1:-$(( $(nproc) < 16 ? $(nproc) : 16 ))}
[[ -f /etc/jug_info ]] || { echo "build_eic: run this inside eic-shell" >&2; exit 2; }
cmake -S "$GCF/src" -B "$GCF_EIC_BUILD/suite"
cmake --build "$GCF_EIC_BUILD/suite" -j "$JOBS"
cmake -S "$GCF/src/programs/genQE_FSI" -B "$GCF_EIC_BUILD/genQE_FSI" -DUSE_FSI=OFF
cmake --build "$GCF_EIC_BUILD/genQE_FSI" -j "$JOBS" --target genQE
cmake -S "$GCF/tools/deexcite" -B "$GCF/tools/deexcite/build"
cmake --build "$GCF/tools/deexcite/build" -j "$JOBS"
cmake -S "$GCF/tools/hadronize" -B "$GCF/tools/hadronize/build"
cmake --build "$GCF/tools/hadronize/build" -j "$JOBS"
echo "build_eic: done; tools/run_eic_sim.sh now runs inside this container"
