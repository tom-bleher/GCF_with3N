#!/usr/bin/env bash
# Run genQE quasielastic SRC events through the ePIC chain:
#   genQE (rest frame, on the host) -> tools/gcf2hepmc.py (collider frame)
#   -> abconv (crossing angle, beam effects) -> npsim -> eicrecon   (inside eic-shell)
#
# Usage:
#   tools/run_eic_sim.sh --beams 5x41 --ion C12 --attempts 1500000 --out DIR [options]
#
# Start it on the host, or inside eic-shell after tools/build_eic.sh: then the generator runs in the
# container too and nothing is needed on the host, but the GENIE generators (genQE_FSI, genQE_3N_FSI) and
# --deexcite beagle are host only.
#
# Options:
#   --beams 5x41|10x110|9x130|9x166
#                         electron GeV x ion GeV/c per nucleon (required). 9x130 (e+d) and 9x166 (e+3He) are the
#                         light-ion settings of ePIC's early-science programme (arXiv:2608.05377, Table 2)
#   --ion C12|d|He4|He3   target (required). Its Z/A must be that of the lattice: 1/2 (C12, d, He4) at 5x41, 10x110
#                         and 9x130, 2/3 (He3) at 9x166
#   --attempts N          genQE attempts; about 13% pass the paper cuts (required)
#   --out DIR             run directory, created; must not exist unless --stage is given (required)
#   --q2 MIN:MAX          Q2 sampling range in GeV^2 (default 3:25). Production can be split into
#                         disjoint Q2 slices, each its own run with its own seed and attempts; a
#                         slice's events normalize by its own attempts, and slices add.
#   --seed S              genQE seed (default 1); npsim chunk i uses S*100000 + i + 1
#   --max-events N        convert at most N events (smoke tests)
#   --unweight N          simulate about N events of nearly equal weight instead of every event that passes the
#                         cuts (gcf2hepmc.py --unweight). Generation is cheap next to npsim: use many attempts
#   --b0-full-field       keep the B0 dipole at its design 1.18 T, for B0 tracker studies. The light-ion lattices
#                         scale every magnet down (0.35 T at 5x41, 0.95 T at 10x110) for lack of real ion lattices,
#                         but the B0 is meant to stay fixed at all energies (EIC CDR; eic/epic#508). Uses the 41 and
#                         100 GeV proton lattices, whose other magnets are wrong for ions: no RP, OMD or ZDC results.
#                         Not needed at 9x130 and 9x166, whose lattices have the B0 at 1.18 T already
#   --chunk-size N        events per npsim/eicrecon job (default 500)
#   --jobs N              parallel npsim jobs (default 64; up to ~2.5 GB each single-threaded)
#   --sim-threads N       Geant4 threads per npsim job (default 1). Many jobs of a few threads use the
#                         machine best: 32 jobs x 8 threads ran 1.3x the events/s of 70 single-threaded
#                         jobs at about half the memory (~2.9 GB per job), with the same physics (#194);
#                         a single job with 32 threads is far less efficient
#   --reco-jobs N         parallel eicrecon jobs (default 40; up to ~3.1 GB each with one thread). Queue
#                         runs one after another: two at these defaults need more memory than the machine has
#   --reco-threads N      eicrecon threads per job (default 1)
#   --generator G         genQE (default; SRC pairs, no FSI) or genQE_FSI (GENIE FSI; with
#                         --gen-args "-n" no FSI, with "-F 0.25" single-nucleon mean field),
#                         genDIS (DIS off an SRC pair, CT18NN PDFs; use --no-cuts), genElectro (J/psi
#                         electroproduction off an SRC pair, remnant in its ground state; use --no-cuts, and see
#                         --nu), or genQE_3N_FSI
#                         (3N SRC; --attempts is then the number of accepted events; "-n" for no FSI)
#   --gen-args "ARGS"     extra generator flags. E* sampling (-M) is added for A > 4 SRC runs (4He runs
#                         at E* = 0; Pybus et al. 2020, doi:10.1016/j.physletb.2020.135429, varied the
#                         4He A-2 E* over 0-10 MeV as a systematic)
#   --deexcite [geant4|beagle]
#                         de-excite the A-2 remnant (evaporation nucleons, light fragments, photons) before
#                         the afterburner (genQE and genDIS, whose output carries the remnant; genQE_FSI with
#                         geant4 only: its residual nucleus after GENIE's cascade comes with E* as a HepMC
#                         attribute, #210, and BeAGLE's GCF interface needs the 2N event layout):
#                         geant4 (default) uses tools/deexcite, built inside eic-shell with
#                         cmake -S tools/deexcite -B tools/deexcite/build && cmake --build tools/deexcite/build;
#                         beagle uses tools/beagle_deexcite.py, BeAGLE with FLUKA as PRC 105, 034001 did
#                         (needs BeAGLE built against FLUKA 4; see BEAGLESYS, FLUPRO, LHAPATH below)
#   --hadronize           genDIS: hadronize the struck nucleon with Pythia 8 string fragmentation (tools/hadronize, built
#                         by tools/build_eic.sh or inside eic-shell with cmake -S tools/hadronize -B
#                         tools/hadronize/build && cmake --build tools/hadronize/build). Without it the event has the
#                         electron, the recoil and the remnant only. Not with --deexcite beagle
#   --nu MIN:MAX          genElectro: photon energy in the target rest frame [GeV], default 6:40. The threshold off a
#                         nucleon at rest is 8.2. Its weights are very uneven: 100k attempts are worth about 30
#                         events, so use millions of attempts with --unweight
#   --jpsi-decay ee|mumu|ll
#                         genElectro: lepton pair of the J/psi (default ll, both); the branching ratio is in the weight
#   --genie-compound on|off
#                         GENIE hN compound-nucleus / pre-equilibrium fate for genQE_FSI and genQE_3N_FSI
#                         (default off: GENIE R-3_08_00 withdrew it as experimental, #156). Applied as a copy of
#                         the hN override in OUT/genie_xml placed first on GXMLPATH, so the repository default
#                         (which the CLAS paper production uses) is untouched; recorded in run.json
#   --no-beam-nucleon     do not add the nucleon beam particle after abconv (tools/add_beam_nucleon.py, #158): the
#                         struck nucleon's species, with the nucleus momentum / A.
#                         With it EICrecon's beam-dependent outputs (InclusiveKinematics*, HadronicFinalState) are
#                         filled; the Roman Pot / OMD matrix reconstruction is not valid for ion beams either way
#   --no-cuts             convert all events instead of Q2 > 3, xB > 1.2
#   --compress N          ROOT compression of sim/reco output (default 505 = ZSTD level 5, about a
#                         third smaller than npsim/EICrecon's ZLIB 1; 0 keeps their output as is)
#   --stage all|hepmc|gen|sim|reco|resume|record
#                         run one stage only (default all). hepmc is everything before npsim, in a new directory: it
#                         ends with ab.hepmc, for tools/campaign_files.py. resume finishes an interrupted run: it
#                         keeps the split chunks and runs npsim and eicrecon only for the chunks
#                         that have not succeeded yet. record rewrites run.json.
#
# Environment:
#   EPIC_INSTALL      epic install prefix (required on the host), e.g. ~/eic/dev/epic_craterlake_5x41/install.
#                     Inside eic-shell the default is the container's nightly, /opt/detector/epic-main
#   EICRECON_INSTALL  EICrecon install prefix (required for reco on the host); /opt/local is the container's,
#                     and the default inside it
#   EIC_SHELL         eic-shell launcher (default ~/eic/eic-shell); not used inside eic-shell
#   GCF_EIC_BUILD     where tools/build_eic.sh built the generators (default build/eic); used inside eic-shell
#   BEAGLESYS, FLUPRO, LHAPATH
#                     BeAGLE checkout, FLUKA 4 installation and LHAPDF 5 PDF sets for --deexcite beagle
#                     (defaults ~/src/BeAGLE, ~/src/beagle-deps/fluka, ~/src/beagle-deps/lhapdf5/share/lhapdf/PDFsets)
#   FIELDMAPS         directory linked as ./fieldmaps in every job (default ~/eic/fieldmaps; inside eic-shell the
#                     geometry's own, if that does not exist)
#   EPIC_CONFIG       detector config (default epic_craterlake_5x41, _10x110_H2, _9x130_H2 or _9x166_He3)
#   FIELD             beamline field file swapped into the config (default fields/beamline_5x41_He4.xml for
#                     5x41; none for the others, whose configs already have the field of their Z/A).
#                     --b0-full-field sets it
#   AB_PRESET         abconv preset (default ip6_hidiv_41x5 / ip6_eAu_110x10 / ip6_eD_130x9 / ip6_eHe3_166x9).
#                     The 9 GeV presets are the afterburner's own for these beams. It has no light-ion preset at
#                     5x41 and 10x110, so C12, d and He4 borrow one there, an approximation: 25 mrad crossing angle
#                     plus 0.1 mrad vertical, that preset's ion divergence and bunch length, no
#                     momentum spread. At 5x41 the stand-in is the 41 GeV proton beam (7.5 cm bunch,
#                     vertex z spread about 38 mm rms): ip6_eAu_41x5's 11.6 cm is the Au (and Pb)
#                     value at 41 GeV/u and the longest of any preset, where p, d, 3He, Cu, Ru and Au
#                     at 100-166 GeV/u all use 6-7.5 cm; with it, 17% of 5x41 Q2 12-25 events lose the
#                     electron track (vertex z < -100 mm misses the vertex and Si barrel layers, #190).
#                     PRC 105, 034001 (doi:10.1103/PhysRevC.105.034001) applied only the crossing
#                     angle and parametrized smearing. Names are case sensitive (abconv's help
#                     lists ip6_eau_41x5, which it rejects); ab.hepmc's beam metadata (ion_beam_pdg 11,
#                     ion_beam_energy 18) is wrong, and run.json records the preset used.
#
# The run directory gets gen.root, gen.hepmc3 (+ .json), ab.hepmc, geometry.xml, chunk_*.hepmc,
# sim_*.edm4hep.root, reco_*.edm4eic.root, per-job logs and exit codes, and run.json with the
# software versions, geometry, seeds and counts. abconv runs once over the whole sample: per-chunk runs
# would repeat the same beam smearing. It gets --seed S where it has that option (afterburner after
# 0.2.1); older versions have a fixed random sequence, so there Q2 slices share their beam smearing
# event by event. run.json records which (abconv_seed).
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
GCF=$(cd "$HERE/.." && pwd)

BEAMS="" ION="" ATTEMPTS="" OUT="" Q2="3:25" SEED=1 MAXEV="" CHUNK=500 JOBS=64 STHREADS=1 RJOBS=40 RTHREADS=1 CUTS="--paper-cuts" STAGE=all GEN=genQE GEN_ARGS="" COMPRESS=505 DEEX=0 HAD=0 NU=6:40 JPSI=ll GCOMP=off BEAM_NUCLEON=1 UNWEIGHT="" B0_FULL=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --beams) BEAMS=$2; shift 2 ;;
    --ion) ION=$2; shift 2 ;;
    --attempts) ATTEMPTS=$2; shift 2 ;;
    --out) OUT=$2; shift 2 ;;
    --q2) Q2=$2; shift 2 ;;
    --seed) SEED=$2; shift 2 ;;
    --max-events) MAXEV=$2; shift 2 ;;
    --unweight) UNWEIGHT=$2; shift 2 ;;
    --b0-full-field) B0_FULL=1; shift ;;
    --chunk-size) CHUNK=$2; shift 2 ;;
    --jobs) JOBS=$2; shift 2 ;;
    --sim-threads) STHREADS=$2; shift 2 ;;
    --reco-jobs) RJOBS=$2; shift 2 ;;
    --reco-threads) RTHREADS=$2; shift 2 ;;
    --no-cuts) CUTS=""; shift ;;
    --generator) GEN=$2; shift 2 ;;
    --gen-args) GEN_ARGS=$2; shift 2 ;;
    --compress) COMPRESS=$2; shift 2 ;;
    --deexcite) DEEX=geant4
                if [[ ${2:-} == geant4 || ${2:-} == beagle ]]; then DEEX=$2; shift; fi
                shift ;;
    --hadronize) HAD=1; shift ;;
    --nu) NU=$2; shift 2 ;;
    --jpsi-decay) JPSI=$2; shift 2 ;;
    --stage) STAGE=$2; shift 2 ;;
    --genie-compound) GCOMP=$2; shift 2 ;;
    --no-beam-nucleon) BEAM_NUCLEON=0; shift ;;
    -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 0 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
die() { echo "run_eic_sim: $*" >&2; exit 2; }
[[ $GCOMP == on || $GCOMP == off ]] || die "--genie-compound must be on or off"
[[ -n $BEAMS && -n $ION && -n $OUT ]] || die "--beams, --ion and --out are required (see --help)"
[[ $STAGE == all || $STAGE == hepmc || $STAGE == gen ]] && [[ -z $ATTEMPTS ]] && die "--attempts is required"
[[ $Q2 =~ ^[0-9.]+:[0-9.]+$ ]] && awk -F: '{exit !($1 >= 0 && $2 > $1)}' <<< "$Q2" || die "--q2 must be MIN:MAX with 0 <= MIN < MAX"
case "$ION" in C12) Z=6 N=6 ;; d) Z=1 N=1 ;; He4) Z=2 N=2 ;; He3) Z=2 N=1 ;; *) die "--ion must be C12, d, He4 or He3" ;; esac
[[ $BEAMS == 9x166 && $ION != He3 ]] && die "--beams 9x166 is the 3He lattice (Z/A = 2/3): use --ion He3"
[[ $BEAMS != 9x166 && $ION == He3 ]] && die "--ion He3 (Z/A = 2/3) needs its own lattice: use --beams 9x166"
if [[ $B0_FULL == 1 ]]; then
  [[ $BEAMS == 9x* ]] && die "--b0-full-field: the $BEAMS lattice already has the B0 dipole at full field"
  [[ -z ${FIELD:-} ]] || die "--b0-full-field and FIELD=$FIELD both choose the lattice"
  case "$BEAMS" in 5x41) FIELD=fields/beamline_5x41.xml ;; 10x110) FIELD=fields/beamline_10x100.xml ;; esac
fi
case "$BEAMS" in
  5x41)   : "${EPIC_CONFIG:=epic_craterlake_5x41}" "${FIELD=fields/beamline_5x41_He4.xml}" "${AB_PRESET:=ip6_hidiv_41x5}" ;;
  10x110) : "${EPIC_CONFIG:=epic_craterlake_10x110_H2}" "${FIELD=}" "${AB_PRESET:=ip6_eAu_110x10}" ;;
  9x130)  : "${EPIC_CONFIG:=epic_craterlake_9x130_H2}" "${FIELD=}" "${AB_PRESET:=ip6_eD_130x9}" ;;
  9x166)  : "${EPIC_CONFIG:=epic_craterlake_9x166_He3}" "${FIELD=}" "${AB_PRESET:=ip6_eHe3_166x9}" ;;
  *) die "--beams must be 5x41, 10x110, 9x130 or 9x166" ;;
esac
GENQE_DIR=$GCF/src/programs/genQE_FSI/build SUITE_DIR=$GCF/build/programs   # host builds (install.sh)
if [[ -f /etc/jug_info ]]; then  # started inside eic-shell
  IN_CONTAINER=1 EIC_SHELL=""
  : "${GCF_EIC_BUILD:=$GCF/build/eic}" "${EPIC_INSTALL:=/opt/detector/epic-main}" "${EICRECON_INSTALL:=/opt/local}"
  GENQE_DIR=$GCF_EIC_BUILD/genQE_FSI SUITE_DIR=$GCF_EIC_BUILD/suite/programs
  [[ $GEN != genQE_FSI && $GEN != genQE_3N_FSI ]] || die "$GEN needs GENIE, which the container does not have: start this on the host"
  [[ $DEEX != beagle ]] || die "--deexcite beagle: start this on the host"
  [[ ! ( $STAGE == all || $STAGE == hepmc || $STAGE == gen ) || -x $GENQE_DIR/genQE ]] || die "no $GENQE_DIR/genQE: run tools/build_eic.sh first"
  if [[ -z ${FIELDMAPS:-} && ! -d $HOME/eic/fieldmaps ]]; then FIELDMAPS=$EPIC_INSTALL/share/epic/fieldmaps; fi
else
  IN_CONTAINER=0
  : "${EIC_SHELL:=$HOME/eic/eic-shell}"
fi
: "${FIELDMAPS:=$HOME/eic/fieldmaps}"
[[ -n ${EPIC_INSTALL:-} ]] || die "set EPIC_INSTALL to an epic install prefix"
if [[ ! -f $EPIC_INSTALL/bin/thisepic.sh ]]; then
  # container-only installs (e.g. /opt/detector/epic-main) are checked inside eic-shell
  [[ $EPIC_INSTALL == /opt/* ]] || die "EPIC_INSTALL=$EPIC_INSTALL has no bin/thisepic.sh"
  echo "run_eic_sim: $EPIC_INSTALL is not visible on the host; assuming it exists in the container" >&2
fi
[[ $IN_CONTAINER == 1 || -x $EIC_SHELL ]] || die "EIC_SHELL=$EIC_SHELL is not executable"
[[ -d $FIELDMAPS ]] || die "FIELDMAPS=$FIELDMAPS is not a directory"
if [[ $STAGE == all || $STAGE == reco || $STAGE == resume ]]; then
  [[ -n ${EICRECON_INSTALL:-} ]] || die "set EICRECON_INSTALL"
  if [[ ! -f $EICRECON_INSTALL/bin/eicrecon-this.sh ]]; then
    # the container's own (/opt/local) is checked inside eic-shell, like a container-only epic
    [[ $EICRECON_INSTALL == /opt/* ]] || die "EICRECON_INSTALL=$EICRECON_INSTALL has no bin/eicrecon-this.sh"
    echo "run_eic_sim: $EICRECON_INSTALL is not visible on the host; assuming it exists in the container" >&2
  fi
fi
DEEX_BIN=$GCF/tools/deexcite/build/deexcite
: "${BEAGLESYS:=$HOME/src/BeAGLE}" "${FLUPRO:=$HOME/src/beagle-deps/fluka}" "${LHAPATH:=$HOME/src/beagle-deps/lhapdf5/share/lhapdf/PDFsets}"
if [[ $DEEX != 0 ]]; then
  [[ $GEN == genQE || $GEN == genDIS || ( $GEN == genQE_FSI && $DEEX == geant4 ) ]] \
    || die "--deexcite needs an excited remnant in the event: genQE or genDIS, or genQE_FSI with geant4"
  if [[ $DEEX == geant4 ]]; then
    [[ -x $DEEX_BIN ]] || die "--deexcite: build tools/deexcite inside eic-shell first (see --help)"
  else
    DEEX_BIN=$GCF/tools/beagle_deexcite.py
    [[ -x $BEAGLESYS/BeAGLE ]] || die "--deexcite beagle: no BeAGLE executable in BEAGLESYS=$BEAGLESYS"
    [[ -f $FLUPRO/data/nuclear.bin ]] || die "--deexcite beagle: no FLUKA data in FLUPRO=$FLUPRO"
    [[ -f $LHAPATH/cteq6ll.LHpdf ]] || die "--deexcite beagle: no LHAPDF 5 sets in LHAPATH=$LHAPATH"
  fi
fi
HAD_BIN=$GCF/tools/hadronize/build/hadronize
if [[ $HAD == 1 ]]; then
  [[ $GEN == genDIS ]] || die "--hadronize is for --generator genDIS: the other generators have no struck system to hadronize"
  [[ $DEEX != beagle ]] || die "--hadronize works with --deexcite geant4, not with beagle"
  [[ -x $HAD_BIN ]] || die "--hadronize: build tools/hadronize inside eic-shell first (see --help)"
fi
if [[ $STAGE == all || $STAGE == hepmc ]]; then
  [[ -e $OUT ]] && die "$OUT exists; use a new directory or --stage to continue a run"
  mkdir -p "$OUT"
else
  [[ -d $OUT ]] || die "$OUT does not exist"
fi
OUT=$(cd "$OUT" && pwd)
cd "$OUT"
log() { echo "[$(date +%T)] $*" | tee -a run.log; }

# ---------------------------------------------------------------- generation (host)
if [[ $STAGE == all || $STAGE == hepmc || $STAGE == gen ]]; then
  if [[ $IN_CONTAINER == 0 ]]; then
    set +u  # thisroot.sh reads unset variables
    # shellcheck disable=SC1091
    source "$GCF/setup_env.sh" > /dev/null
    set -u
  fi
  E_IRF=$("$GCF/tools/gcf2hepmc.py" --beams "$BEAMS" --ion "$ION" --print-ebeam-irf)
  printf 'QSq %s %s\n' "${Q2%%:*}" "${Q2##*:}" > ps.txt
  case "$GEN" in
    genQE|genQE_FSI|genDIS|genQE_3N_FSI) ;;
    genElectro) printf 'nu %s %s\n' "${NU%%:*}" "${NU##*:}" >> ps.txt ;;
    *) die "--generator must be genQE, genQE_FSI, genDIS, genElectro or genQE_3N_FSI" ;;
  esac
  # E* of the A-2 remnant (-M) only exists for an SRC pair in a nucleus with A > 4: for the
  # deuteron it would give the empty remnant a mass, and for 4He it would turn the A-2 = 2 pn
  # remnant into a deuteron with mass m_d + E* (about 17 MeV), which does not exist; pp and nn are
  # unbound either way. E* = 0 is the edge of the 0-10 MeV band Pybus et al. 2020 (4He(e,e'pN) with
  # GCF, arXiv:2003.02318, doi:10.1016/j.physletb.2020.135429) used as a systematic for the 4He
  # A-2 system, which gcfNucleus mirrors with Estar_max = 0.010 under -r; that band is not applied
  # here. The mean field (-F) has no pair, and genQE_3N_FSI and genElectro have no -M.
  ESTAR="-M"; { (( Z + N <= 4 )) || [[ $GEN == genQE_3N_FSI || $GEN == genElectro || " $GEN_ARGS " == *" -F "* ]]; } && ESTAR=""
  if [[ $GEN == genQE_FSI || $GEN == genQE_3N_FSI ]]; then
    F=$GCF/src/programs/genQE_FSI
    # the hN compound-nucleus fate (#156) set explicitly in a run-local copy of the override, first on GXMLPATH
    mkdir -p genie_xml
    val=$([[ $GCOMP == on ]] && echo true || echo false)
    sed -E "s|(name=\"INUKE-DoCompoundNucleus\">)[[:space:]]*(true\|false)[[:space:]]*<|\1 $val <|" \
      "$F/config/genie_override/HNIntranuke2018.xml" > genie_xml/HNIntranuke2018.xml
    grep -q "INUKE-DoCompoundNucleus\"> $val <" genie_xml/HNIntranuke2018.xml || die "could not set INUKE-DoCompoundNucleus in genie_xml"
    echo "compound_nucleus=$GCOMP" > genie_override.txt
    export GXMLPATH="$OUT/genie_xml:$F/config/genie_override:$GENIE/config/G18_10a:$GENIE/config" GMSGCONF="$F/config/quiet_messenger.xml"
  fi
  CONV_ARGS=()
  case "$GEN" in
    genQE|genQE_FSI)
      CMD=("$GENQE_DIR/$GEN" "$Z" "$N" "$E_IRF" gen.root "$ATTEMPTS" -P ps.txt $ESTAR -S "$SEED") ;;
    genDIS)
      CMD=("$SUITE_DIR/genDIS/genDIS" "$Z" "$N" "$E_IRF" "$GCF/src/libraries/cross_sections/CTEQ/ct18nn.00.pds"
           gen.root "$ATTEMPTS" -P ps.txt $ESTAR -S "$SEED")
      [[ $HAD == 0 ]] || CONV_ARGS+=(--struck-system) ;;
    genElectro)
      CMD=("$SUITE_DIR/genElectro/genElectro" "$Z" "$N" "$E_IRF" gen.root "$ATTEMPTS" -P ps.txt -S "$SEED")
      CONV_ARGS+=(--jpsi-decay "$JPSI") ;;
    genQE_3N_FSI)
      # the rest-frame electron scatters by a fraction of a degree; the window scales as 1/E_IRF
      # (0.1-1.5 deg at 5x41 and 0.02-0.28 deg at 10x110 cover the Q2 = 3-25 GeV^2 phase space)
      TW=$(awk -v e="$E_IRF" 'BEGIN { printf "%.4f:%.4f", 0.1 * 440.33 / e, 1.5 * 440.33 / e }')
      CMD=("$GCF/src/programs/genQE_3N/build/genQE_3N_FSI" "$E_IRF" 1 gen.root "$ATTEMPTS" -A $((Z + N)) -Z "$Z"
           -q "$Q2" -t "$TW" -S "$SEED")
      CONV_ARGS=(--ebeam-irf "$E_IRF") ;;   # the 3N tree does not store q
  esac
  # shellcheck disable=SC2086
  log "${CMD[*]} $GEN_ARGS"
  # shellcheck disable=SC2086
  "${CMD[@]}" $GEN_ARGS > generator.log 2>&1 || die "$GEN failed (see generator.log)"
  printf '%s\n' "${CMD[*]:1} $GEN_ARGS" | sed "s#$GCF/##g" > generator.txt
  printf '%s\n' "$GEN $ESTAR $GEN_ARGS" > generator_short.txt
  # shellcheck disable=SC2086
  "$GCF/tools/gcf2hepmc.py" gen.root gen.hepmc3 --beams "$BEAMS" --ion "$ION" --generator "$(tr -s ' ' < generator_short.txt | sed 's/ $//')" $CUTS "${CONV_ARGS[@]}" ${UNWEIGHT:+--unweight $UNWEIGHT} ${MAXEV:+-n $MAXEV} | tee -a run.log
  # the vendored GENIE tree is rebuilt in place, so judge cleanliness on everything else
  { git -C "$GCF" rev-parse HEAD
    echo "modified_outside_genie=$(git -C "$GCF" status --porcelain -- . ':!src/programs/genQE_FSI/Generator-R-3_06_02' | wc -l)"
  } > gcf_version.txt
fi

# ---------------------------------------------------------------- simulation and reconstruction (eic-shell)
case $STAGE in all|hepmc|gen|sim|reco|resume|record) ;; *) die "--stage must be all, hepmc, gen, sim, reco, resume or record" ;; esac
if [[ $STAGE != gen && $STAGE != record ]]; then
  cat > container_stage.sh <<EOF
#!/bin/bash
# generated by run_eic_sim.sh; runs inside eic-shell
set -uo pipefail
OUT="$OUT"
cd "\$OUT"
STAGE=$STAGE CHUNK=$CHUNK JOBS=$JOBS STHREADS=$STHREADS RJOBS=$RJOBS RTHREADS=$RTHREADS COMPRESS=$COMPRESS SEED=$SEED FIELDMAPS="$FIELDMAPS"
EPIC_INSTALL="$EPIC_INSTALL" EPIC_CONFIG="$EPIC_CONFIG" FIELD="$FIELD" AB_PRESET="$AB_PRESET"
EICRECON_INSTALL="${EICRECON_INSTALL:-}" DEEX=$DEEX DEEX_BIN="$DEEX_BIN" HAD=$HAD HAD_BIN="$HAD_BIN" BEAM_NUCLEON=$BEAM_NUCLEON GCF="$GCF"
export BEAGLESYS="$BEAGLESYS" FLUPRO="$FLUPRO" LHAPATH="$LHAPATH"
EOF
  cat >> container_stage.sh <<'EOF'
log() { echo "[$(date +%T)] $*" | tee -a run.log; }
[[ -f $EPIC_INSTALL/bin/thisepic.sh ]] || { log "no $EPIC_INSTALL/bin/thisepic.sh in the container"; exit 3; }
source "$EPIC_INSTALL/bin/thisepic.sh" "$EPIC_CONFIG"
[[ $(readlink -f "$DETECTOR_PATH") == $(readlink -f "$EPIC_INSTALL/share/epic") ]] || { log "DETECTOR_PATH mismatch: $DETECTOR_PATH"; exit 3; }

# run step $1 for every chunk, at most JOBS at a time, one work dir per chunk (the FileLoader
# writes calibrations/ into the cwd, and eicrecon reads the material map from there)
for_chunks() {
  local step=$1 max=$2
  for f in chunk_*.hepmc; do
    local i=${f//[!0-9]/}
    [[ $STAGE == resume && $(cat "exit_${step}_$i" 2>/dev/null) == 0 ]] && continue
    mkdir -p "work_$i"; ln -sfn "$FIELDMAPS" "work_$i/fieldmaps"
    while [ "$(jobs -rp | wc -l)" -ge "$max" ]; do wait -n || true; done
    { if (cd "work_$i" && "$step" "$i"); then echo 0; else echo 1; fi > "exit_${step}_$i"; } &
  done
  wait
  local n fail; n=$(ls exit_"${step}"_* 2>/dev/null | wc -l); fail=$(grep -LxF 0 exit_"${step}"_* 2>/dev/null | wc -l)
  log "$step: $n chunks, $fail failed"
  [ "$fail" -eq 0 ]
}
# Jobs write to local scratch and copy one recompressed file to the run directory (fewer, smaller
# writes to the shared disk). hadd -f<algo*100+level> rewrites every tree with the new compression.
LOCAL=$(mktemp -d "${TMPDIR:-/tmp}/run_eic_sim.XXXXXX")
trap 'rm -rf "$LOCAL"' EXIT
land() { # local_file final_path
  if [[ $COMPRESS != 0 ]]; then
    hadd -f"$COMPRESS" "$1.z" "$1" > "$1.hadd.log" 2>&1 || { cat "$1.hadd.log"; return 1; }
    mv -f "$1.z" "$2" && rm -f "$1" "$1.hadd.log"
  else
    mv -f "$1" "$2"
  fi
}
sim() {
  local out=$LOCAL/sim_$1.edm4hep.root
  # the chunk's exact event count: with -1, multithreaded npsim reads past the end of the input
  # and crashes, losing the events in flight (#194)
  local n; n=$(grep -c '^E ' "../chunk_$1.hepmc")
  npsim --compactFile ../geometry.xml --inputFiles "../chunk_$1.hepmc" --outputFile "$out" \
    --numberOfEvents "$n" --numberOfThreads "$STHREADS" --random.seed $((SEED * 100000 + 10#$1 + 1)) \
    > "../npsim_$1.log" 2>&1 &&
  land "$out" "../sim_$1.edm4hep.root"
}
RECO_FLAGS=(
  -PRPOTS:ForwardRomanPotStaticRecParticles:requireBeamProton=false
  -PRPOTS:ForwardRomanPotStaticRecParticles:requireMatchingMatrix=false
  -PRPOTS:ForwardRomanPotRecParticles:requireBeamProton=false
  -PFOFFMTRK:ForwardOffMRecParticles:requireBeamProton=false
  -PFOFFMTRK:ForwardOffMRecParticles:requireMatchingMatrix=false
  # match barrel ScFi and imaging clusters by eta/phi only: at the backward barrel end the imaging
  # layers see about a third of the shower, so the stock 50% energy check drops the ScFi cluster and
  # the electron has no cluster (5x41 Q2 3-5: 96 -> 201 of 300 identified; eic/EICrecon#2995, #190)
  -PBEMC:EcalBarrelClustersWithoutShapes:energyRelTolerance=-1
  # ZDC HCal imaging clusters: the stock thresholds (25 MeV seed, 50 MeV and 10 hits per cluster) are tuned for
  # ~100 GeV neutrons and drop most 20-60 GeV (5x41) recoil-neutron showers (ZDC neutral found for 20-72%);
  # these give 99-100% at 20-130 GeV with no fake neutrals in beam-gas-mixed events (#212)
  -PZDC:HcalFarForwardZDCImagingProtoClusters:minClusterCenterEdep=0.005
  -PZDC:HcalFarForwardZDCImagingProtoClusters:minClusterEdep=0.010
  -PZDC:HcalFarForwardZDCImagingProtoClusters:minClusterNhits=3
)
reco() {
  local out=$LOCAL/reco_$1.edm4eic.root
  eicrecon "../sim_$1.edm4hep.root" -Pnthreads="$RTHREADS" -Pdd4hep:xml_files=../geometry.xml "${RECO_FLAGS[@]}" \
    -Ppodio:output_file="$out" > "../eicrecon_$1.log" 2>&1 &&
  land "$out" "../reco_$1.edm4eic.root"
}

if [[ $STAGE == all || $STAGE == hepmc || $STAGE == sim ]]; then
  cp "$DETECTOR_PATH/$EPIC_CONFIG.xml" geometry.xml
  if [[ -n $FIELD ]]; then
    n=$(grep -c 'fields/beamline_[^"]*\.xml' geometry.xml)
    [[ $n == 1 ]] || { log "expected one beamline field include in $EPIC_CONFIG.xml, found $n"; exit 3; }
    sed -i -E "s#fields/beamline_[^\"]+\.xml#$FIELD#" geometry.xml
  fi
  log "geometry: $EPIC_CONFIG with $(grep -o 'fields/beamline_[^"]*\.xml' geometry.xml)"
  AB_IN=gen.hepmc3
  if [[ $HAD == 1 ]]; then  # the hadrons follow all other particles; de-excitation products come after them
    "$HAD_BIN" gen.hepmc3 gen_had.hepmc3 --seed "$SEED" > hadronize.log 2>&1 || { log "hadronize failed (hadronize.log)"; exit 4; }
    log "$(grep '^hadronize:' hadronize.log)"
    AB_IN=gen_had.hepmc3
  fi
  if [[ $DEEX != 0 ]]; then
    # de-excitation of the A-2 remnant (Geant4 or BeAGLE); its products follow all other particles,
    # so the analysis's role order (e', lead, recoil) is unchanged
    DEEX_ARGS=(); [[ $DEEX == beagle ]] && DEEX_ARGS=(--jobs $(( JOBS < 16 ? JOBS : 16 )))
    "$DEEX_BIN" "$AB_IN" gen_deex.hepmc3 --seed "$SEED" "${DEEX_ARGS[@]}" > deexcite.log 2>&1 || { log "deexcite ($DEEX) failed (deexcite.log)"; exit 4; }
    log "$(grep '^deexcite:' deexcite.log)"
    AB_IN=gen_deex.hepmc3
  fi
  AB_SEED=()  # versions without --seed have a fixed random sequence; later ones draw a seed unless given one
  if abconv --help 2>&1 | grep -q -- '--seed'; then AB_SEED=(--seed "$SEED"); echo "$SEED" > abconv_seed.txt; else echo fixed > abconv_seed.txt; fi
  abconv -p "$AB_PRESET" -f hepmc3 --plot-off "${AB_SEED[@]}" -o ab "$AB_IN" > abconv.log 2>&1 || { log "abconv failed"; exit 4; }
  log "abconv $AB_PRESET: $(grep -c '^E ' ab.hepmc) events"
  if [[ $BEAM_NUCLEON == 1 ]]; then  # the nucleon beam particle EICrecon needs (#158); abconv takes two beams only
    python3 "$GCF/tools/add_beam_nucleon.py" ab.hepmc ab_nucleon.hepmc > add_beam_nucleon.log 2>&1 \
      && mv ab_nucleon.hepmc ab.hepmc || { log "add_beam_nucleon failed (add_beam_nucleon.log)"; exit 4; }
    log "$(tail -1 add_beam_nucleon.log)"
  fi
fi
if [[ $STAGE == all || $STAGE == sim ]]; then
  rm -f chunk_*.hepmc
  awk -v per="$CHUNK" '
    /^HepMC::Asciiv3-END/ { next }
    !started && !/^E / { hdr = hdr $0 "\n"; next }
    /^E / { started = 1
            if (n % per == 0) {
              if (out) { print "HepMC::Asciiv3-END_EVENT_LISTING" > out; close(out) }
              out = sprintf("chunk_%04d.hepmc", n / per); printf "%s", hdr > out }
            n++ }
    { print > out }
    END { print "HepMC::Asciiv3-END_EVENT_LISTING" > out }' ab.hepmc
  # fetch the FileLoader inputs once, then let the jobs link them from this cache
  mkdir -p prefetch; ln -sfn "$FIELDMAPS" prefetch/fieldmaps
  (cd prefetch && npsim --compactFile ../geometry.xml -G --gun.particle geantino --gun.energy "1*GeV" -N 1 \
     --outputFile prefetch.edm4hep.root > ../prefetch.log 2>&1) || { log "prefetch failed"; exit 4; }
fi
export DETECTOR_CACHE="$OUT/prefetch/calibrations${DETECTOR_CACHE:+:$DETECTOR_CACHE}"
if [[ $STAGE == resume ]]; then
  [[ -f geometry.xml && -d prefetch/calibrations ]] && ls chunk_*.hepmc > /dev/null 2>&1 \
    || { log "resume: no split chunks, geometry or prefetch here; rerun with --stage sim"; exit 3; }
  log "resume: $(grep -lxF 0 exit_sim_* 2>/dev/null | wc -l) of $(ls chunk_*.hepmc | wc -l) chunks already simulated"
fi
if [[ $STAGE == all || $STAGE == sim || $STAGE == resume ]]; then
  log "npsim: $(ls chunk_*.hepmc | wc -l) chunks of $CHUNK, $JOBS parallel, $STHREADS threads/job"
  for_chunks sim "$JOBS" || log "WARNING: npsim failures (see exit_sim_*)"
fi
if [[ $STAGE == all || $STAGE == reco || $STAGE == resume ]]; then
  [[ $STAGE == resume ]] && for f in chunk_*.hepmc; do  # re-reconstruct chunks whose sim was redone
    i=${f//[!0-9]/}; [[ sim_$i.edm4hep.root -nt exit_reco_$i ]] && rm -f "exit_reco_$i"; done
  source "$EICRECON_INSTALL/bin/eicrecon-this.sh"
  printf '%s\n' "${RECO_FLAGS[@]}" > reco_flags.txt
  log "eicrecon: $(command -v eicrecon), $RJOBS parallel, $RTHREADS threads/job"
  for_chunks reco "$RJOBS" || log "WARNING: eicrecon failures (see exit_reco_*)"
fi

# versions and inputs for run.json
mm=$(ls work_*/calibrations/materials-map.cbor 2>/dev/null | head -1)
{
  # the image (eic_xl nightly tags move) and the Spack versions it was built with
  echo "container_image=${APPTAINER_CONTAINER:-${SINGULARITY_CONTAINER:-}}"
  echo "container_from=$(sed -n 's/.*deffile\.from": "\([^"]*\)".*/\1/p' /.singularity.d/labels.json 2>/dev/null)"
  echo "container_build_date=$(sed -n 's/.*build-date": "\([^"]*\)".*/\1/p' /.singularity.d/labels.json 2>/dev/null)"
  echo "jug_info_sha256=$(sha256sum /etc/jug_info 2>/dev/null | cut -c1-64)"
  for p in dd4hep npsim geant4 acts podio edm4hep edm4eic; do
    echo "container_$p=$(grep -oE " $p@[^~+ ]+" /etc/jug_info 2>/dev/null | head -1 | cut -d@ -f2)"
  done
  # the afterburner's own version string lags its releases (0.2.1 prints 0.1.3), so take the package's too
  echo "container_afterburner=$(grep -oE " afterburner@[^~+ ]+" /etc/jug_info 2>/dev/null | head -1 | cut -d@ -f2)"
  echo "abconv=$(abconv -v 2>&1 | tail -1)"
  # what runs, not what the image ships (several epic releases): an install's own version, with the commit for nightlies
  echo "epic_version=${DETECTOR_VERSION:-}"
  echo "eicrecon_version=$(eicrecon --version 2>/dev/null | sed -n 's/^EICrecon version: *//p' | head -1)"
  echo "geant4=$(geant4-config --version 2>/dev/null)"
  echo "root=$(root-config --version 2>/dev/null)"
  echo "detector_path=$DETECTOR_PATH"
  echo "geometry_sha256=$(sha256sum geometry.xml | cut -c1-64)"
  echo "material_map=${mm:+$(readlink -f "$mm")}"
  echo "material_map_sha256=${mm:+$(sha256sum "$(readlink -f "$mm")" | cut -c1-64)}"
  echo "eicrecon=$(command -v eicrecon 2>/dev/null)"
} > container_info.txt
EOF
  if [[ $IN_CONTAINER == 1 ]]; then
    bash "$OUT/container_stage.sh" > container_stage.log 2>&1 || true
  else
    printf '%s\n' "bash $OUT/container_stage.sh" | "$EIC_SHELL" > container_stage.log 2>&1 || true
  fi
  tail -n 20 run.log
fi

# ---------------------------------------------------------------- run record
python3 - "$OUT" "$EPIC_INSTALL" "${EICRECON_INSTALL:-}" "$BEAMS" "$ION" "$SEED" "$CHUNK" "$EPIC_CONFIG" "$FIELD" "$AB_PRESET" "$EIC_SHELL" \
  "$STHREADS" "$RTHREADS" <<'PY'
import json, re, subprocess, sys
from datetime import datetime
from pathlib import Path
out, epic, eicrecon, beams, ion, seed, chunk, config, field, preset, shell, sthreads, rthreads = sys.argv[1:]
o = Path(out)
def git(path):
    src = Path(path).resolve().parent if path else None
    if not src or not (src / ".git").exists():
        return None
    r = lambda *a: subprocess.run(["git", "-C", str(src), *a], capture_output=True, text=True).stdout.strip()
    return {"dir": str(src), "commit": r("rev-parse", "HEAD"), "describe": r("describe", "--always", "--dirty"),
            "branch": r("rev-parse", "--abbrev-ref", "HEAD")}
info = {}
if (o / "container_info.txt").exists():
    info = dict(l.split("=", 1) for l in (o / "container_info.txt").read_text().splitlines() if "=" in l)
# the image the container stage reported (SIF can override the one named in eic-shell), else eic-shell's
sif = ([info["container_image"]] if info.get("container_image") else []) \
    + (re.findall(r"/[^ ${}:]+\.sif", Path(shell).read_text()) if shell else [])
sif = [s for s in sif if Path(s).exists()]
image = {"path": sif[0], "size": Path(sif[0]).stat().st_size,
         "mtime": datetime.fromtimestamp(Path(sif[0]).stat().st_mtime).isoformat(timespec="seconds")} if sif else None
expected_mm = Path(epic).resolve().parent / "calibrations" / "materials-map.cbor"
exp_sha = None
if expected_mm.exists():
    exp_sha = subprocess.run(["sha256sum", str(expected_mm.resolve())], capture_output=True, text=True).stdout[:64]
count = lambda pat, val: sum((p.read_text().strip() == val) for p in o.glob(pat))
run = {
    "beams": beams, "ion": ion, "genQE_seed": int(seed), "chunk_size": int(chunk),
    "threads_per_job": {"npsim": int(sthreads), "eicrecon": int(rthreads)},
    "generator": (o / "generator_short.txt").read_text().split() if (o / "generator_short.txt").exists()
                 else (o / "generator.txt").read_text().split() if (o / "generator.txt").exists() else ["genQE", "-M"],
    "generator_command": (o / "generator.txt").read_text().strip() if (o / "generator_short.txt").exists() else None,
    "q2_range_GeV2": [float(x) for x in (o / "ps.txt").read_text().split()[1:3]] if (o / "ps.txt").exists() else None,
    "phase_space": (o / "ps.txt").read_text().split("\n")[:-1] if (o / "ps.txt").exists() else None,
    "gcf": (o / "gcf_version.txt").read_text().split() if (o / "gcf_version.txt").exists() else None,
    "converter": json.loads((o / "gen.hepmc3.json").read_text()) if (o / "gen.hepmc3.json").exists() else None,
    "hadronization": json.loads((o / "gen_had.hepmc3.json").read_text()) if (o / "gen_had.hepmc3.json").exists() else None,
    "deexcitation": json.loads((o / "gen_deex.hepmc3.json").read_text()) if (o / "gen_deex.hepmc3.json").exists() else None,
    "genie": ({"hN_compound_nucleus": (o / "genie_override.txt").read_text().split("=", 1)[1].strip(),
               "override": str(o / "genie_xml" / "HNIntranuke2018.xml")} if (o / "genie_override.txt").exists() else None),
    "epic": {"install": epic, "version": info.get("epic_version") or None, "config": config, "field_swap": field or None,
             "git": git(epic)},
    "eicrecon": {"install": eicrecon or None, "version": info.get("eicrecon_version") or None,
                 "git": git(eicrecon) if eicrecon else None,
                 "flags": (o / "reco_flags.txt").read_text().split() if (o / "reco_flags.txt").exists() else None},
    "abconv_preset": preset,
    "abconv_seed": ((lambda s: int(s) if s.isdigit() else s)((o / "abconv_seed.txt").read_text().strip())
                    if (o / "abconv_seed.txt").exists() else None),
    "beam_nucleon": ((o / "add_beam_nucleon.log").exists() and "status-4 active nucleon (the struck nucleon's species) added after abconv (#158); "
                     "Roman Pot / OMD matrix reconstruction not valid for ion beams") or None,
    "container_image": image,
    "container": info,
    "material_map_matches_epic_checkout": (info.get("material_map_sha256") == exp_sha) if exp_sha and info.get("material_map_sha256") else None,
    "jobs": {"sim_ok": count("exit_sim_*", "0"), "sim_failed": count("exit_sim_*", "1"),
             "reco_ok": count("exit_reco_*", "0"), "reco_failed": count("exit_reco_*", "1")},
}
(o / "run.json").write_text(json.dumps(run, indent=2) + "\n")
print(f"run.json: sim {run['jobs']['sim_ok']} ok / {run['jobs']['sim_failed']} failed, "
      f"reco {run['jobs']['reco_ok']} ok / {run['jobs']['reco_failed']} failed, "
      f"material map matches epic checkout: {run['material_map_matches_epic_checkout']}")
PY
