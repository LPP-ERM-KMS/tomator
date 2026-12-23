#!/usr/bin/env bash
# Find Dfix / Vfix for which a measured profile (in front of the antenna) is reproduced.
#
#   1. builds the restart file from the measured profile (tools/make_restart.py), once
#   2. runs the (D, V) search (tools/dv_scan.py): the start grid, then rounds of suggested
#      pairs until the step is below TOL or ROUNDS is reached
# Run it again to continue: finished runs in OUTDIR are reused, never repeated.
#
# Usage:
#   tools/dv_fit.sh [TEMPLATE] [PROFILE]
#     TEMPLATE  an earlier Tomator results file with the same nmeshp (only needed the first
#               time; afterwards the restart file in OUTDIR is reused). If there is no restart
#               file yet and no TEMPLATE is given, the script asks whether to build it and for
#               the template path. Use "" to skip it when giving a PROFILE.
#     PROFILE   measured POS,T,N profile (default tools/profiles/11.44Mhz.csv)
#   tools/dv_fit.sh --suggest-only [PROFILE]   only rank the finished runs and print suggestions
#   Running it again continues the search with the suggested pairs. To run particular pairs
#   (e.g. the "--points ..." line it prints) and nothing else:
#     POINTS="3460,1240 3540,1410" ROUNDS=1 tools/dv_fit.sh
#
# Everything below can be overridden from the environment, e.g.
#   ROUNDS=10 JOBS=2 WINDOW="90 100" tools/dv_fit.sh old_Res.csv
# Results: OUTDIR/D<D>_V<V>/ per run, OUTDIR/restart.csv, OUTDIR/search_state.json.
set -euo pipefail

TOOLS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export TOMATORSOURCE="${TOMATORSOURCE:-$(cd "$TOOLS/.." && pwd)}"

# ---------------------------------------------------------------- settings
BASE="${BASE:-$TOMATORSOURCE/examples/InputFiles/TOMASIC.json}"
D_START="${D_START:-2500 5000 10000}"      # first grid (cm^2/s)
V_START="${V_START:-250 500 1000}"         # first grid (cm/s)
TMAINEND="${TMAINEND:-1e-5}"               # length of every run (s)
DTSAVE="${DTSAVE:-1e-6}"                   # save interval (s)
ROUNDS="${ROUNDS:-6}"                      # rounds per call (the first runs the start grid)
SUGGEST="${SUGGEST:-4}"                    # pairs per round
JOBS="${JOBS:-4}"                          # runs at the same time
TOL="${TOL:-0.1}"                          # stop when the step in D and V is below 10 %
OBJECTIVE="${OBJECTIVE:-mismatch_end}"     # mismatch_end | rate_mean | rate_start
WINDOW="${WINDOW:-95 100}"                 # compared region (cm); cut at Rant anyway
SKIP="${SKIP:-}"                           # range(s) in it to leave out (cm), e.g. "95 97.5"
FIT="${FIT:-ne:N:1e-6:1 Te:T:1:1}"         # quantity:column:scale:weight
#   probe current instead of ne:  FIT="ne*sqrt(Te):N*sqrt(T):1e-6:1 Te:T:1:1"
SMOOTH="${SMOOTH:-3}"                      # moving average over the measured points
# measured file: R (cm) = R_OFFSET + R_SCALE * POS (POS in mm, positive towards the HFS)
R_COL="${R_COL:-POS}"; R_OFFSET="${R_OFFSET:-78}"; R_SCALE="${R_SCALE:--0.1}"
NE_COL="${NE_COL:-N}"; NE_SCALE="${NE_SCALE:-1e-6}"; TE_COL="${TE_COL:-T}"
SETS="${SETS:-general_ic.rf_ic_solver=2D time_step_for_rf_coupling.dtRFvar=false time_step_for_rf_coupling.dtRF=10}"
# ------------------------------------------------------------------------

SUGGEST_ONLY=""
if [[ "${1:-}" == "--suggest-only" ]]; then
    SUGGEST_ONLY="--suggest-only"; shift
    TEMPLATE=""
else
    TEMPLATE="${1:-}"; [[ $# -gt 0 ]] && shift
fi
PROFILE="${1:-$TOOLS/profiles/11.44Mhz.csv}"
[[ -f "$PROFILE" ]] || { echo "profile not found: $PROFILE" >&2; exit 1; }
NAME="$(basename "$PROFILE" .csv)"
OUTDIR="${OUTDIR:-$PWD/scan_$NAME}"
RESTART="$OUTDIR/restart.csv"

# 1. restart file from the measured profile (only once)
if [[ ! -f "$RESTART" ]]; then
    if [[ -n "$SUGGEST_ONLY" ]]; then
        echo "no $RESTART yet: nothing has been run for this profile" >&2
        exit 1
    fi
    if [[ -z "$TEMPLATE" ]]; then
        if [[ ! -t 0 ]]; then                       # not interactive: cannot ask
            echo "no $RESTART yet: give a template results file, e.g. $0 /path/to/old_Res.csv" >&2
            exit 1
        fi
        echo "There is no restart file yet: $RESTART"
        read -r -p "Build it now from $PROFILE (tools/make_restart.py)? [Y/n] " answer
        case "${answer:-y}" in
            [Yy]*) ;;
            *) echo "stopped: build it first, or run $0 /path/to/old_Res.csv"; exit 1 ;;
        esac
        read -r -e -p "Template: an earlier Tomator results file with the same nmeshp: " TEMPLATE
        TEMPLATE="${TEMPLATE/#\~/$HOME}"            # allow ~/...
    fi
    [[ -f "$TEMPLATE" ]] || { echo "template not found: $TEMPLATE" >&2; exit 1; }
    mkdir -p "$OUTDIR"
    echo "== building $RESTART from $PROFILE (template $TEMPLATE)"
    python3 "$TOOLS/make_restart.py" --template "$TEMPLATE" --profile "$PROFILE" \
        --r-col "$R_COL" --r-offset "$R_OFFSET" --r-scale "$R_SCALE" \
        --ne-col "$NE_COL" --ne-scale "$NE_SCALE" --te-col "$TE_COL" \
        --smooth "$SMOOTH" -o "$RESTART.tmp"
    mv "$RESTART.tmp" "$RESTART"                    # only a complete file counts as built
elif [[ -n "$TEMPLATE" ]]; then
    echo "== reusing $RESTART (delete it, or use another OUTDIR, to rebuild from $TEMPLATE)"
fi

# 2. the (D, V) search
CHECK="--window $WINDOW --target '$PROFILE' --target-r-col $R_COL --target-r-offset $R_OFFSET --target-r-scale $R_SCALE --fit $FIT"
[[ -n "$SKIP" ]] && CHECK+=" --skip $SKIP"
EXTRA=()
[[ -n "$SUGGEST_ONLY" ]] && EXTRA+=("$SUGGEST_ONLY")
[[ -n "${POINTS:-}" ]] && { read -r -a pts <<< "$POINTS"; EXTRA+=(--points "${pts[@]}"); }   # extra D,V pairs
[[ -n "${BINARY:-}" ]] && EXTRA+=(--binary "$BINARY")     # Tomator executable (default src/build/Tomator1D)
# shellcheck disable=SC2086   (word splitting of the lists is intended)
python3 "$TOOLS/dv_scan.py" --base "$BASE" --restart "$RESTART" --outdir "$OUTDIR" \
    --D $D_START --V $V_START --tmainend "$TMAINEND" --dtsave "$DTSAVE" \
    --jobs "$JOBS" --rounds "$ROUNDS" --suggest "$SUGGEST" --tol "$TOL" --objective "$OBJECTIVE" \
    --set $SETS --check "$CHECK" ${EXTRA[@]+"${EXTRA[@]}"}
