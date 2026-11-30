#!/bin/bash
# run_transient.sh "<assembly> <clicks_per_min> <hard|smooth>" ...   -- run inside WSL.
# Pulsed-inflow (handpump) transient runs on the existing steady meshes, one case at a time.
# Each case: setup_transient.py -> decomposePar -> foamRun (parallel) -> reconstruct the last cycle's writes
# -> copy logs, time series (postProcessing) and transient_info.json to cfd/transient/<case>/.
# A case whose results folder already has DONE is skipped (re-running resumes the queue).
source /opt/openfoam13/etc/bashrc >/dev/null 2>&1
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
OUTROOT="$(cd "$HERE/.." && pwd)/transient"
NPROC="${NPROC:-8}"
CYCLES="${CYCLES:-3}"
mkdir -p "$OUTROOT"
LOG="$OUTROOT/queue.log"
note() { echo "$(date '+%Y-%m-%d %H:%M:%S') $*" | tee -a "$LOG"; }
for spec in "$@"; do
    set -- $spec; A=$1; C=$2; S=$3
    NAME="${A}_${S}_${C}c"; OUT="$OUTROOT/$NAME"; WORK="$HOME/turitap_cfd/transient/$NAME"
    if [ -f "$OUT/DONE" ]; then note "$NAME: done already, skipped"; continue; fi
    mkdir -p "$OUT"
    python3 "$HERE/setup_transient.py" "$A" "$C" "$S" "$CYCLES" | tee -a "$LOG" || { note "$NAME: setup FAILED"; continue; }
    cd "$WORK" || continue
    cp transient_info.json "$OUT/"
    cat > system/decomposeParDict <<EOD
FoamFile { format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $NPROC;
decomposer      scotch;
distributor     scotch;
EOD
    echo "decomposing" > STATUS
    decomposePar -force > log.decomposePar 2>&1 || { note "$NAME: decomposePar FAILED"; cp log.* "$OUT/"; continue; }
    note "$NAME: solving ($NPROC cores)"
    echo "solving" > STATUS
    T0=$(date +%s)
    mpirun -np "$NPROC" foamRun -parallel > log.foamRun 2>&1
    RC=$?
    reconstructPar > log.reconstructPar 2>&1
    rm -rf processor*
    cp log.* "$OUT/" 2>/dev/null
    rm -rf "$OUT/postProcessing"; [ -d postProcessing ] && cp -r postProcessing "$OUT/"
    MIN=$(( ($(date +%s) - T0) / 60 ))
    if grep -q "^End" log.foamRun; then
        echo "done ($MIN min)" > STATUS; cp STATUS "$OUT/"; touch "$OUT/DONE"
        note "$NAME: done in $MIN min"
    else
        echo "FAILED solver (status $RC, $MIN min)" > STATUS; cp STATUS "$OUT/"
        note "$NAME: FAILED (status $RC) after $MIN min; see $OUT/log.foamRun"
    fi
    cd "$HERE"
done
note "queue finished"
