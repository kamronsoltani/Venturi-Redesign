#!/bin/bash
# run_vof.sh <fluid dir (VOF=1 build)> <case dir under cfd/> <clicks> <hard|smooth> [cycles] [h0_cm]   -- run inside WSL.
# Two-phase handpump case: setup_vof_case.py -> mesh (run_asm.sh MESH_ONLY, no layers, aligned grid) -> setFields
# -> foamRun (incompressibleVoF, parallel) -> copy logs, postProcessing and vof_info.json back to the case dir.
# STOP_AT=<s> overrides endTime (pilot runs).
source /opt/openfoam13/etc/bashrc >/dev/null 2>&1
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
FLUID="$1"; SRC="$2"; C="$3"; S="$4"; CYC="${5:-3}"; H0="${6:-3}"
NPROC="${NPROC:-8}"
python3 "$HERE/setup_vof_case.py" "$SRC" "$FLUID" "$C" "$S" "$CYC" "$H0" || exit 1
MESH_ONLY=1 bash "$HERE/run_asm.sh" "$SRC" "$NPROC" || { echo "mesh failed"; exit 2; }
SRC="$(cd "$SRC" && pwd)"; REL="${SRC#*/cfd/}"; WORK="$HOME/turitap_cfd/$REL"
cd "$WORK" || exit 3
cp "$SRC/vof_info.json" .
[ -n "${STOP_AT:-}" ] && foamDictionary system/controlDict -entry endTime -set "$STOP_AT" >/dev/null
cp 0/alpha.water.orig 0/alpha.water
setFields > log.setFields 2>&1 || { echo "setFields failed"; exit 4; }
echo "solving (VoF, $NPROC cores)" > STATUS; date +"%H:%M:%S solving (VoF)" >> STATUS.log
decomposePar -force > log.decomposePar 2>&1 || { echo "decomposePar failed"; cp log.* "$SRC/"; exit 5; }
T0=$(date +%s)
mpirun -np "$NPROC" foamRun -parallel > log.foamRun 2>&1
RC=$?
MIN=$(( ($(date +%s) - T0) / 60 ))
cp log.* STATUS.log "$SRC/" 2>/dev/null
rm -rf "$SRC/postProcessing"; [ -d postProcessing ] && cp -r postProcessing "$SRC/"
if grep -q "^End" log.foamRun; then echo "done ($MIN min)" > STATUS; else echo "FAILED solver (status $RC, $MIN min)" > STATUS; fi
cp STATUS "$SRC/"; cat STATUS
