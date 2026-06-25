#!/bin/bash

# Cap numeric-library threading: PRE/POST scripts run on the submit node, where
# OpenBLAS/OMP default to one thread per core (512). Under heavy node load this
# deadlocks in futex waits. These scripts are I/O-bound - 1 thread is enough.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DASK_SCHEDULER=synchronous
# PostCLMPV.sh - Moves CLMPV + domain drawing outputs to Results/<dur>/ and
# validates that one TD shapefile (with sidecars) exists per requested value.
# On missing values, rewrites the values file and sets the retry flag so the
# node re-runs only the missing ones.
#
# Usage: PostCLMPV.sh <huc_path> <dur> <durunits> <precip> <res> <huc> \
#                     <amkey> <comp> <mode> <values_csv>
set -e

HUC_PATH=$1
DUR=$2
DURUNITS=$3
PRECIP=$4
RES=$5
HUC=$6
AMKEY=$7
COMP=$8
MODE=$9
VALUES_CSV="${10//\"/}"

FILE_KEY="${PRECIP}.${RES}.${HUC}"
RESULTS_DIR="$HUC_PATH/Results/$DUR"
mkdir -p "$RESULTS_DIR"

VALUES_FILE="$HUC_PATH/CLMPVInput.${MODE}.${FILE_KEY}.${DUR}${DURUNITS}.${AMKEY}.${COMP}.txt"
RETRY_FLAG="$HUC_PATH/.clmpv_retry.${MODE}.${FILE_KEY}.${DUR}${DURUNITS}.${AMKEY}.${COMP}"

# Move CLMPV / diagnostics outputs
for f in "$HUC_PATH"/CLMPVResult.*${DUR}${DURUNITS}*.nc "$HUC_PATH"/CLMPVResult.*${DUR}hr*.nc; do
    [ -f "$f" ] && mv "$f" "$RESULTS_DIR/" && echo "  Moved $(basename $f) -> Results/$DUR/"
done
for f in "$HUC_PATH"/TestResult.*${DUR}${DURUNITS}*.nc "$HUC_PATH"/TestResult.*${DUR}hr*.nc; do
    [ -f "$f" ] && mv "$f" "$RESULTS_DIR/" && echo "  Moved $(basename $f) -> Results/$DUR/"
done
for f in "$HUC_PATH"/LmomsTest.*${DUR}${DURUNITS}*.npy "$HUC_PATH"/LmomsTest.*${DUR}hr*.npy; do
    [ -f "$f" ] && mv "$f" "$RESULTS_DIR/" && echo "  Moved $(basename $f) -> Results/$DUR/"
done
for f in "$HUC_PATH"/TD.*${DUR}hr*.*  "$HUC_PATH"/TD.*${DUR}${DURUNITS}*.*; do
    [ -f "$f" ] && mv "$f" "$RESULTS_DIR/" && echo "  Moved $(basename $f) -> Results/$DUR/"
done
for f in "$HUC_PATH"/AnchorPoints.*${DUR}hr*.nc "$HUC_PATH"/AnchorPoints.*${DUR}${DURUNITS}*.nc; do
    [ -f "$f" ] && mv "$f" "$RESULTS_DIR/" && echo "  Moved $(basename $f) -> Results/$DUR/"
done

# --- Validate one TD shapefile per requested value ---
TD_STEM="TD.${FILE_KEY}.${DUR}${DURUNITS}.${AMKEY}.${COMP}.${MODE}"
IFS=',' read -ra VALS <<< "$VALUES_CSV"

MISSING_VALS=()
MISSING_SIDECARS=()
for v in "${VALS[@]}"; do
    v="${v// /}"
    [ -z "$v" ] && continue
    base="${TD_STEM}.${v}"
    if [ ! -f "$RESULTS_DIR/${base}.shp" ]; then
        MISSING_VALS+=("$v")
        continue
    fi
    for ext in shx dbf prj cpg; do
        if [ ! -f "$RESULTS_DIR/${base}.${ext}" ]; then
            MISSING_SIDECARS+=("${base}.${ext}")
        fi
    done
done

TOTAL=${#VALS[@]}
PRESENT=$((TOTAL - ${#MISSING_VALS[@]}))
echo "PostCLMPV check [$MODE]: $PRESENT/$TOTAL TD shapefiles present for $HUC dur=${DUR}${DURUNITS}"

if [ ${#MISSING_SIDECARS[@]} -gt 0 ] && [ ${#MISSING_VALS[@]} -eq 0 ]; then
    echo "ERROR: missing shapefile sidecar(s): ${MISSING_SIDECARS[*]}"
    exit 1
fi

if [ ${#MISSING_VALS[@]} -gt 0 ]; then
    echo "  missing value(s): ${MISSING_VALS[*]}"
    : > "$VALUES_FILE"
    for v in "${MISSING_VALS[@]}"; do
        echo "$v" >> "$VALUES_FILE"
    done
    echo "  Rewrote $VALUES_FILE with ${#MISSING_VALS[@]} value(s) - node will retry"
    touch "$RETRY_FLAG"
    exit 1
fi

# Validate CLMPVResult file exists for this duration
RES_COUNT=$(ls "$RESULTS_DIR"/CLMPVResult.*${DUR}${DURUNITS}*.nc 2>/dev/null | wc -l)
if [ "$RES_COUNT" -eq 0 ]; then
    echo "ERROR: no CLMPVResult.*${DUR}${DURUNITS}*.nc in $RESULTS_DIR"
    exit 1
fi

# Move wsarray output (WS.<HUC>.<PRECIP>.<RES>.CLMPV.nc) to Results/WSArrays/
mkdir -p "$HUC_PATH/Results/WSArrays"
for f in "$HUC_PATH"/WS.*.CLMPV.nc; do
    [ -f "$f" ] && mv "$f" "$HUC_PATH/Results/WSArrays/" && echo "  Moved $(basename $f) -> Results/WSArrays/"
done

echo "PostCLMPV complete for $HUC dur=$DUR mode=$MODE"
