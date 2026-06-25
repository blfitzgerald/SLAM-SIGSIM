#!/bin/bash

# Cap numeric-library threading: PRE/POST scripts run on the submit node, where
# OpenBLAS/OMP default to one thread per core (512). Under heavy node load this
# deadlocks in futex waits. These scripts are I/O-bound - 1 thread is enough.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 DASK_SCHEDULER=synchronous
# PreAMC.sh - Generates / filters the AMC yearlist (AMCInput.<key>.<dur><ts>.<amkey>.txt)
# that HTCondor queues from. Also idempotently ensures per-year WAP tars exist
# when PP2WAP wasn't re-run.
#
# On first run: writes a yearlist with every year in [FIRST_YEAR, LAST_YEAR] that
# doesn't already have an annualMaximum output.
# On retry: if PostAMC wrote the retry flag, reuses the shrunken yearlist as-is.
#
# Usage: PreAMC.sh <huc_path> <first_year> <last_year> <file_key> <dur> \
#                  <durunits> <amkey> <overwrite 0|1>
#
# overwrite=1 queues every year in [first_year,last_year] even if an
# annualMaximum file already exists.

set -e

HUC_PATH=$1
FIRST_YEAR=$2
LAST_YEAR=$3
FILE_KEY=$4
DUR=$5
TS=$6
AMKEY=$7
OVERWRITE=${8:-0}

YEARLIST="${HUC_PATH}/AMCInput.${FILE_KEY}.${DUR}${TS}.${AMKEY}.txt"
RETRY_FLAG="${HUC_PATH}/.amc_retry.${FILE_KEY}.${DUR}${TS}.${AMKEY}"
AM_DIR="${HUC_PATH}/AMs/${DUR}"
WAP_DIR="${HUC_PATH}/WAPs"

mkdir -p "$AM_DIR" "$WAP_DIR"

# Ensure per-year WAP tars exist for the queued years (idempotent - skips ones
# already tarred). Safe to call even when PP2WAP just ran: tars may already be
# there, in which case this is a no-op.
cd "$WAP_DIR"
if ls WAP.*.nc4 2>/dev/null | head -1 | grep -q .; then
    :
fi
for yr in $(seq "$FIRST_YEAR" "$LAST_YEAR"); do
    TAR_NAME="WAPs.${yr}.${FILE_KEY}.tar.gz"
    if [ ! -f "$TAR_NAME" ]; then
        FILES=$(ls WAP.${yr}*.$FILE_KEY.nc4 2>/dev/null || true)
        if [ -n "$FILES" ]; then
            tar cfz "$TAR_NAME" WAP.${yr}*.$FILE_KEY.nc4 &
        fi
    fi
done
wait
cd "$HUC_PATH"

if [ -f "$RETRY_FLAG" ]; then
    echo "PreAMC: retry flag detected, reusing shrunken yearlist $YEARLIST"
    rm -f "$RETRY_FLAG"
    if [ ! -s "$YEARLIST" ]; then
        echo "PreAMC: no years remaining, nothing to submit"
        exit 0
    fi
    echo "PreAMC: $(wc -l < $YEARLIST) year(s) queued"
    exit 0
fi

# First-run yearlist: skip years whose annualMaximum already exists (root or
# AMs/<dur>/), unless overwrite=1 is set.
: > "$YEARLIST"
SKIPPED=0
for yr in $(seq "$FIRST_YEAR" "$LAST_YEAR"); do
    if [ "$OVERWRITE" != "1" ]; then
        ROOT_FILE="${HUC_PATH}/${AMKEY}Maximum.${yr}.${FILE_KEY}.${DUR}${TS}.nc4"
        AM_FILE="${AM_DIR}/${AMKEY}Maximum.${yr}.${FILE_KEY}.${DUR}${TS}.nc4"
        if [ -f "$ROOT_FILE" ] || [ -f "$AM_FILE" ]; then
            SKIPPED=$((SKIPPED + 1))
            continue
        fi
    fi
    echo "$yr" >> "$YEARLIST"
done

REMAINING=$(wc -l < "$YEARLIST")
if [ "$OVERWRITE" = "1" ]; then
    echo "PreAMC: overwrite=1, queueing all $REMAINING year(s)"
else
    echo "PreAMC: $SKIPPED year(s) already complete, $REMAINING remaining to submit"
fi
if [ "$REMAINING" -eq 0 ]; then
    echo "PreAMC: nothing to submit for dur=${DUR}${TS}"
fi
