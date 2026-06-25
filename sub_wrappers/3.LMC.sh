#!/bin/bash
# have job exit if any command returns with non-zero exit status (aka failure)
set -e

# request_cpus=1, so cap thread pools to match: NumPy BLAS, dask, and numba's
# prange pool all otherwise spawn machine-core-count threads inside the 1-CPU
# slot, oversubscribing it. See the 2026-06-12 deadlock + 2026-06-15 CLMPV
# 72hr-cap fixes (CLAUDE.md). NUMBA_NUM_THREADS added here because this stage
# uses numba prange, which the BLAS/dask vars do not control.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1 DASK_SCHEDULER=synchronous

# replace env-name on the right hand side of this line with the name of your conda environment
ENVNAME=$1
# if you need the environment directory to be named something other than the environment name, change this line
ENVDIR=$ENVNAME

# these lines handle setting up the environment; you shouldn't have to modify them
export PATH
mkdir $ENVDIR
tar -xzf $ENVNAME.tar.gz -C $ENVDIR
. $ENVDIR/bin/activate

# modify this line to run your desired Python script and any other work you need to do
python3 $2 $3 $4 $5 $6 $7 $8 $9 ${10} ${11} ${12} ${13}