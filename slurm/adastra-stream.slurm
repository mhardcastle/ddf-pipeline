#!/bin/bash
#SBATCH --job-name=ddf-stream
#SBATCH --output=DDF_STREAM_%j.out
#SBATCH --error=DDF_STREAM_%j.err
#SBATCH --constraint=GENOA
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=2
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --time=12:00:00
#
# Column-free streaming pipeline (scripts/pipeline_noWriteCol.py) on Adastra GENOA:
# one MPI rank per 96 cores, two ranks per node (192 cores per node).
# See docs/ddf-stream.md for the design and docs/machines/adastra.md for the platform.
#
# No project account is shipped. Submit with your own, through sbatch_log so the
# staged Python stack is rebuilt when the code changed:
#
#   from the run directory (holding the cfg and the mslist):
#     DDF_REPO=<repo> scripts/sbatch_log <repo>/slurm/adastra-stream.slurm \
#         --account=<project> --nodes=10
#
#   or from the repository root:
#     cd <repo> && DDF_RUN_DIR=<run-dir> DDF_PIPELINE_CFG=<cfg> \
#       scripts/sbatch_log slurm/adastra-stream.slurm --account=<project> --nodes=10
#
# Plain sbatch also works, but then a missing or stale ddf-pystage.tar silently
# falls back to importing the Python stack from Lustre (minutes per rank).
set -eo pipefail

# --- repository and run directory -------------------------------------------
REPO_DIR="${DDF_REPO:-}"
if [ -z "$REPO_DIR" ] && [ -f "${SLURM_SUBMIT_DIR:-}/scripts/pipeline_noWriteCol.py" ]; then
    REPO_DIR="$SLURM_SUBMIT_DIR"
fi
if [ -z "$REPO_DIR" ]; then
    echo "error: set DDF_REPO to the ddf-pipeline checkout, or submit from it" >&2
    exit 1
fi
RUN_DIR="${DDF_RUN_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
CFG="${DDF_PIPELINE_CFG:-ska-low-simulation.cfg}"
cd "$RUN_DIR" || exit 1
[ -f "$CFG" ] || { echo "error: config $CFG not found in $RUN_DIR" >&2; exit 1; }

# --- modules (GENOA target, GCC, Cray MPICH) --------------------------------
module unload craype-x86-trento 2>/dev/null || true
module unload PrgEnv-cray 2>/dev/null || true
module load craype/2.7.35
module load craype-network-ofi
module load craype-x86-genoa
module load gcc-native/14
module load cray-mpich/9.0.1
module load gsl/2.7.1

# --- staged Python stack ----------------------------------------------------
# DDF_PYSTAGE=1 makes the job fail if the stack cannot be staged; auto (default)
# stages when the sources are on a non-local filesystem and falls back otherwise.
PYSTAGE="$REPO_DIR/scripts/ddf-pystage"
export DDF_PYSTAGE="${DDF_PYSTAGE:-auto}"
"$PYSTAGE" status || true

# --- the fork crash: keep the Cray CCE OpenMP runtime out of Python ---------
NEW_LD=$(printf '%s\n' "${LD_LIBRARY_PATH:-}" | tr ':' '\n' | grep -v '/pe/cce/' | paste -sd:) || true
export LD_LIBRARY_PATH="$NEW_LD"
if printf '%s' "$LD_LIBRARY_PATH" | grep -q '/pe/cce/'; then
    echo "error: Cray CCE libraries still on LD_LIBRARY_PATH" >&2
    exit 1
fi

# --- environment ------------------------------------------------------------
export DDF_PIPELINE_CATALOGS="${DDF_PIPELINE_CATALOGS:-$HOME/CATALOGS}"
export PYTHONUNBUFFERED=1 DOSHOW=0
export MPICH_SMP_SINGLE_COPY_MODE=NONE
export CXI_FORK_SAFE=1 CXI_FORK_SAFE_HP=1 FI_MR_CACHE_MONITOR=kdreg2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MALLOC_ARENA_MAX=4
export PYTHONFAULTHANDLER=1

# --- run --------------------------------------------------------------------
srun --label --kill-on-bad-exit=1 --cpu-bind=verbose \
     "$PYSTAGE" run pipeline_noWriteCol.py "$CFG"
RC=$?

srun --overlap --nodes="${SLURM_NNODES:-1}" --ntasks-per-node=1 --cpus-per-task=1 \
     "$PYSTAGE" clean || true
exit "$RC"
