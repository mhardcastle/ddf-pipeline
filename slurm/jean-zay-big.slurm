#!/bin/bash
#SBATCH --job-name=DDF_BIG_%j
#SBATCH --output=DDF_BIG_%j.out
#SBATCH --error=DDF_BIG_%j.err
#SBATCH --partition=cpu_p1
#SBATCH --nodes=12
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=13:00:00
#SBATCH --hint=nomultithread
#
# Multi-node launcher (real LoTSS dataset, and the scaling matrix). One MPI rank
# per node, all cores as threads. Submit from the repo root. The launcher ships
# no project account: pass --account=<project> on every submission.
#
# Allocation times for the LoTSS campaign (1 to 24 nodes). Reference elapsed
# times and CPU average utilisation are from Certenais et al. 2026; allocated
# time is the elapsed time rounded up to the next hour plus a 2 h margin, and
# untabulated sizes use the next slower tabulated size:
#
#   nodes | CPU avg. util. (%) | ref elapsed (h) | alloc --time
#   1     | 63.5               | 68.8            | 71:00:00
#   2     | -                  | (1-node bound)  | 71:00:00
#   3     | -                  | (1-node bound)  | 71:00:00
#   4     | -                  | (1-node bound)  | 71:00:00
#   6     | 47.4               | 14.4            | 17:00:00
#   8     | -                  | (6-node bound)  | 17:00:00
#   12    | 41.2               | 10.2            | 13:00:00
#   16    | -                  | (12-node bound) | 13:00:00
#   24    | 31.0               | 8.7             | 11:00:00
#
# Defaults are 12 nodes and 13:00:00. Override both on the command line, e.g.
# for the LoTSS campaign:
#   DDF_SIM_DIR=<big MS dir> DDF_PIPELINE_CFG=$PWD/examples/lotss_mpi-no_low.cfg \
#     sbatch --account=<project> --nodes=1 --time=71:00:00 slurm/jean-zay-big.slurm
# For the scaling study on the simulated dataset:
#   DDF_SIM_DIR=<sim run dir> DDF_PIPELINE_CFG=<sim cfg> \
#     sbatch --account=<project> --nodes=3 --time=00:40:00 slurm/jean-zay-big.slurm

module load gcc/11.4.1
module load openmpi/4.1.6
module load cmake/3.21.3
module load gsl/2.7.1

module list

ulimit -c 0

REPO_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
[ -f "$REPO_DIR/env.sh" ] && REPO_DIR="$(realpath -- "$REPO_DIR/..")"
if [ ! -f "$REPO_DIR/slurm/env.sh" ]; then
    echo "error: cannot find slurm/env.sh under $REPO_DIR; submit from the repo root" >&2
    exit 1
fi
source "$REPO_DIR/slurm/env.sh"

cd "$DATA_DIR"
srun --kill-on-bad-exit=1 --verbose "$REPO_DIR/scripts/pipeline.py" "$CFG"
rc=$?
if [ "$rc" -ne 0 ]; then
    echo "pipeline exited $rc; skipping smoke check" >&2
    exit "$rc"
fi
if [ "${DDF_SMOKE_CHECK:-0}" = "1" ]; then
    # LoTSS reference for the real dataset; fall back to the June26 simulated
    # reference for the scaling study. Override with DDF_SMOKE_REFERENCE.
    REF="${DDF_SMOKE_REFERENCE:-$REPO_DIR/tests/data/smoke_reference_lotss.json}"
    [ -f "$REF" ] || REF="$REPO_DIR/tests/data/smoke_reference_june26.json"
    python "$REPO_DIR/scripts/smoke_check.py" "$DATA_DIR" --reference "$REF"
fi
