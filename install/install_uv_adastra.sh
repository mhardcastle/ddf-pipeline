#!/bin/bash
# Install ddf-pipeline and its dependencies on Adastra (GENOA nodes, Cray MPICH).
#
# Run it from anywhere: paths are resolved from this script's location. DDFacet
# and killMS are cloned as siblings of this repository, on the same branch.
#
# Commits this branch was last validated with:
#   DDFacet 8413e4d5    killMS 7fc09327
# They are not enforced: a clone follows the branch head. Export DDFACET_REF /
# KILLMS_REF to pin a specific commit for a reproducible run.
set -eo pipefail

REPO_DIR="$(cd "$(dirname "$(realpath -- "${BASH_SOURCE[0]}")")/.." && pwd)"
cd "$REPO_DIR"

# configuration
export PATH=$HOME/.local/bin:$PATH
export METHOD_CLONE="https://github.com/"
export UV_LINK_MODE=copy
export UV_CACHE_DIR="${SCRATCH:-$HOME/scratch}/uv_cache"
mkdir -p "$UV_CACHE_DIR"

# uv installation
if ! command -v uv > /dev/null 2>&1; then
    curl -LsSf https://astral.sh/uv/install.sh | sh
fi

# modules
set +u
module load craype/2.7.35
module load craype-network-ofi
module load craype-x86-genoa
module load gcc-native/14
module load cray-mpich/9.0.1
module load gsl/2.7.1
set -u

# sources: the June26 lineage for DDFacet and killMS (the CI branch of
# ddf-pipeline has no counterpart there). An existing sibling is fetched and
# switched; without this, "git clone ... || true" would silently keep whatever
# branch it was already on.
DDF_BRANCH="${DDF_BRANCH:-HackathonRennes_June26_Adastra}"
for repo in DDFacet killMS; do
    if [ -d "../$repo/.git" ]; then
        git -C "../$repo" fetch --quiet --all
        git -C "../$repo" checkout "$DDF_BRANCH"
    else
        git clone "${METHOD_CLONE}cyriltasse/$repo" -b "$DDF_BRANCH" "../$repo"
    fi
done
if [ -n "${DDFACET_REF:-}" ]; then git -C ../DDFacet checkout "$DDFACET_REF"; fi
if [ -n "${KILLMS_REF:-}" ]; then git -C ../killMS checkout "$KILLMS_REF"; fi

# python environment
uv venv -p 3.12
source .venv/bin/activate

# packages installation
uv sync --extra mpi-support --refresh-package ddfacet --refresh-package killms --verbose
uv pip install --reinstall mpi4py --no-cache-dir --no-binary mpi4py --verbose
uv pip install https://github.com/dguibert/LOFARBeam/releases/download/v0.1-10-gc49afaf/lofarbeam-0.0.0-cp312-cp312-manylinux_2_17_x86_64.manylinux2014_x86_64.whl .
