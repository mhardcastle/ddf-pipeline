#!/bin/bash
# Generic uv installer. Run it from anywhere: it works from the repository root
# and clones DDFacet/killMS next to it, on the same branch as this checkout.
#
# Legacy alternative kept for reference: install_uv_adastra.sh targets Adastra,
# install_uv_jean_zay.sh targets the Jean Zay astra lineage.

REPO_DIR="$(cd "$(dirname "$(realpath -- "${BASH_SOURCE[0]}")")/.." && pwd)"
cd "$REPO_DIR"
DDF_BRANCH="${DDF_BRANCH:-$(git -C "$REPO_DIR" symbolic-ref --short -q HEAD || echo HackathonRennes_June26_Adastra_mpiSmooth)}"

# install UV
export PATH=$HOME/.local/bin:$PATH
if ! command -v uv; then
    curl -LsSf https://astral.sh/uv/install.sh | sh
fi


# Use on HPC centers (Jean Zay, Adastra, ...)
export UV_CACHE_DIR=$PWD/uv_cache
# Use on Adastra HPC center
#export CC=gcc

# download DDFacet/killMS and ddf-pipeline
# Use https method on some HPC centers
#export METHOD_CLONE="https://github.com/"
export METHOD_CLONE="git@github.com:"


git clone ${METHOD_CLONE}cyriltasse/DDFacet -b "$DDF_BRANCH" ../DDFacet || true
git clone ${METHOD_CLONE}cyriltasse/killMS -b "$DDF_BRANCH" ../killMS || true
# git clone ${METHOD_CLONE}dguibert/ddf-pipeline -b Hackaton_mpipool_test_NancepMPI_Herts ../ddf-pipeline || true

uv venv -p 3.12
source .venv/bin/activate
uv sync --extra mpi-support --refresh-package ddfacet --refresh-package killms --active --verbose
uv pip install --reinstall mpi4py --no-cache-dir --no-binary mpi4py --verbose
# Go to https://github.com/dguibert/LOFARBeam/releases/tag/v0.1-10-gc49afaf to find lofarbeam wheels
uv pip install https://github.com/dguibert/LOFARBeam/releases/download/v0.1-10-gc49afaf/lofarbeam-0.0.0-cp312-cp312-manylinux_2_17_x86_64.manylinux2014_x86_64.whl


