---
type: operations
title: Installation, environments and machines
description: How to install ddf-pipeline with its uv environments, installers, datasets, environment variables and cluster-specific setup for Adastra and Jean Zay.
tags: [installation, uv, adastra, jean-zay, environment]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-13cdb83ce34ee15e09eb14cc
    resource: repo://ddf-py3.singularity
  - id: openwiki-source-81b3742eccd3c284610ccd53
    resource: repo://docs/how-to/install.md
  - id: openwiki-source-01b0eca7ccf264fed6365a34
    resource: repo://docs/machines/adastra.md
  - id: openwiki-source-feddf36d07867f845444c3e9
    resource: repo://docs/machines/jean-zay.md
  - id: openwiki-source-e8fca2e5ce6d41780c12e9de
    resource: repo://docs/reference/environment-variables.md
  - id: openwiki-source-046c2e34a47e95366113b392
    resource: repo://init_dev_venv.sh
  - id: openwiki-source-3f5011ae02c88579b00a3d6e
    resource: repo://install/install_data_big.sh
  - id: openwiki-source-696ff6976f85c69a8e475455
    resource: repo://install/install_data_jean_zay.sh
  - id: openwiki-source-bd2686a4fd3751eb83508835
    resource: repo://install/install_uv_adastra.sh
  - id: openwiki-source-7722f4dece2e0bb72c4c2617
    resource: repo://install/install_uv_jean_zay.sh
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Installation, environments and machines

`ddf-pipeline` is installed together with sibling `DDFacet` and `killMS` source trees and relies on their command-line programs and Python packages ([docs/how-to/install.md](../docs/how-to/install.md#L5-L22)).

## Installers and activation

| Target | Script | Notes |
| --- | --- | --- |
| Adastra GENOA (Cray MPICH) | `install/install_uv_adastra.sh` | Loads GENOA modules, clones siblings, builds Python 3.12 `.venv` |
| Jean Zay cpu_p1 (OpenMPI) | `install/install_uv_jean_zay.sh` | Same flow with gcc/OpenMPI modules; also present in the shared checkout under `/lustre/fswork/.../ddf-pipeline/install/` |
| Generic Linux | `install/install_uv.sh` | Uses `DDF_BRANCH` or the current checkout branch; may need `export CC=gcc` |
| Legacy reference | `install/install_bash.sh` | Kept for reference only |

The Adastra and Jean Zay installers resolve the repository from their own location, install `uv` if missing, clone or switch sibling `DDFacet`/`killMS` to `HackathonRennes_June26_Adastra` (or `$DDF_BRANCH`), create a Python 3.12 `.venv`, run `uv sync --extra mpi-support --refresh-package ddfacet --refresh-package killms`, reinstall `mpi4py` from source, and install the cp312 LOFARBeam wheel ([install/install_uv_adastra.sh](../install/install_uv_adastra.sh#L13-L61), [install/install_uv_jean_zay.sh](../install/install_uv_jean_zay.sh#L13-L59)). `DDFACET_REF` and `KILLMS_REF` optionally check out pinned commits after the clone ([install/install_uv_adastra.sh](../install/install_uv_adastra.sh#L42-L52)).

After installation:

```bash
source init_dev_venv.sh
command -v DDF.py kMS.py pipeline.py
python -m pytest -q
```

`init_dev_venv.sh` activates `.venv`, sets `DDF_PIPELINE_CATALOGS=$HOME/CATALOGS`, pins single-threaded OpenBLAS, and puts sibling `DDFacet`, `killMS`, `ddf-pipeline` (including `scripts/` and `utils/`), and `lotss-query` on `PYTHONPATH`, plus their executables on `PATH` ([init_dev_venv.sh](../init_dev_venv.sh#L3-L38)). The unit tests are designed to run without DDFacet or killMS installed ([README.md](../README.md#L13-L30)).

## Machine layouts

**Adastra GENOA**: 2 × AMD EPYC 9654 (192 cores), 768 GB RAM per node, Cray MPICH 9.0.1 and SLURM ([docs/machines/adastra.md](../docs/machines/adastra.md#L6-L25)). The launcher loads `craype/2.7.35`, `craype-network-ofi`, `craype-x86-genoa`, `gcc-native/14`, `cray-mpich/9.0.1` and `gsl/2.7.1` ([install/install_uv_adastra.sh](../install/install_uv_adastra.sh#L28-L36)). C extensions must be built with GCC/GNU OpenMP; the streaming job strips `/pe/cce/` from `LD_LIBRARY_PATH` to avoid mixed CCE/GNU OpenMP runtimes ([docs/machines/adastra.md](../docs/machines/adastra.md#L51-L57), [docs/machines/adastra.md](../docs/machines/adastra.md#L77-L98)).

**Jean Zay cpu_p1**: 2 × 20 Intel cores (40 cores), 192 GB RAM per node, OpenMPI 4.1.6 and SLURM ([docs/machines/jean-zay.md](../docs/machines/jean-zay.md#L7-L29)). Modules are `gcc/11.4.1`, `openmpi/4.1.6`, `cmake/3.21.3`, `gsl/2.7.1`; `slurm/jean-zay.slurm` carries `--account=doz@cpu`, while `jean-zay-big.slurm` carries no account and documents allocation times for 1–24 nodes ([docs/machines/jean-zay.md](../docs/machines/jean-zay.md#L31-L58)).

A legacy Singularity recipe `ddf-py3.singularity` is retained in the repository; it builds from `debian:bullseye` and configures `DDF_PIPELINE_CATALOGS=/CATALOGS` and the killMS/DDFacet paths inside the image ([ddf-py3.singularity](../ddf-py3.singularity#L1-L32)).

## Dataset installers

- `install/install_data_jean_zay.sh` downloads `CATALOGS.zip`, `Sim.tgz` and `Simul-Hackaton.cfg`, verifies each against pinned SHA256 values, extracts the simulated dataset to `${SCRATCH:-$REPO_DIR}/ddf-sim-dataset`, and inserts `monitor_dir = .` into the installed parset ([install/install_data_jean_zay.sh](../install/install_data_jean_zay.sh#L10-L108)).
- `install/install_data_big.sh` fetches the LoTSS "big" lists, configuration, catalogues and the multi-GB Measurement Set zip into `BIG_DATA_DIR`, verifying pinned checksums and copying the lists into the extracted MS directory ([install/install_data_big.sh](../install/install_data_big.sh#L45-L99)). See [Datasets and data access](../docs/data.md#L16-L88) for URLs and sizes.

## Environment variables and optional packages

The main environment variables are `DDF_PIPELINE_CATALOGS` (replaces `$$` in catalogue paths), `DDF_LOCAL_DEV=1` (selects package-style `utils.*`/`scripts.*` imports; launchers set it), `DDF_MONITOR_DIR`/`monitor_dir`, `PBS_NODEFILE` (used by `getcpus()`), `PYTHONPATH_FIRST`, `DDF_SMOKE_CHECK`, `DDF_SMOKE_REFERENCE`, `DDF_SIM_DIR` and `DDF_PIPELINE_CFG` ([docs/reference/environment-variables.md](../docs/reference/environment-variables.md#L9-L39), [docs/reference/environment-variables.md](../docs/reference/environment-variables.md#L65-L86)).

Real LOFAR fields require LOFARBeam (or `BeamModel=None`), `DDF_PIPELINE_CATALOGS` with TGSS/bootstrap catalogues, sufficient `/dev/shm` and RAM, and optional helper packages for mosaics, catalogue work and extraction (`reproject==0.14.1`, `radio-beam`, `photutils`, `astroquery`, `astropy-healpix`, `requests`, `lxml`, `losoto`, `aplpy`, `scikit-learn`, DP3, fpack, `ms2dynspec.py`) ([docs/how-to/install.md](../docs/how-to/install.md#L64-L94)). The SLURM launcher details are in [SLURM batch execution and smoke runs](batch-execution.md).
