---
type: architecture
title: Architecture and repository layout
description: Map of ddf-pipeline's driver, DDFacet/killMS orchestration, utilities, launchers and the relationship between its standard and streaming pipelines.
tags: [architecture, repository-layout, orchestration, pipeline]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-196170e31ff8ec60a116165b
    resource: repo://docs/README.md
  - id: openwiki-source-71d56d30a50ee6d5a4dedb4f
    resource: repo://docs/reference/source-layout.md
  - id: openwiki-source-05ccef8d4cf1698187f20464
    resource: repo://pyproject.toml
  - id: openwiki-source-23775c3de52f3ab95a13cb8b
    resource: repo://README.md
  - id: openwiki-source-78547dea7142b602b8493795
    resource: repo://scripts/pipeline_noWriteCol.py
  - id: openwiki-source-c16c935ecf1b1e061efd8734
    resource: repo://scripts/pipeline.py
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Architecture and repository layout

`ddf-pipeline` reduces LOFAR observations to calibrated images by driving **DDFacet** (`DDF.py`, `MakeMask.py`) and **killMS** (`kMS.py`, `SmoothSols.py`) through the direction-dependent self-calibration loop used by LoTSS ([docs/README.md](../docs/README.md#L5-L18)). The main entry point is `scripts/pipeline.py`, with a column-free streaming variant in `scripts/pipeline_noWriteCol.py`.

## Runtime shape

- The package is `ddf-pipeline` version `0.1.0` and depends on external `DDFacet` and `killMS` packages ([pyproject.toml](../pyproject.toml#L5-L19)); local development resolves them through `uv` path sources `../DDFacet` and `../killMS` ([pyproject.toml](../pyproject.toml#L97-L101)).
- `scripts/pipeline.py` attempts to read MPI rank information from `DDFacet.Other.MPIManager` (with `mpi4py`), falling back to rank 0 and size 0 when MPI/DDFacet is unavailable; `MPI_SIZE > 1` enables MPI mode ([scripts/pipeline.py](../scripts/pipeline.py#L30-L45)).
- Imports are environment-sensitive: by default code imports bare module names from the development path; `DDF_LOCAL_DEV=1` selects package-style imports (`utils.*`, `scripts.*`, `others.*`) ([scripts/pipeline.py](../scripts/pipeline.py#L60-L119)). The project declares dev-mode directories `.`, `./utils`, `./others` and `./scripts` for editable installs ([pyproject.toml](../pyproject.toml#L94-L95)).
- The console entry point `pipeline.py` maps to `scripts.pipeline:driver` ([pyproject.toml](../pyproject.toml#L63-L63)). `driver()` validates arguments, parses options on rank 0 (broadcasting the namespace to other ranks in MPI mode), and calls `main(o)` ([scripts/pipeline.py](../scripts/pipeline.py#L2645-L2675)).

## Repository map

| Area | Role |
| --- | --- |
| `scripts/` | Pipeline drivers (`pipeline.py`, `pipeline_noWriteCol.py`) and operational/science tools |
| `utils/` | Shared helpers: parset/options parsing, MPI and node helpers, masks, catalogues, startup checks, logging |
| `install/` | Environment and dataset installers for Adastra, Jean Zay and generic hosts |
| `slurm/` | SLURM launchers (`adastra.slurm`, `jean-zay*.slurm`, `adastra-stream.slurm`) and `env.sh` |
| `examples/` | Example `.cfg` parsets and region files |
| `tests/` | Pytest unit suite and smoke reference data |
| `docs/` | User documentation, machine notes, run reports and figures |
| `others/` | Survey database module and an unread default parset copy |
| `misc/` | LoTSS pointing grids and a `DDF.sh` template |

The table follows the branch source map in [docs/reference/source-layout.md](../docs/reference/source-layout.md#L9-L28).

## Main subsystems

- **Pipeline control flow and self-calibration loop** are implemented in `scripts/pipeline.py`; see [Pipeline stages and execution flow](pipeline-stages.md) and [Direction-dependent self-calibration loop](self-calibration-loop.md).
- **Streaming variant**: `scripts/pipeline_noWriteCol.py` duplicates the driver surface but avoids writing the standard output columns and uses zarr solution/imaging-weight storage; see [Streaming pipeline](streaming-pipeline.md).
- **Installation and cluster launchers** live in `install/` and `slurm/`, documented in [Installation, environments and machines](installation-and-machines.md) and [SLURM batch execution and smoke runs](batch-execution.md).
- **Configuration and runtime state** are described in [Configuration, parsets and options](configuration.md) and [Restart, state and failure handling](restart-and-state.md).
- **Data products, quality tools and utility scripts** are covered by [Data preparation, outputs and run directories](data-and-products.md), [Quality control, tests and validation](quality-and-testing.md) and [Operational and science utility scripts](scripts-and-operations.md).

## Key extension boundaries

DDFacet and killMS are external repositories rather than vendored code. `ddf-pipeline` builds their command lines, starts their processes, and passes parsets/configuration through the driver in `scripts/pipeline.py`. Changes to imaging or calibration algorithms belong upstream; changes to orchestration, restart logic, data movement and machine integration belong in this repository.
