---
type: "Reference"
title: "Quickstart"
openwiki_generated: true
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-4ce2c1dabf7337ff18ef21e2
    resource: repo://docs/explanation/mpi.md
  - id: openwiki-source-898178d982084941f2072b73
    resource: repo://docs/explanation/restart-logic.md
  - id: openwiki-source-81b3742eccd3c284610ccd53
    resource: repo://docs/how-to/install.md
  - id: openwiki-source-196170e31ff8ec60a116165b
    resource: repo://docs/README.md
  - id: openwiki-source-23775c3de52f3ab95a13cb8b
    resource: repo://README.md
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---


# Quickstart

`ddf-pipeline` reduces LOFAR observations to calibrated images by driving **DDFacet** (imaging/deconvolution) and **killMS** (direction-dependent calibration) through the LoTSS self-calibration loop. It is pure Python orchestration plus installers, SLURM launchers, quality tools and science utilities ([README.md](../README.md#L1-L11), [docs/README.md](../docs/README.md#L5-L18)).

## First commands

```bash
source init_dev_venv.sh
python -m pytest -q
python -m compileall -q utils scripts
pipeline.py          # print every option and exit 1
```

Installation, cluster-specific modules and dataset installers are covered in [Installation, environments and machines](installation-and-machines.md). A simulated smoke run on Adastra is `sbatch --account=<project> slurm/adastra.slurm`; on Jean Zay use `install/install_uv_jean_zay.sh` and `slurm/jean-zay.slurm`; real LoTSS data use `install/install_data_big.sh`, `examples/lotss_mpi-no_low.cfg` and `slurm/jean-zay-big.slurm` ([README.md](../README.md#L13-L30)).

## Route by task

| If you need to... | Read |
| --- | --- |
| Understand repository layout and how the driver fits with DDFacet/killMS | [Architecture and repository layout](architecture.md) |
| Follow `main()` stage order, products and exit points | [Pipeline stages and execution flow](pipeline-stages.md) |
| Understand masks, models, columns and why the self-calibration loop is shaped this way | [Direction-dependent self-calibration loop](self-calibration-loop.md) |
| Change or write a `.cfg` parset and know option precedence/defaults | [Configuration, parsets and options](configuration.md) |
| Resume a run, repair after a kill, or understand cache/skip behavior | [Restart, state and failure handling](restart-and-state.md) |
| Run MPI, size ranks/threads, monitor or measure performance | [MPI, CPU allocation and scaling](mpi-and-scaling.md) |
| Install environments, modules, datasets or use Adastra/Jean Zay specifics | [Installation, environments and machines](installation-and-machines.md) |
| Submit SLURM jobs and run/interpret smoke checks | [SLURM batch execution and smoke runs](batch-execution.md) |
| Prepare MS lists and find output images, solutions, caches or logs | [Data preparation, outputs and run directories](data-and-products.md) |
| Run tests, CI, smoke references or MS/image quality metrics | [Quality control, tests and validation](quality-and-testing.md) |
| Make mosaics, catalogues, extraction, spectral/polarisation products or archives | [Operational and science utility scripts](scripts-and-operations.md) |
| Use or maintain the column-free Adastra streaming variant | [Streaming pipeline (pipeline_noWriteCol)](streaming-pipeline.md) |
| Diagnose a failure, hang, zero column or bad result | [Troubleshooting and diagnostics](troubleshooting.md) |

## Important branch caveats

- **Defaults are not LoTSS settings.** `normalize`, `NIterKF`, `uvmin` and `thresholds` should come from a LoTSS parset or a known example; `examples/lotss_mpi-no_low.cfg` is the validated big-run configuration, while several old `tier1` parsets stop at unsupported stages ([docs/README.md](../docs/README.md#L46-L66)).
- **`restart` tests file existence only.** It does not inspect completeness, options or dependencies; repair incomplete files after a kill before rerunning ([docs/explanation/restart-logic.md](../docs/explanation/restart-logic.md#L11-L33)).
- **Some options are accepted but unimplemented** (`bootstrap`, `polcubes`, `spectral_restored`, `do_wide`, `redofrom`); see the stage page and option reference before enabling them ([docs/README.md](../docs/README.md#L46-L62)).
- **MPI needs one MS per rank**; startup rejects shorter lists with a configuration error because idle ranks deadlock at collectives ([docs/explanation/mpi.md](../docs/explanation/mpi.md#L34-L45)).
