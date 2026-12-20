---
type: "Reference"
title: "Streaming pipeline (`pipeline_noWriteCol.py`)"
openwiki_generated: true
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-7330a53f464faf28c5adc30b
    resource: repo://docs/ddf-stream.md
  - id: openwiki-source-9fab1e62e8bd0fc6bcd0bc46
    resource: repo://scripts/ddf-pystage
  - id: openwiki-source-78547dea7142b602b8493795
    resource: repo://scripts/pipeline_noWriteCol.py
  - id: openwiki-source-bb8a90b7d5cb532cb27bcde2
    resource: repo://slurm/adastra-stream.slurm
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---


# Streaming pipeline (`pipeline_noWriteCol.py`)

`scripts/pipeline_noWriteCol.py` is the column-free streaming driver used for large SKA-LOW and Adastra workloads where writing extra MS columns would duplicate tens of terabytes. It keeps Measurement Sets read-only, applies DI and DD Jones corrections on the fly inside DDFacet and killMS, writes imaging weights to an `IMAGING_WEIGHT.zarr` sidecar, and stores solutions in zarr alongside the npz files ([docs/ddf-stream.md](../docs/ddf-stream.md#L3-L59), [scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L68-L69)). The standard `scripts/pipeline.py` is unchanged and remains the production LoTSS driver.

## Differences from the standard pipeline

The design note and current code implement one column-free pass rather than two (subset then full-band) stages:

- `ddf_image` passes `--Data-ColName` but applies precomputed DI solutions with `--Data-ApplyJonesCorr=<solutions>` and uses `IMAGING_WEIGHT.zarr` via `--Weight-ColName="IMAGING_WEIGHT.zarr"` when weights are enabled ([scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L400-L541)).
- The DI solve (`DIS0` etc.) passes `DISettings` with `CohJones` and `o['di_cal_mode']`, causing `killMS` to run with `--ForceDISolve True` and the predicted `DicoModel`; no output column is set by that branch ([scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L932-L936), [scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L1009-L1036)). DD solves receive the DI solution through `--ApplyJonesCorr`; DD images receive it through `ApplyJonesCorr` as well ([scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L2182-L2308)).
- `chunk_hours` becomes both DDFacet `--Data-ChunkHours` and killMS `--TChunk`; `kms_serial_chunk_load` runs `KMS_SERIAL_CHUNK_LOAD=1` ([scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L404-L406), [scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L936-L936), [scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L1038-L1039)).
- `light_io` restricts intermediate DDFacet images to the dirty/restored images the pipeline needs and keeps PSF/dirty/residual caches in `/dev/shm` with `--Cache-Remnant=1`; `mask_from_mfs` adds `f` to saved images so masks/catalogues use the MFS restored image; `ThSolve` is passed to DD solves when non-zero ([scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L361-L370), [scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L450-L460), [scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L998-L1001)).
- `smooth_solutions` runs `MergeSols.py`/`SmoothSols.py` and then `Npz2xarray.py` to produce `.zarr` output, symlinking both `.npz` and `.zarr` solution paths into `SOLSDIR`/MS directories and scattering them across MPI ranks ([scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L1181-L1294)). `killms_data_serial` reads/writes weights from `IMAGING_WEIGHT.zarr` ([scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L964-L980)).

## Current execution scope

The executable path in this branch stops cleanly after `image_ampphase1`: after the amplitude+phase image, `main()` reaches a barrier, warns `Stopping after image_ampphase1: the steps after it are not adapted to this pipeline version yet.`, and calls `stop(2)` ([scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L2288-L2317)). Consequently DIS1 and the second DD round on the deeper model are not active on this branch (their code and the full-list branch remain below the stop), and the documented open items include adding DIS1/a second DD round and fixing the Slow solve interval, which is clamped to `--TChunk` rather than `dt_very_slow` ([docs/ddf-stream.md](../docs/ddf-stream.md#L55-L59), [docs/ddf-stream.md](../docs/ddf-stream.md#L228-L237)).

The `bootstrap=True` path also raises `NotImplementedError`, and `redofrom`, `do_wide`, `spectral_restored` and `polcubes` raise `NotImplementedError` as in the standard driver ([scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L2203-L2205), [scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L1845-L1845), [scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L1932-L1932), [scripts/pipeline_noWriteCol.py](../scripts/pipeline_noWriteCol.py#L2797-L2812)).

## Adastra stack staging and launcher

`slurm/adastra-stream.slurm` runs `scripts/pipeline_noWriteCol.py` with **two MPI ranks per GENOA node, 96 cores each**, stages the Python stack with `scripts/ddf-pystage`, strips `/pe/cce/` from `LD_LIBRARY_PATH` and fails if CCE libraries remain, sets single-threaded BLAS/OpenMP, `MALLOC_ARENA_MAX=4`, `MPICH_SMP_SINGLE_COPY_MODE=NONE`, `CXI_FORK_SAFE=1`, `CXI_FORK_SAFE_HP=1` and `FI_MR_CACHE_MONITOR=kdreg2`, and invokes `srun --label --kill-on-bad-exit=1` ([slurm/adastra-stream.slurm](../slurm/adastra-stream.slurm#L1-L15), [slurm/adastra-stream.slurm](../slurm/adastra-stream.slurm#L46-L86)).

`scripts/ddf-pystage` packs the venv, base Python and sibling source trees (`ddf-pipeline`, `DDFacet`, `killMS`, `lotss-query`, `DynSpecMS`, `FindCluster`) into one tar, fingerprints components/git state, and extracts them to node-local storage so Python imports do not stall on Lustre metadata operations; `automatically` (`DDF_PYSTAGE=auto`) stages only when sources are on a non-local filesystem, and `run` falls back to the original stack with a warning if the tar is missing or stale ([scripts/ddf-pystage](../scripts/ddf-pystage#L1-L43), [scripts/ddf-pystage](../scripts/ddf-pystage#L132-L180)). The streaming launcher's headers and the machine note record the Adastra OpenMP, MPI barrier and local-import problems these settings address ([docs/ddf-stream.md](../docs/ddf-stream.md#L197-L207), [docs/machines/adastra.md](../docs/machines/adastra.md#L77-L98)).

## Preparing and running the streaming test set

1. Generate empty MSs from a telescope model with `generate_ms_set_simms.py` (e.g. 400 MSs, 100–350 MHz, 2,700 time steps for the report layout, or fewer MSs for a small functional test) and optionally time-split them with `chunk_ms_time.py` ([docs/ddf-stream.md](../docs/ddf-stream.md#L113-L159)).
2. Predict a sky model and DI/DD effects into `DATA` with `DDF.py --Output-Mode Predict` using `--Predict-InitDicoModel`, `--DDESolutions-DDSols ...smoothed.zarr`, `--Misc-AlignSolsDomainsToMS 1` and optional `--Predict-InjectNoise='Diam:39m'` ([docs/ddf-stream.md](../docs/ddf-stream.md#L152-L155)).
3. In the run directory, run `scripts/cleanup.sh` and copy the direction catalogue to `image_dirin_SSD_m.npy.ClusterCat.npy` so the pipeline skips clustering and uses the simulation directions ([docs/ddf-stream.md](../docs/ddf-stream.md#L160-L173)).
4. Submit through `scripts/sbatch_log` from the run directory: `DDF_REPO=<repo> scripts/sbatch_log <repo>/slurm/adastra-stream.slurm --account=<project> --nodes=10` ([docs/ddf-stream.md](../docs/ddf-stream.md#L174-L183)).

The documented production configuration is `ska-low-simulation.cfg` with time-split `mslist`/`full_mslist`, `colname=DATA`, `chunk_hours=0.1`, `imsize=20000`, `cellsize=1.5`, SSD3, EveryBeam, `ndir=45`, `NCPU_DDF=NCPU_killms=96`, `light_io=True` and `monitor_dir=.` ([docs/ddf-stream.md](../docs/ddf-stream.md#L185-L195)). This variant is still experimental relative to the standard pipeline: review its current stop point and open issues before using it beyond the validated streaming test case ([docs/ddf-stream.md](../docs/ddf-stream.md#L228-L237)).
