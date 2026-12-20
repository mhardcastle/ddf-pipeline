---
type: operations
title: Troubleshooting and diagnostics
description: Diagnose ddf-pipeline failures from console output, logs, exit status, memory pressure and known hang conditions.
tags: [troubleshooting, diagnostics, logs, failures, hangs]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-27fd6ccfefc3b21be9aa9088
    resource: repo://docs/explanation/driving-ddfacet-and-killms.md
  - id: openwiki-source-7b6497d9263630177816ec14
    resource: repo://docs/how-to/catalogues.md
  - id: openwiki-source-5fb731b7195f7e24a75e2d8e
    resource: repo://docs/how-to/hardware-and-memory.md
  - id: openwiki-source-e1d24dc3d6e494bb37b0b94d
    resource: repo://docs/how-to/troubleshooting.md
  - id: openwiki-source-1a521884421e70276d622182
    resource: repo://docs/reference/logs.md
  - id: openwiki-source-0e3a4fd0280ef9bdc4c3e696
    resource: repo://docs/reference/options.md
  - id: openwiki-source-9164fc0fe05ec6757507794e
    resource: repo://utils/startup_checks.py
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Troubleshooting and diagnostics

Most failures are visible first in the console and then in the failed step's log in `logs/`. The canonical lookup tables are [docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L1-L224) and [docs/reference/logs.md](../docs/reference/logs.md#L19-L93).

## First response

1. Inspect the end of the saved console output for the failure markers:
   ```text
   grep -a -n -E "FAILED to run|NotImplementedError|Successfully ran|Configuration error" pipeline.out | tail -n 5
   ```
   A failed command ends with `FAILED to run` plus a traceback; the cause is in that command's log. If neither appears and the process is idle, suspect a hang ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L17-L25), [docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L157-L161)).
2. Open the matching log in `logs/`: `DDF-<image>.log` for DDFacet, `KillMS-<ms>_<set>.log` for killMS, `MM-<image>.log` for MakeMask, `MaskDicoModel-<mask>.log`, `MakeCatalog-<image>.log` or `MakeCluster-<image>.log`; `MergeSols.py`, `SmoothSols.py` and `InterpSols.py` log to the console only ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L27-L42), [docs/reference/logs.md](../docs/reference/logs.md#L57-L73)).
3. Each log starts with its command and normally ends with `Process terminated with return value 0`; a missing last line means the program is still running, was killed, or failed and is hanging. Copy `logs/` before restarting because rerun steps overwrite their logs ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L40-L51)).
4. Use `scripts/analyse_logs.py` after a run to summarise timings, and `scripts/smoke_check.py` to scan logs for `Traceback` and validate image statistics ([docs/reference/logs.md](../docs/reference/logs.md#L109-L140), [scripts/smoke_check.py](../scripts/smoke_check.py#L50-L109)).

## Startup and configuration failures

Errors that stop a run immediately are documented with fixes in [docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L65-L80):

- `Configuration error: ... has N MS for M MPI ranks` or blank entries → fix the MS list or reduce MPI ranks ([utils/startup_checks.py](../utils/startup_checks.py#L26-L61)).
- `MS list must be specified`, `TypeError: expected str ... NoneType`, `MSs lists not consistent`, or `Table ... does not exist` → correct `[data] mslist`, `full_mslist`, list contents/consistency, or paths.
- `Dataset does not contain the column "..."` → set `[data] colname` to the column containing data; remember that `CORRECTED_DATA` can be an all-zero column created by an earlier run ([docs/how-to/prepare-data.md](../docs/how-to/prepare-data.md#L127-L133)).
- `You need to define ... DDF_PIPELINE_CATALOGS` or `Catalog ... does not exist` → set the variable/`$$` paths or provide `None`/disable the catalogue stage.
- `NotImplementedError` for `do_wide`, `redofrom`, `bootstrap`, `spectral_restored` or `polcubes` → disable that option on this branch ([docs/README.md](../docs/README.md#L46-L62)).
- `AttributeError: 'Process' object has no attribute 'cpu_affinity'` indicates an unsupported macOS host; use Linux or a container ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L80-L80)).

`NameError: name 'stop' is not defined` in `kMS.py` at the first calibration means `NCPU_killms < 4`: DI solve chains are `NCPU_killms//4`, which becomes 0; set `NCPU_killms` to at least 4 ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L84-L86), [docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L144-L146)).

## Early-science failures

- `Provided external mask is empty! Will not continue.` means no TGSS catalogue, region or external FITS mask produced mask content; set `[masking] force_disable_extmask=True` or provide a catalogue/mask ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L88-L90), [docs/how-to/catalogues.md](../docs/how-to/catalogues.md#L59-L76)).
- `KeyError: 'Comp'` in `DDF.py` at `image_dirin_SSD_m`: check `grep -a -m 1 "Dirty image peak" logs/DDF-image_dirin_SSD.log`. Peak `0 Jy` with `(min, max) = (0, 0)` means `colname` points to a zero column; a real peak means no source passed `thresholds[0]`, so lower the first threshold, delete `image_dirin_SSD*` and masks, and restart ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L92-L105)).
- `There are less sources than clustering directions` or `QhullError` in `ClusterCat.py`: lower `ndir` or `clustering_threshold`, delete `image_dirin_SSD_m.app.restored.pybdsf.*` and `image_dirin_SSD_m.npy.ClusterCat.npy` (MakeCatalog reuses existing catalogues), or supply `[image] clusterfile`; keep `ndir >= 5` for Qhull ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L107-L120)).
- `ValueError` in `MergeSols.py` or `Solutions have got to be equally spaced in frequency`/`doesn't have the same width`: ensure the small list has at least two MSs and all MSs share a regular frequency grid and width ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L122-L126), [docs/how-to/prepare-data.md](../docs/how-to/prepare-data.md#L49-L57)).
- `NotImplementedError: Bootstrap not implemented in MPI version` or `Spectral restored`/`Pol cubes`: set `bootstrap=False`, `spectral_restored=False`, `polcubes=False`; the final image is already complete for the latter two ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L128-L135), [docs/how-to/spectral-and-polarisation.md](../docs/how-to/spectral-and-polarisation.md#L14-L25)).
- `[offsets] method` failures (`requests` missing, `offsets.py: not found`, missing `facet-offset.txt`): keep `[offsets] method=None` and perform offsets manually if needed ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L137-L139), [docs/how-to/catalogues.md](../docs/how-to/catalogues.md#L100-L130)).

Harmless messages to ignore include `fatal: not a git repository`/`version unknown`, `SyntaxWarning` from `utils/options.py`, DDFacet's `Warning: a bytes-like object is required, not 'str'`, `mpi4py properly initialised, but size=1, not using MPI mode.`, debug lines `LDSLDFKJLD 1`/`BBBB`/`CCCC`, duplicated option dumps and killMS `keywords={...}` ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L53-L63)).

## Signals, memory and shared memory

- **SIGBUS or exit status > 128** (`worker ... killed by signal SIGBUS`): `/dev/shm` is full or a per-user quota hit; enlarge `/dev/shm`, or reduce `imsize`, `ndir` or `nfacets_di` ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L141-L146), [docs/how-to/hardware-and-memory.md](../docs/how-to/hardware-and-memory.md#L74-L108)).
- **Exit 137 / `Killed`**: kernel OOM killer or job memory limit; shared memory counts toward the limit. Increase memory or shrink the image/stage work ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L148-L149)).
- **`FileNotFoundError` under `/dev/shm` while another run is active**: every pipeline start, failed command and clean stop runs `CleanSHM.py`, removing all your DDFacet/killMS shared memory on that machine; use separate accounts or containers for concurrent runs ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L151-L155)).

## Known hangs

`pipeline.py` has no per-step timeout; it only learns of failure from exit status, so a stuck child waits until the scheduler time limit ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L157-L161)). Three known patterns:

1. **`get_rms_map3` hang** when `[masking] rmsfacet=True` builds extended low-resolution masks, or in `mosaic.py --read_noise`/`make_facet_noise.py`: the parent waits for a child that will not exit. Stop the run, set `[masking] rmsfacet=False`, and restart ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L163-L170)).
2. **Idle `kMS.py` after a worker failure**: the log stops with no last line, CPU is idle, and console never prints `FAILED to run`. Search `grep -a -n "exception raised" logs/KillMS-*.log`, stop both `kMS.py` and `pipeline.py`, run `CleanSHM.py`, delete the affected MS solution file if present, and restart with a fixed option (for example avoid too-small `dt_slow`) ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L172-L190)).
3. **`DDF.py` using one core with log at `Deconvolve small islands`**: a worker was killed (often memory) and the parent waits in `DeconvListIsland`; children appear defunct. Stop, give more memory or smaller `NCPU_DDF`, and restart; the restored image is absent so the step repeats ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L192-L196)).

Long `Initialise islands` with SSD can be normal and grows with island count; check CPU activity and the log end before assuming a hang ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L198-L200)).

## Wrong or misleading results

- Intrinsic images far too bright or wrong with `BeamModel=LOFAR` on data lacking LOFAR station tables: the beam can be zero without an error; use `BeamModel=None` or `EveryBeam` with EveryBeam installed ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L204-L206)).
- First images empty and stop at the third: zero `colname` column; correct the parset and clear affected products ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L207-L207)).
- One MS missing or odd images after a kill: repair incomplete files before restarting; see [Restart, state and failure handling](restart-and-state.md) ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L208-L209)).
- Noise not falling stage to stage: the pipeline runs a fixed sequence and still reports success; run quality checks and inspect masks/directions ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L210-L212), [Quality control, tests and validation](quality-and-testing.md)).

## Options that silently do nothing

Misspelt parset options, old option names and misspelt `exitafter` values are ignored; a malformed command-line option prints `Cannot parse option` and continues; parsers are case-sensitive where documented ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L214-L219), [docs/reference/options.md](../docs/reference/options.md#L31-L56)). `[control] dryrun=True` is not a side-effect-free test: it still adds columns and leaves an empty restored image that a later restart skips, then stops at the first skipped result. Use `exitafter=initial` on a copy for a dry check instead ([docs/how-to/troubleshooting.md](../docs/how-to/troubleshooting.md#L221-L224)).

For clean-stop behavior and `SIGUSR1`, see [Restart, state and failure handling](restart-and-state.md); for hardware sizing see [Installation, environments and machines](installation-and-machines.md) and [docs/how-to/hardware-and-memory.md](../docs/how-to/hardware-and-memory.md).
