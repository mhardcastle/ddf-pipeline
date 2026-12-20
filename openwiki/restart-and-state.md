---
type: concept
title: Restart, state and failure handling
description: How ddf-pipeline decides to skip or rerun stages from output files, what restarts miss after a kill, and how startup validation, signals and cleanup behave.
tags: [restart, state, failure-handling, cache, recovery]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-844e53ea2a71297f8d6ca5bc
    resource: repo://docs/data.md
  - id: openwiki-source-898178d982084941f2072b73
    resource: repo://docs/explanation/restart-logic.md
  - id: openwiki-source-258c72bbc1e8a0af3445dfe9
    resource: repo://docs/how-to/restart.md
  - id: openwiki-source-28f69b25a918e4e527d697a2
    resource: repo://docs/how-to/stop-with-a-signal.md
  - id: openwiki-source-c16c935ecf1b1e061efd8734
    resource: repo://scripts/pipeline.py
  - id: openwiki-source-8fa869e2de496ce3d1dbf466
    resource: repo://tests/test_startup_checks.py
  - id: openwiki-source-9164fc0fe05ec6757507794e
    resource: repo://utils/startup_checks.py
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Restart, state and failure handling

A rerun starts `main()` from the top and skips each step whose output file already exists. There is no run journal: files are the only record of what finished ([docs/explanation/restart-logic.md](../docs/explanation/restart-logic.md#L18-L33), [scripts/pipeline.py](../scripts/pipeline.py#L491-L499)).

## What gets tested

With `[control] restart=True` (the default), the pipeline checks the presence of the output associated with each step:

| Step | File tested | Code |
| --- | --- | --- |
| DDFacet image (`majorcycles > 0` or `0`) | `<image>.app.restored.fits` or `<image>.dirty.fits` (see [restart logic table](../docs/explanation/restart-logic.md#L35-L57)) | `ddf_image` |
| Facet shift | `<image>_shift.app.facetRestored.fits` | `ddf_shift` |
| External mask | `external_mask.fits` | `make_external_mask` |
| Mask | `<image>.mask.fits` / MakeMask output | `make_mask` |
| Clustering | `ClusterCat.npy` — skipped if present even when `restart=False` | `clusterGA` |
| Filtered sky model | output `.DicoModel` | `mask_dicomodel` |
| Calibration per MS | `SOLSDIR/<MS>/killMS.<set>.sols.npz` | `killms_data_serial` |
| Merge / smooth / interp | `<set>_<time>_merged.npz`, `_smoothed.npz`, `_interp.npz` | `smooth_solutions` |

Representative checks are in [scripts/pipeline.py](../scripts/pipeline.py#L491-L499), [scripts/pipeline.py](../scripts/pipeline.py#L572-L583), [scripts/pipeline.py](../scripts/pipeline.py#L668-L671), [scripts/pipeline.py](../scripts/pipeline.py#L760-L783), [scripts/pipeline.py](../scripts/pipeline.py#L896-L918) and [scripts/pipeline.py](../scripts/pipeline.py#L1015-L1040). Calibration tests per MS, so a failure mid-list resumes from the first missing solution file.

## Known limitations of file-existence restarts

The tests do not inspect content, options or dependencies ([docs/explanation/restart-logic.md](../docs/explanation/restart-logic.md#L11-L16)):

- **Partial files count as complete.** Programs write under the final name, so a kill can leave a zero-byte or truncated file that is skipped. A truncated restored image makes the next `MakeMask.py` fail; a truncated solution makes a later DDFacet fail with `BadZipFile` ([docs/explanation/restart-logic.md](../docs/explanation/restart-logic.md#L72-L89)).
- **Side effects can be missing.** If a DI calibration is killed after `killMS.<set>.sols.npz` appears, `DATA_DI_CORRECTED` may be empty and `IMAGING_WEIGHT` zero; the restart skips the step silently. Deleting the solution file repairs it ([docs/explanation/restart-logic.md](../docs/explanation/restart-logic.md#L84-L89), [docs/how-to/restart.md](../docs/how-to/restart.md#L93-L97)).
- **Option changes are ignored by already-existing products.** A rerun reaches only steps whose tested files are missing; changing `clustering_threshold` also does nothing until the PyBDSF catalogues and cluster file are deleted ([docs/explanation/restart-logic.md](../docs/explanation/restart-logic.md#L96-L108)).
- **Columns are overwritten in place.** `checkColName` checks only that `colname` exists, not that it contains non-zero data. A run using the default `CORRECTED_DATA` on MSs where it was zero-filled images zeros and later stops at the third image; keep `colname` in every parset and check the column after a change ([docs/how-to/prepare-data.md](../docs/how-to/prepare-data.md#L127-L133), [docs/explanation/restart-logic.md](../docs/explanation/restart-logic.md#L117-L125)).

Every start still runs `MemMonitor`/`IOMonitor`, `CleanSHM.py`, logging directory creation, `checkColName`, `check_imaging_weight`, and—unless disabled—`remove_columns` and `redo_DI` ([docs/explanation/restart-logic.md](../docs/explanation/restart-logic.md#L59-L70)). The cache of **both** MS lists is cleared at every start regardless of `clearcache`; `clearcache_end` clears the small-list cache before the full-list switch, while the planned end-of-run full-list clear is unreachable after `main()` returns ([docs/explanation/restart-logic.md](../docs/explanation/restart-logic.md#L127-L142), [scripts/pipeline.py](../scripts/pipeline.py#L1625-L1652)).

## Startup validation, signals and cleanup

- **MS lists** are validated before any stage: missing files, blank entries or fewer MS entries than MPI ranks fail with `Configuration error` and exit/abort status 2; the unit tests cover one MS per rank, short lists, blank lines, missing files and `host@N:path` syntax ([utils/startup_checks.py](../utils/startup_checks.py#L8-L61), [tests/test_startup_checks.py](../tests/test_startup_checks.py#L11-L62)).
- **`redofrom`** raises `NotImplementedError` at startup in this branch; use a new directory or cleanup instead ([scripts/pipeline.py](../scripts/pipeline.py#L1583-L1585)).
- **Clean stop:** with `catch_signal=True` (default), `SIGUSR1` sets a flag that each step checks at its start. The running program finishes, the pipeline prints `Caught user-defined exception, terminating gracefully`, exits 1, and the next run skips completed steps. In MPI mode USR1 is unreliable after the first in-process image ([docs/how-to/stop-with-a-signal.md](../docs/how-to/stop-with-a-signal.md#L55-L100)).
- **`exitafter`** stops deliberately at stage boundaries (`initial`, `dirin`, `dirin_di`, `phase`, `ampphase`, `ampphase_di`, `fullampphase`, `fulllow`) with exit status 2; an unknown value has no effect ([docs/how-to/stop-with-a-signal.md](../docs/how-to/stop-with-a-signal.md#L94-L98)).
- **Stale locks:** archived datasets can carry `table.lock` files; delete only `table.lock` (not `table.f0*` data files) before running, or casacore can deadlock on Lustre ([docs/data.md](../docs/data.md#L11-L14)).

## Safe recovery procedure

After a clean `SIGUSR1` stop, rerun the same command; nothing needs deleting. After a kill, crash or time limit ([docs/how-to/restart.md](../docs/how-to/restart.md#L51-L148)):

1. Confirm no `DDF.py`/`kMS.py` process from the run is still alive (`pgrep -a -u $USER -f "DDF.py|kMS.py"`).
2. Find the last started or failed step: search `run_serial` in console output, inspect files in `logs/` missing `Process terminated with return value 0`, and look for small solution files under `SOLSDIR`.
3. Delete that step's incomplete output (restored image + dirty image for DDF, mask for MakeMask, `SOLSDIR/<ms>/killMS.<set>.sols.npz` for killMS, merged/smoothed `.npz` for MergeSols/SmoothSols). For DI calibration, deleting the solution is required to refill the data column.
4. Run `CleanSHM.py` to clear leftover shared memory.
5. Start the same command again. To change an option, delete the output of the first affected step and all later steps, or use a new directory; `remove_columns.py` does not remove `CORRECTED_DATA`/`MODEL_DATA`, so verify column content.

`scripts/cleanup.sh` is a destructive full-restart helper (deletes images, caches, `SOLSDIR`, logs and monitors), not a repair tool; see [Data preparation, outputs and run directories](data-and-products.md) and [Troubleshooting](troubleshooting.md).
