---
type: reference
title: Data preparation, outputs and run directories
description: Lifecycle of LoTSS Measurement Sets from download and list preparation through pipeline outputs, logs, caches and cleanup.
tags: [data, measurement-sets, outputs, logs, archive]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-844e53ea2a71297f8d6ca5bc
    resource: repo://docs/data.md
  - id: openwiki-source-d33681bb2d21b7f255c1afdd
    resource: repo://docs/how-to/clean-up-and-archive.md
  - id: openwiki-source-6f250410dc0ef07fb6c64979
    resource: repo://docs/how-to/prepare-data.md
  - id: openwiki-source-1a521884421e70276d622182
    resource: repo://docs/reference/logs.md
  - id: openwiki-source-0bb1ad4d3edabe2c880ec405
    resource: repo://docs/reference/output-products.md
  - id: openwiki-source-8a736c04a9b002eca1a5d1bf
    resource: repo://scripts/archivems.py
  - id: openwiki-source-da121d44e26df5661f5a9f1c
    resource: repo://scripts/cleanup.sh
  - id: openwiki-source-b8ad65080dd4ea5dd43240b9
    resource: repo://scripts/make_mslists.py
  - id: openwiki-source-c16c935ecf1b1e061efd8734
    resource: repo://scripts/pipeline.py
  - id: openwiki-source-508861af21ca85e5c8aa9f2c
    resource: repo://scripts/remove_columns.py
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Data preparation, outputs and run directories

A run is performed in one working directory holding the Measurement Sets (commonly one `.ms` per sub-band) plus two text lists: `mslist` for the early small-list stages and `full_mslist` for the full-bandwidth final stages; every small-list entry must also appear in the full list ([docs/how-to/prepare-data.md](../docs/how-to/prepare-data.md#L5-L115)).

## Getting data and lists

The repository documents public CNRS sdrive datasets (simulated small, LoTSS L234026 "big", simulated SKA Low, SKA-LOW streaming test and catalogues) plus download helpers in `install/install_data_*.sh` and `scripts/download.py`/`unpack.py` ([docs/data.md](../docs/data.md#L3-L88), [docs/how-to/prepare-data.md](../docs/how-to/prepare-data.md#L25-L39)). Archived MSs may contain stale `table.lock` files; remove only `table.lock` files (keep table data files such as `table.f0*`) or casacore can deadlock on Lustre, and `scripts/repackage_dataset.sh` can produce lock-free archives ([docs/data.md](../docs/data.md#L75-L88)).

`scripts/make_mslists.py` scans `*.ms` in the working directory, keeps MSs with flagged fraction below 0.8 and the same channel count as the first kept MS, groups by observation start time, writes every kept MS to `big-mslist.txt`, and writes every fourth MS starting at index 2 of each observation to `mslist.txt` ([scripts/make_mslists.py](../scripts/make_mslists.py#L17-L62)). With fewer than 18 usable MSs it warns and returns without writing unless called with `force` ([scripts/make_mslists.py](../scripts/make_mslists.py#L46-L48)). The lists can also be written by hand, and `[data] colname` should match the input column in every parset ([docs/how-to/prepare-data.md](../docs/how-to/prepare-data.md#L95-L132)).

## Output products

The final science products are `image_full_ampphase_di_m.NS.app.restored.fits` (apparent brightness) and `.int.restored.fits` (primary-beam corrected), accompanied by masks, `.DicoModel` sky models, facet tessellation regions and clustering catalogues; the full list of intermediate image families is in [docs/reference/output-products.md](../docs/reference/output-products.md#L5-L105).

Calibration products live under `SOLSDIR/<MS>/` as `killMS.<set>.sols.npz`, killMS parsets and weight arrays, with smoothed/merged solution sets under names such as `<set>_<time>_merged.npz` and `*_smoothed.npz` in the working directory ([docs/reference/output-products.md](../docs/reference/output-products.md#L107-L119)). MS columns added or filled by the pipeline include `IMAGING_WEIGHT`, `MODEL_DATA`, `CORRECTED_DATA`, `DD_PREDICT` and `DATA_DI_CORRECTED` ([docs/reference/output-products.md](../docs/reference/output-products.md#L121-L135)).

Not every product named in older documentation is produced on this branch: a normal run does not write `summary.txt`, does not run the end-of-run cache clear, and does not produce products of unreachable stages (`spectral_restored`, `polcubes`, bootstrap or archive products) ([docs/reference/output-products.md](../docs/reference/output-products.md#L17-L21)).

Caches are directories ending `.ddfcache`; `cache_dir` can move them, and full-list caches remain after a run so they can be deleted manually when no rerun of the last stages is needed ([docs/reference/output-products.md](../docs/reference/output-products.md#L137-L150)).

## Logs and monitoring

Pipeline console output reports commands (`run_serial:`), skipped steps (`already exists`), failures (`FAILED to run`) and stage separators; per-program logs default to `logs/` (`[control] logging`) with names such as `DDF-<image>.log`, `KillMS-<ms>_<set>.log` and `MakeMask` logs, while DDFacet writes its own `<image>.log` ([docs/reference/logs.md](../docs/reference/logs.md#L8-L41), [docs/reference/logs.md](../docs/reference/logs.md#L53-L93)). In MPI mode DDFacet runs inside the ranks, so `logs/DDF-<image>.log` is not produced; per-image `.log` files and per-rank caches remain ([docs/reference/logs.md](../docs/reference/logs.md#L91-L93)).

Monitor and register CSVs are written to `$DDF_MONITOR_DIR` (`[control] monitor_dir`) or `$HOME` when unset, with `.` selecting the run directory ([docs/reference/logs.md](../docs/reference/logs.md#L95-L107), [scripts/pipeline.py](../scripts/pipeline.py#L1519-L1526)).

## Cleanup and archiving

`scripts/cleanup.sh` is a destructive restart helper: it removes `image_*`, caches, `SOLSDIR/`, logs, derived products and monitor CSVs and then runs `remove_columns.py big-mslist.txt` and `CleanSHM.py` ([scripts/cleanup.sh](../scripts/cleanup.sh#L7-L36)). For a finished run, keep final images, masks, sky models, `SOLSDIR/`, solution files, logs and parsets before deleting caches ([docs/how-to/clean-up-and-archive.md](../docs/how-to/clean-up-and-archive.md#L18-L61)).

`remove_columns.py` removes pipeline-added columns such as `DD_PREDICT`, `DATA_DI_CORRECTED`, `DATA_SUB` and `IMAGING_WEIGHT`, leaving `CORRECTED_DATA`, `MODEL_DATA` and `UVWDT` intact ([scripts/remove_columns.py](../scripts/remove_columns.py#L6-L8), [docs/reference/output-products.md](../docs/reference/output-products.md#L132-L135)). `scripts/archivems.py` copies one chosen MS column (default `DATA_DI_CORRECTED`) into a new Dysco-compressed `<ms>.archive` using DP3 and requires `WEIGHT_SPECTRUM` ([scripts/archivems.py](../scripts/archivems.py#L62-L99)). Because `SOLSDIR/` symlinks can be absolute, `utils/fixsymlinks.py` exists to rebuild relative links for `DDS3_full` after moving a run ([docs/how-to/clean-up-and-archive.md](../docs/how-to/clean-up-and-archive.md#L127-L135)).

See [Scripts and operations](scripts-and-operations.md) for mosaics, catalogues and extraction, and [Troubleshooting](troubleshooting.md) for diagnosing failed logs.
