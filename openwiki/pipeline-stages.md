---
type: concept
title: Pipeline stages and execution flow
description: Ordered stages of scripts/pipeline.py from startup checks through small-list and full-list self-calibration to the final image, including active options and unreachable stages.
tags: [pipeline, stages, execution-flow, self-calibration]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-01087137a0591472ede830d5
    resource: repo://docs/explanation/pipeline-stages.md
  - id: openwiki-source-c16c935ecf1b1e061efd8734
    resource: repo://scripts/pipeline.py
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Pipeline stages and execution flow

`main(o)` in `scripts/pipeline.py` is the authoritative stage sequence ([scripts/pipeline.py](../scripts/pipeline.py#L1421-L2550)). It uses helper functions defined in the same file: `ddf_image()` builds and runs DDFacet commands, `killms_data()` dispatches serial or MPI killMS runs, `smooth_solutions()` merges/smooths solutions, `make_external_mask()`/`make_mask()`/`make_extended_mask()` manage masks, `clusterGA()` produces the direction catalogue, and `mask_dicomodel()` filters sky models ([scripts/pipeline.py](../scripts/pipeline.py#L286-L880)). The narrative overview with diagrams is in [docs/explanation/pipeline-stages.md](../docs/explanation/pipeline-stages.md#L1-L82).

## Startup and preparations

At the start of `main(o)` the pipeline:

1. validates the MS lists for blanks and at least one MS per MPI rank ([scripts/pipeline.py](../scripts/pipeline.py#L1421-L1432));
2. resolves `$$` catalogue paths from `DDF_PIPELINE_CATALOGS` and checks catalogue files exist ([scripts/pipeline.py](../scripts/pipeline.py#L1437-L1455));
3. installs the `SIGUSR1` catcher unless disabled, optionally runs `remove_columns.py`, builds the MPI manager and local lists, and starts `MemMonitor.py`/`IOMonitor.py` plus DDFacet's register ([scripts/pipeline.py](../scripts/pipeline.py#L1457-L1556));
4. clears shared memory, creates the logs directory, checks the data column, and initializes/clears DDFacet caches and imaging-weight columns ([scripts/pipeline.py](../scripts/pipeline.py#L1567-L1652));
5. raises `NotImplementedError` for `redofrom` and for `do_wide` before the normal image path ([scripts/pipeline.py](../scripts/pipeline.py#L1583-L1585), [scripts/pipeline.py](../scripts/pipeline.py#L1671-L1672)).

The remaining flow selects the normal branch when `[inputmodel] basedicomodel` is unset; otherwise it jumps to full-list calibration with the supplied model, mask and image ([scripts/pipeline.py](../scripts/pipeline.py#L1684-L1684), [scripts/pipeline.py](../scripts/pipeline.py#L2119-L2137)).

## First images and directions (normal branch)

- `image_dirin_SSD_init` makes the initial dirty image (`majorcycles=0`); its dirty image seeds `make_external_mask()` (`external_mask.fits`) unless `force_disable_extmask=True` ([scripts/pipeline.py](../scripts/pipeline.py#L1685-L1707)).
- `image_dirin_SSD` is the first deep deconvolution; `make_mask()` on its residual produces `MaskDiffuse.fits` ([scripts/pipeline.py](../scripts/pipeline.py#L1709-L1735)).
- `image_dirin_SSD_m` continues deconvolution with a new mask; `exitafter=initial` stops here ([scripts/pipeline.py](../scripts/pipeline.py#L1738-L1767)).
- `clusterGA()` runs PyBDSF/MakeCatalog and ClusterCat to write `image_dirin_SSD_m.npy.ClusterCat.npy`, unless `clusterfile` supplies directions; `image_dirin_SSD_m_c` then images with facets from those directions, and `exitafter=dirin` stops here ([scripts/pipeline.py](../scripts/pipeline.py#L1770-L1822)).

## Small-list calibration rounds

Unless `skip_di=True`, a direction-independent solve (`DIS0`) runs first with `colname` on `DD_PREDICT` and writes `DATA_DI_CORRECTED`; `image_dirin_SSD_m_c_di` and `image_dirin_SSD_m_c_di_m` follow, with `exitafter=dirin_di` available ([scripts/pipeline.py](../scripts/pipeline.py#L1824-L1902)). Then the direction-dependent rounds alternate `killms_data()` solves and `ddf_image()` images:

- `DDS0` → `image_phase1` (phases only, `exitafter=phase`) → mask and filtered model ([scripts/pipeline.py](../scripts/pipeline.py#L1908-L1962));
- `DDS1` → `image_ampphase1` (amplitudes+phases, `exitafter=ampphase`) → mask and filtered model ([scripts/pipeline.py](../scripts/pipeline.py#L1965-L2001));
- if not `skip_di`: `Predict_DI1` prediction, `DIS1` solve, and `image_ampphase1_di`; `exitafter=ampphase_di` stops after it, and `clearcache_end=True` clears the small-list cache before switching to the full list ([scripts/pipeline.py](../scripts/pipeline.py#L2004-L2082)).

Setting `bootstrap=True` raises `NotImplementedError('Bootstrap not implemented in MPI version')` after `DDS0` ([scripts/pipeline.py](../scripts/pipeline.py#L1924-L1926)). With `skip_di=True`, the `DIS0`, `Predict_DI1`, `DIS1`, `Predict_DDS2`, `DIS2_full` and `_di` image steps do not run ([docs/explanation/pipeline-stages.md](../docs/explanation/pipeline-stages.md#L172-L175)).

## Full-list rounds and final image

A missing `full_mslist` triggers a warning, `summary()` and a stop at this point ([scripts/pipeline.py](../scripts/pipeline.py#L2085-L2088)). Otherwise:

1. `check_imaging_weight` prepares the full-list MSs; rank 0 builds a mask and filtered model from `image_ampphase1_di` when not `skip_di` ([scripts/pipeline.py](../scripts/pipeline.py#L2094-L2137)).
2. `DDS2_full` solves the full list; `Predict_DDS2` + `DIS2_full` run unless `skip_di` ([scripts/pipeline.py](../scripts/pipeline.py#L2139-L2200)).
3. `image_full_ampphase_di` (or `image_full_ampphase` with `skip_di`) makes the first full-band image at `final_robust` with `majorcycles=0`; `exitafter=fullampphase` stops here ([scripts/pipeline.py](../scripts/pipeline.py#L2203-L2238)).
4. A mask at threshold 10 feeds `image_full_ampphase_di_m` (`majorcycles=1`), followed by a mask/filtered model and `DDS3_full` ([scripts/pipeline.py](../scripts/pipeline.py#L2240-L2288)).
5. If `do_very_slow=True`, `DDS3_full_slow` solves the slow component with `uvrange=[uvmin_very_slow, 1000]` and `PreApplySols`; both smoothed solution sets are combined (`[fast, slow]`) for later imaging ([scripts/pipeline.py](../scripts/pipeline.py#L2289-L2310)).
6. If `low_psf_arcsec` is set, the optional low-resolution stage images `image_full_low` (2 major cycles), `image_full_low_im` (1), and `image_full_low_m` (1), creating extended masks between them; `exitafter=fulllow` stops here ([scripts/pipeline.py](../scripts/pipeline.py#L2312-L2404), [docs/explanation/pipeline-stages.md](../docs/explanation/pipeline-stages.md#L177-L191)).
7. The final full-resolution image `image_full_ampphase_di_m.NS` applies the combined DD solutions, one major cycle, with `PredictSettings=("Clean","DD_PREDICT")`; its `.app.restored.fits` and `.int.restored.fits` products are the primary science outputs ([scripts/pipeline.py](../scripts/pipeline.py#L2422-L2445), [docs/reference/output-products.md](../docs/reference/output-products.md#L10-L21)).

## After the final image

The offset-correction block runs only if `[offsets] method` is set, calling `offsets.py` and `ddf_shift` (which fails on this branch because `facet-offset.txt` is not created) ([scripts/pipeline.py](../scripts/pipeline.py#L2447-L2471), [docs/explanation/pipeline-stages.md](../docs/explanation/pipeline-stages.md#L203-L209)). `spectral_restored` and `polcubes` raise `NotImplementedError` ([scripts/pipeline.py](../scripts/pipeline.py#L2474-L2491)). `main()` then stops the monitors, prints `Successfully ran ddf-pipeline`, and returns; code after the return—Stokes V, dynamic spectra, MS compression, `summary.txt`, and the end-of-run cache clear—is never reached in a normal run ([scripts/pipeline.py](../scripts/pipeline.py#L2538-L2550), [docs/explanation/pipeline-stages.md](../docs/explanation/pipeline-stages.md#L211-L221)).

See [Self-calibration loop](self-calibration-loop.md) for how the solves and images relate scientifically, [Restart, state and failure handling](restart-and-state.md) for skip/restart semantics, and [Data preparation, outputs and run directories](data-and-products.md) for file layouts.
