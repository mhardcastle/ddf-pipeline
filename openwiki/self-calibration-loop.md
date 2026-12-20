---
type: concept
title: Direction-dependent self-calibration loop
description: How ddf-pipeline alternates DDFacet imaging and killMS calibration, passes masks, models, solutions and MS columns between them, and why the loop has its fixed structure.
tags: [self-calibration, ddfacet, killms, masks, solutions]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-27fd6ccfefc3b21be9aa9088
    resource: repo://docs/explanation/driving-ddfacet-and-killms.md
  - id: openwiki-source-8e87d2ddad2613c24ff78050
    resource: repo://docs/explanation/masks.md
  - id: openwiki-source-736a36211755baa29d70d4c9
    resource: repo://docs/explanation/self-calibration-loop.md
  - id: openwiki-source-c16c935ecf1b1e061efd8734
    resource: repo://scripts/pipeline.py
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Direction-dependent self-calibration loop

ddf-pipeline performs no imaging or calibration itself: it builds command lines, runs **DDFacet** (`DDF.py`, `MakeMask.py`, `MakeCatalog.py`, `ClusterCat.py`, `MaskDicoModel.py`) and **killMS** (`kMS.py`, `MergeSols.py`, `SmoothSols.py`, `InterpSols.py`), and passes their products between steps ([docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L5-L8)). The loop fixes grants while solving for sky (imaging/deconvolution) and fixes sky while solving for gains (calibration), carrying `CurrentBaseDicoModelName` and `CurrentDDkMSSolName` from one stage to the next ([docs/explanation/self-calibration-loop.md](../docs/explanation/self-calibration-loop.md#L24-L35)).

## Driving the programs

`ddf_image` and `killms_data_serial` build arguments from the parset and installed tools' default parsets, start each program as a child, and trust only its exit status. Serial commands run through a shell with `env DDF_FORCE_NOT_USE_MPI=1`; non-zero status triggers shared-memory cleanup and raises a fatal error. A `kMS.py` failure after workers start can instead leave the pipeline waiting forever, so check logs for `Traceback`/`exception raised` ([docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L16-L33)).

`ddf_image` selects the DDFacet output mode from `PredictSettings`:

- default/`None` → `--Output-Mode=Clean` (deconvolve only);
- `("Clean","DD_PREDICT")` → deconvolve and predict the model into the `DD_PREDICT` column;
- `("Predict","DD_PREDICT")` → prediction only, writing `_has_predicted_OK.<name>.info` ([docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L92-L104)).

Imaging arguments pass masks, initial sky models (`--Predict-InitDicoModel`), solutions to apply (`--DDESolutions-DDSols`), robust weighting, restoring beam, auto-mask thresholds and cache-reuse flags (`reuse_psf`, `reuse_dirty`). Cache options are added only when `<cache>/PSF`, `<cache>/Dirty` or `<cache>/LastResidual` exists ([docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L35-L104)).

## Calibration solves and solution smoothing

`killms_data_serial` runs `kMS.py` once per MS; residual clipping happens inside `kMS.py` with `--ClipTh 10.0` (constant `KMS_CLIP_TH`), not via a separate `ClipCal.py` step ([docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L106-L111), [scripts/pipeline.py](../scripts/pipeline.py#L73-L73)). Two solve families are used:

- **Direction-dependent** (`DDS*`): `SolverType=KAFCA`, scalar gains, one solution per station and direction, with `--DicoModel` (masked sky model), optional `--EvolutionSolFile` from previous solutions, and a fixed `CovQ`/interval schedule (`DDS0`/`DDS1` `CovQ=0.02`, later solves `0.1`; `DDS3_full_slow` uses `dt_very_slow` and `PreApplySols`) ([docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L113-L132), [docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L158-L166)).
- **Direction-independent** (`DIS0`, `DIS1`, `DIS2_full`): `SolverType=CohJones`, `PolMode=IFull` (four complex numbers per station), `--SkyModelCol=DD_PREDICT` and `--OutCol=DATA_DI_CORRECTED`. `--NChains` is `NCPU_killms//4`, so `NCPU_killms < 4` breaks DI solves ([docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L134-L146)).

With `smoothing=True`, `MergeSols.py` combines one observation's per-MS solutions across the band and `SmoothSols.py` fits them (`smoothingtype`, default `TEC,PolyAmp`: TEC phase model and polynomial amplitudes). `DDS3_full_slow` is merged but not smoothed; the final image applies `[DDS3_full_smoothed, DDS3_full_slow_merged]`. Merging requires a regular frequency grid and at least two solution files ([docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L176-L185)).

## Masks and model filtering

A mask tells deconvolution where sources may be placed; because calibration treats the current model as true, masks keep false sources from being locked in ([docs/explanation/masks.md](../docs/explanation/masks.md#L5-L8)). Each `DDF.py` call may receive an automatic mask (`--Mask-Auto=1 --Mask-SigTh=<n>`), an external mask (`--Mask-External=<file>`), or both; `MakeMask.py --RestoredIm=<image> --Th=<thresh> --Box=50,2` writes the image mask `--Th` times the local noise ([docs/explanation/masks.md](../docs/explanation/masks.md#L19-L42)).

- The external mask is built from the first dirty image plus TGSS catalogue sources (`tgss`, `tgss_flux`, `tgss_radius`), a ds9 `region`, an `external_fits_mask`, and surviving extended-mask pieces; setting `force_disable_extmask=True` skips all external-mask content and prevents an empty-mask failure ([docs/explanation/masks.md](../docs/explanation/masks.md#L43-L60)).
- After the first deep image, `MakeMask.py` on its residual creates `MaskDiffuse.fits`, polygons for `ClusterCat.py`, `Noise.fits` and `Noise.mean.fits`; with `use_maskdiffuse=True` the diffuse mask joins the external mask ([docs/explanation/masks.md](../docs/explanation/masks.md#L62-L76)).
- `make_extended_mask` marks islands in low-resolution images and writes `*-mask-low.fits`/`*-mask-high.fits`; `rmsfacet=True` computes per-facet noise and can hang in `get_rms_map3` ([docs/explanation/masks.md](../docs/explanation/masks.md#L78-L86)).
- `MaskDicoModel.py` removes sky-model components outside the current mask and produces the `*_masked.DicoModel` used by subsequent calibrations and images ([docs/explanation/masks.md](../docs/explanation/masks.md#L88-L99), [scripts/pipeline.py](../scripts/pipeline.py#L905-L922)).

Thresholds come from `[masking] thresholds` (defaults `[15,10,10,5]`; LoTSS parsets often use `[15,5,5,5]`), with fixed thresholds in later masks and low-resolution stages; the sequence of masks and filtered models through a run is tabulated in [docs/explanation/masks.md](../docs/explanation/masks.md#L101-L123).

## Why the loop is shaped this way

Absorption is the central risk: if the model misses a real source, amplitude/phase gains can bend to match its data, removing it from corrected visibilities so later images never recover it ([docs/explanation/self-calibration-loop.md](../docs/explanation/self-calibration-loop.md#L36-L49)). Defences built into the sequence are:

- **smoothing** gains (TEC/polynomial models) and using longer solution intervals (`dt_very_slow`) to reduce free parameters; most LoTSS parsets turn normalisation off (`normalize=['None','None','None']`) and rely on smoothing;
- **trusting only masked model components** via mask filtering from `image_phase1` onward;
- **applying phases before amplitudes** (`image_phase1` applies `P`, `image_ampphase1` applies `AP`);
- **using a small MS list early** and the full list only for late rounds ([docs/explanation/self-calibration-loop.md](../docs/explanation/self-calibration-loop.md#L50-L117)).

There is no convergence test or adaptive round count: `main()` executes a fixed sequence and relies on external quality checks after the run ([docs/explanation/self-calibration-loop.md](../docs/explanation/self-calibration-loop.md#L132-L141)).

## State passed between programs

The pipeline passes `<image>.DicoModel`, image masks, `*_masked.DicoModel`, `ClusterCat.npy` and solution files between programs, and passes data through MS columns: `IMAGING_WEIGHT` (initialised by `check_imaging_weight`, updated by killMS), `DD_PREDICT` (written by DDFacet prediction, read by DI killMS) and `DATA_DI_CORRECTED` (written by DI killMS, read by DDFacet/killMS) ([docs/explanation/driving-ddfacet-and-killms.md](../docs/explanation/driving-ddfacet-and-killms.md#L187-L205)). Incorrect zero-filled columns and stale products can make restarts misleading; see [Restart, state and failure handling](restart-and-state.md). Configuration keys that tune these steps are described in [Configuration, parsets and options](configuration.md), and the exact stage order in [Pipeline stages and execution flow](pipeline-stages.md).
