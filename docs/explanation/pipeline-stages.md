# What the pipeline does

*[All explanations](README.md) · [ddf-pipeline](../README.md)*

Follows `main()` in `scripts/pipeline.py` from first line to last: each stage,
why it comes there, which options gate it, and which files link it to the
next. For the reasoning behind the loop, read [The self-calibration
loop](self-calibration-loop.md).

## The big picture

An image needs a sky model; the model needs a good image. The pipeline climbs
in steps: each image improves the sky model, each model improves the
*calibration solutions*, each set of solutions improves the next image.

Early steps use a *small list* of Measurement Sets (MSs), about one in four,
because each step is costly. Late steps use the *full list*.

Two calibration kinds alternate:

- **Direction-independent** (`DIS0`, `DIS1`, `DIS2_full`): one correction per
  station for the whole sky.
- **Direction-dependent** (`DDS0`, `DDS1`, `DDS2_full`, `DDS3_full`,
  `DDS3_full_slow`): one correction per station and *direction* (a sky region
  treated as one).

```mermaid
flowchart TD
    a["image_dirin_SSD_init: dirty image"] -->|"external_mask.fits"| b["image_dirin_SSD: deconvolution"]
    b -->|"DicoModel, mask, MaskDiffuse"| c["image_dirin_SSD_m"]
    c -->|"image, catalogue"| d["clusterGA: directions"]
    d -->|"ClusterCat.npy"| e["image_dirin_SSD_m_c, with facets"]
    e -->|"column DD_PREDICT"| f["kMS.py: DIS0"]
    f -->|"column DATA_DI_CORRECTED"| g["image_dirin_SSD_m_c_di, then _di_m"]
    g -->|"DicoModel"| h["kMS.py: DDS0"]
    h -->|"DDS0_smoothed"| i["image_phase1"]
    i -->|"masked DicoModel"| j["kMS.py: DDS1"]
    j -->|"DDS1_smoothed"| k["image_ampphase1"]
    k -->|"DD_PREDICT from Predict_DI1"| l["kMS.py: DIS1"]
    l -->|"DATA_DI_CORRECTED"| m["image_ampphase1_di"]
    m -->|"masked model, full list"| n["kMS.py: DDS2_full"]
    n -->|"DD_PREDICT from Predict_DDS2"| o["kMS.py: DIS2_full"]
    o -->|"DATA_DI_CORRECTED"| p["image_full_ampphase_di, then _di_m"]
    p -->|"masked model"| q["kMS.py: DDS3_full, DDS3_full_slow"]
    q -->|"both sets"| r["image_full_low, if asked"]
    q -->|"both sets"| s["image_full_ampphase_di_m.NS: final image"]
```

## Preparations

Before any image, `main()`:

1. **Checks startup lists.** `utils/startup_checks.py` validates that both MS
   lists exist, have no blank entries, and hold at least as many MS entries as
   MPI ranks; otherwise prints `Configuration error` and exits 2.
2. **Expands catalogues.** Replaces `$$` in `tgss` and `catalogues` with
   `DDF_PIPELINE_CATALOGS`, and stops if a named catalogue file is missing.
3. **Installs the signal handler.** With `catch_signal=True` (default), a
   `Catcher` treats `SIGUSR1` as a stop request at the next step.
4. **Removes columns** if `remove_columns=True` runs
   `remove_columns.py` on the full list.
5. **Builds `mpi_manager`.** Every rank creates its lists; per-node lists are
   written as `local_<host>@<rank>_mslist.txt` and `..._fullmslist.txt`.
6. **Sets the monitor directory.** If `[control] monitor_dir` is set, exports
   `DDF_MONITOR_DIR` (created if missing); default is `$HOME`.
7. **Starts the monitors** (`MemMonitor.py`, `IOMonitor.py`; both from
   DDFacet) and DDFacet's `ClassRegister`, which writes CSV records of step
   start/stop.
8. **Checks the data column.** `checkColName` checks `[data] colname` on the
   first MS of the small list before any column is added.
9. **Clears shared memory** with `CleanSHM.py`, and creates `logs/`.
10. **Stops on `redofrom`** (`NotImplementedError`).
11. **Clears DDFacet caches** and calls `check_imaging_weight`, which adds
    `IMAGING_WEIGHT`, `MODEL_DATA` and `CORRECTED_DATA` (all zeros) to an MS
    lacking `IMAGING_WEIGHT`. Caches are cleared again if `clearcache` or new
    columns.
12. **Runs `redo_DI`** if set, then stops on `do_wide` with
    `NotImplementedError`.
13. **Chooses the branch.** If `basedicomodel` is unset, the normal path runs.
    If set, the run jumps to the full-list rounds with the supplied model,
    mask and directions.

## First images

No direction-dependent correction yet; images use `[image] robust`,
`psf_arcsec`, and the first entries of `apply_weights` and `thresholds`.
`SSD` is the deconvolution algorithm; the PSF is the point-spread function.

- **`image_dirin_SSD_init`**: `majorcycles=0`, a dirty image. Its
  `dirty.fits` gives the external mask shape; caches keep PSF and dirty image
  for the next step.
- **The external mask**: `make_external_mask` writes `external_mask.fits`
  from `tgss`, `region`, `external_fits_mask`; skipped with
  `force_disable_extmask=True` ([Masks](masks.md)).
- **`image_dirin_SSD`**: first deep deconvolution, one major cycle, inside the
  external mask and an automatic mask at `thresholds[0]` (default 15).
- **The diffuse mask**: `MakeMask.py` on the residual makes
  `MaskDiffuse.fits` (`--OutMaskExtended`), merged into the external mask if
  `use_maskdiffuse`; a second `MakeMask.py` on the restored image makes the
  next image's mask.
- **`image_dirin_SSD_m`**: two more major cycles from the previous model,
  inside the new mask. `exitafter=initial` stops here.

## The directions

`clusterGA` makes the direction catalogue unless `clusterfile` gives one.
`MakeCatalog.py` runs PyBDSF on `image_dirin_SSD_m.app.restored.fits` at
`clustering_threshold`; `ClusterCat.py` groups sources into `ndir` directions
with a genetic algorithm and writes `image_dirin_SSD_m.npy.ClusterCat.npy`
(with `use_maskdiffuse`, diffuse polygons go to it). Fewer sources than `ndir`
stops with `There are less sources than clustering directions`.
`clusterGA` skips if its file exists, and `MakeCatalog.py` reuses its
catalogue, so changing `clustering_threshold` requires deleting both.

**`image_dirin_SSD_m_c`** images again with both image and model cut by
`--Facets-CatNodes`; the directions become facets. It predicts its model into
`DD_PREDICT` for the first calibration. `exitafter=dirin` stops here.

## First direction-independent calibration

Runs unless `skip_di=True`. It corrects residual errors of the earlier
catalogue-based calibration before direction-dependent work.

- **`DIS0`**: `kMS.py` with solver `CohJones`, in mode `di_cal_mode`, against
  `DD_PREDICT`, writing `DATA_DI_CORRECTED`; from now `colname` is that.
  Residual clipping is inside `kMS.py` (`--ClipTh 10`); `ClipCal.py` is not
  called.
- **`image_dirin_SSD_m_c_di`** (`majorcycles=0`) and
  **`image_dirin_SSD_m_c_di_m`** (one major cycle). `exitafter=dirin_di` stops
  after the mask.

## Rounds on the small list

Each round is a solve, an image and a mask.

- **`DDS0`**: first DD solve, with `dt_slow`, `CovQ=0.02` and `NIterKF[1]`.
  `smooth_solutions` merges and smooths it unless `smoothing=False`.
  `bootstrap=True` raises `NotImplementedError` here.
- **`image_phase1`**: applies phases only (`apply_sols[0]='P'`), two major
  cycles. `exitafter=phase` stops here. Mask and filtered model
  (`mask_dicomodel`) follow.
- **`DDS1`**: solves again from the filtered model and `--EvolutionSolFile`
  `DDS0_smoothed`.
- **`image_ampphase1`**: applies amplitudes and phases (`'AP'`).
  `exitafter=ampphase` stops here; mask and filtered model follow.
- **`Predict_DI1` + `DIS1`** (unless `skip_di`): predict the model with the
  solutions applied into `DD_PREDICT`, then solve on the original column
  `o['colname']`, rewriting `DATA_DI_CORRECTED`. `UpdateWeights=1` updates
  imaging weights from residuals.
- **`image_ampphase1_di`**: image the corrected data. `exitafter=ampphase_di`
  stops here. If `clearcache_end`, the small-list cache is cleared.

## Rounds on the full list

`check_imaging_weight` prepares the full-list MSs; `colname` returns to the
original column. A mask and filtered model of `image_ampphase1_di` start
`image_ampphase1_di_masked`.

- **`DDS2_full`**: solves all full-list MSs, `CovQ=0.1`, `NIterKF[4]`.
- **`Predict_DDS2` + `DIS2_full`**: predict and solve again on the full list.
- **`image_full_ampphase_di`**: first full-band image, `majorcycles=0`,
  `final_robust`, `final_psf_arcsec`, smooth beam (`--Beam-Smooth=1`).
  `exitafter=fullampphase` stops here. A mask at fixed threshold 10 leads to
  **`image_full_ampphase_di_m`** (one major cycle, `thresholds[2]`), then a
  mask and filtered model.
- **`DDS3_full`**: solves all MSs at `dt_fast`.
- **`DDS3_full_slow`**: if `do_very_slow=True`, solves on `[uvmin_very_slow,
  1000]` at `dt_very_slow` (43.63 min) for what `DDS3_full` left
  (`--PreApplySols`), merged with outlier clipping `sigma_clip`, not smoothed.
  Both sets are then applied together.

With `skip_di=True`, `DIS0`, `Predict_DI1`, `DIS1`, `Predict_DDS2`,
`DIS2_full` and the `_di` images do not run; `image_ampphase1` takes the place
of `image_ampphase1_di`, full-band images lose `_di`, and `colname` stays the
original column.

## Low-resolution images

Runs only if `low_psf_arcsec` is set. Baselines above
`2.5*206.0/low_psf_arcsec` km are cut. It starts from an empty model and makes
three images with masks between:

| Image | Major cycles | Auto mask | Starts from |
| --- | --- | --- | --- |
| `image_full_low` | 2 | 5 | nothing |
| `image_full_low_im` | 1 | 5 | model of `image_full_low` |
| `image_full_low_m` | 1 | 4 | model of `image_full_low_im` |

`make_extended_mask` finds islands over 1,500 pixels in `image_full_low_im`
and writes `full-mask-low.fits` and `full-mask-high.fits`.
`exitafter=fulllow` stops after this stage.

## Final image

**`image_full_ampphase_di_m.NS`** has this name whatever `skip_di` says. It
applies `DDS3_full_smoothed` and `DDS3_full_slow_merged` together, one major
cycle, inside the last mask, from the last filtered model. `.app.restored.fits`
is apparent brightness; `.int.restored.fits` is corrected for the primary
beam. The final model is predicted into `DD_PREDICT`.

## After the final image

Unsupported in this branch:

| Stage | Gate | What happens |
| --- | --- | --- |
| Astrometric correction | `method` | `offsets.py` fits offsets; `ddf_shift` fails because `facet-offset.txt` is not written |
| Frequency-band images | `spectral_restored` | `NotImplementedError` |
| Polarisation cubes | `polcubes` | `NotImplementedError` |

`main()` then stops the monitors, prints `Successfully ran ddf-pipeline` and
returns. Code after the return cannot run: Stokes V, dynamic spectra, MS
archiving, `summary.txt`, and the final cache clear. A normal run therefore
has no `summary.txt` and keeps its full-list caches; delete them yourself.

The unreachable code (from [Tasse et al. 2021](https://doi.org/10.1051/0004-6361/202038804),
section 3.4) would make band images at `centralfreqs`, dirty Stokes Q/U cubes
at low and very low resolution, dirty Stokes I/V images per observation
(`stokesv`), dynamic spectra with `ms2dynspec.py`, Dysco archives through
`archivems.sh`, `summary.txt`, and the final cache clear. `polcubes` would
compress cubes with `fpack` (`compress_polcubes`, `fpack_q`).

## Measured results

A complete run with default calibration options on one simulated field: 40
stations, 16 minutes, 7 MSs, 30 sources in 5 groups, errors about 47° in phase
and 11 % in amplitude, 720-pixel images of 30″, beam 240″, no beam model, no
external mask, directions from `clusterfile`.

| Image | Peak (Jy/beam) | Noise (mJy/beam) | Dynamic range |
| --- | --- | --- | --- |
| `image_dirin_SSD_m` | 1.717 | 32.74 | 52 |
| `image_dirin_SSD_m_c_di_m` | 2.096 | 22.85 | 92 |
| `image_phase1` | 2.133 | 14.74 | 145 |
| `image_ampphase1` | 2.289 | 15.33 | 149 |
| `image_ampphase1_di` | 2.338 | 12.95 | 180 |
| `image_full_ampphase_di_m` | 3.077 | 9.93 | 310 |
| `image_full_ampphase_di_m.NS` | 3.072 | 10.05 | 306 |
| same data with no errors, imaged directly | 2.996 | 0.65 | 4,637 |

The first image loses 43 % of the peak; the final image recovers it. Noise
falls threefold, dynamic range rises sixfold. The last row is a comparison,
not a floor: its noise depends on how deconvolution stops. The run is a fixed
sequence of rounds; nothing in its output says whether the result is good
([Check the quality](../how-to/quality-checks.md)).

### The same data with the survey values

A second run changed four options together, leaving out the low-resolution
stage:

| Option | Default | Second run |
| --- | --- | --- |
| `normalize` | `['BLBased','BLBased','SumBLBased']` | `['None','None','None']` |
| `NIterKF` | `[1,1,1,1,6,1,6]` | `[6,6,6,6,6,6,6]` |
| `thresholds` | `[15,10,10,5]` | `[15,5,5,5]` |
| `uvmin` (`solutions`) | `None` | `0.1` |

| Image | Noise first / second (mJy/beam) | Dynamic range first / second |
| --- | --- | --- |
| `image_dirin_SSD_m` | 32.74 / 32.73 | 52 / 52 |
| `image_dirin_SSD_m_c_di_m` | 22.85 / 23.03 | 92 / 91 |
| `image_phase1` | 14.74 / 13.74 | 145 / 158 |
| `image_ampphase1` | 15.33 / 7.99 | 149 / 287 |
| `image_ampphase1_di` | 12.95 / 8.37 | 180 / 285 |
| `image_full_ampphase_di_m` | 9.93 / 2.27 | 310 / 1,325 |
| `image_full_ampphase_di_m.NS` | 10.05 / 1.31 | 306 / 2,299 |

The runs part at `image_ampphase1` (first amplitude image); the final noise is
about 8× lower, twice the no-errors image. So defaults can stop far short of
the same code with these values. Start real work from a survey parset
([Start from the LoTSS parsets](../how-to/lotss-parsets.md)). Caveats: four
values changed at once; deconvolution is random; one simulated field. The
second run took 99 min against 81; extra time went into the last two images
(masks at 5σ instead of 10σ; 11 and 10 islands against 3 and 2). `NIterKF`
reaches only `DDS0` and `DDS1`; the other solves already had 6, and DI solves
use `CohJones` (ignores it).

## Related

- [The self-calibration loop](self-calibration-loop.md)
- [Masks](masks.md)
- [Driving DDFacet and killMS](driving-ddfacet-and-killms.md)
- [Restart logic](restart-logic.md)
- [Options](../reference/options.md), [Output products](../reference/output-products.md)
- [LoTSS context](lotss-context.md)
