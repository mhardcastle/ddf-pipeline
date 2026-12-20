# Options of `pipeline.py`

*[All reference pages](README.md) · [ddf-pipeline](../README.md)*

Every option of `utils/parset.py` as parsed for `pipeline.py` (129 options
including the ones only `pipeline_noWriteCol.py` reads). Each table gives
type, default, real effect and whether a normal `pipeline.py` run acts on it.

## Reading an entry

Columns: Option, Type (`int`, `float`, `bool`, `str`, `list`), Default, What
it does, State.

| State | Meaning |
| --- | --- |
| `active` | Code reachable in `pipeline.py` acts on it |
| `no effect` | Nothing reachable in `pipeline.py` acts on it |
| `raises` | Setting it stops the run at the point named |
| `noWriteCol` | Read only by `scripts/pipeline_noWriteCol.py` (streaming driver) |

A `raises` option is accepted by the parser without a word, so the error comes
only when the run reaches that point. An unknown parset option is ignored; an
unknown command-line option stops the program.

Recurring notions: the **small list** (`mslist`) serves early self-calibration
and the **full list** (`full_mslist`) the final images. **Solution sets**:
`DIS0`, `DIS1`, `DIS2_full` are direction-independent; `DDS0`, `DDS1`,
`DDS2_full`, `DDS3_full`, `DDS3_full_slow` direction-dependent. Baseline
lengths are in kilometres and intervals in minutes unless stated.

## How options are given

`pipeline.py` takes any mixture of parsets and command-line options, e.g.
`pipeline.py a.cfg b.cfg --solutions-dt_slow=2`.

- **Order:** later parset overrides earlier; command line overrides all.
- **Syntax:** parset `[section]` + `name=value`; command line
  `--section-name=value`.
- **Case:** section names case-sensitive (`[Solutions]` silently ignored);
  parset option names case-insensitive (`NDIR=9`); command-line names
  case-sensitive (`--solutions-nchansols=4` → `Option ... does not exist!`).
- **Unknown names:** ignored in parsets; exit 2 on command line.
- **Malformed command-line:** `--control-restart`/`--help` prints `Cannot
  parse option ...` and continues; `-h` is taken as a parset name. Run
  `pipeline.py` alone for the option list (exit 1).
- **Repeats:** duplicate option in a section or section in a file raises
  `DuplicateOptionError`/`DuplicateSectionError`.
- **Booleans:** `1/yes/true/on`, `0/no/false/off` (any case), else `ValueError`.
- **`None`:** str `None` → Python `None`; int/float cannot be `None` in a file.
- **Lists** use Python `eval`; **comments** start a line (`#`/`;`); a trailing
  comment stays (list ignores it, string keeps it, number raises).
- **Catalogue paths:** `$$` in `tgss`/`catalogues` means
  `DDF_PIPELINE_CATALOGS`; missing files are checked even when the stage is
  off.
- **Dictionary keys:** duplicate names across sections get a prefix
  (`solutions_uvmin`, `image_uvmin`, `solutions_robust`, `image_robust`).

## Section `machine`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `NCPU_DDF` | int | `getcpus()` | Cores for `DDF.py` (`--Parallel-NCPU`) and `ClusterCat.py` | active |
| `NCPU_killms` | int | `getcpus()` | Cores for `kMS.py`, `SmoothSols.py`, `InterpSols.py`; must be ≥4 for DI solves | active |

`getcpus()` returns the line count of `PBS_NODEFILE` if present, else the
process affinity count. Below 4, DI solves ask for `NCPU_killms//4` chains
(0) and `kMS.py` stops with `NameError: name 'stop' is not defined`.

## Section `data`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `mslist` | str | `None` | Small MS list, one per line, no blanks; required | active |
| `full_mslist` | str | `None` | Full MS list; required in this branch | active |
| `colname` | str | `CORRECTED_DATA` | MS column holding the data; first MS of small list must have it | active |
| `chunk_hours` | float | `0` | If >0, `DDF.py` reads data in spans of this many hours | active |

Startup validates both lists: exist, no blank entries, at least one MS per MPI
rank (`utils/startup_checks.py`). `full_mslist=None` later stops with
`TypeError` (an `MSSet` is created from it). The `colname` test checks one MS
and can pass on a zero column ([Restart logic](../explanation/restart-logic.md)).

## Section `solutions`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `ndir` | int | `45` | Directions made by `ClusterCat.py` (`--NCluster`) | active |
| `SolsDir` | str | `SOLSDIR` | Solution directory `<SolsDir>/<MS>/killMS.<set>.sols.npz` | active |
| `NChanSols` | int | `None` | Solutions per MS in frequency for DD solves; `None` means 1 | active |
| `dt_slow` | float | `1.0` | Solution interval for `DDS0`, `DDS1`, `DDS2_full` | active |
| `do_very_slow` | bool | `True` | Run `DDS3_full_slow` | active |
| `sigma_clip` | float | `5.0` | Outlier threshold of `MergeSols.py` for `DDS3_full_slow` | active |
| `dt_very_slow` | float | `43.63` | Interval of `DDS3_full_slow` | active |
| `dt_di` | float | `None` | Interval of DI solves; `None` computes from data | active |
| `dt_fast` | float | `0.5` | Interval of `DDS3_full` | active |
| `di_cal_mode` | str | `IFull` | `--PolMode` of DI solves: `Scalar`, `IDiag` or `IFull` | active |
| `LambdaKF` | float | `0.5` | `--LambdaKF` of every `kMS.py` | active |
| `NIterKF` | list | `[1,1,1,1,6,1,6]` | `--NIterKF` for seven solves | active |
| `normalize` | list | `['BLBased','BLBased','SumBLBased']` | `--DDESolutions-GlobalNorm` of images | active |
| `uvmin` | float | `None` | Shortest baseline used in calibration (km); `None` = 0 | active |
| `uvmin_very_slow` | float | `0.5` | Shortest baseline of `DDS3_full_slow` | active |
| `wtuv` | float | `None` | If set, baselines below `uvmin` are kept with this weight (`--WTUV`) | active |
| `robust` | float | `None` | Passed as `--Weighting`/`--Robust`, which killMS ignores | no effect |
| `smoothing` | bool | `True` | Merge and smooth solutions of `DDS0`–`DDS3_full` | active |
| `smoothingtype` | str | `TEC,PolyAmp` | `--InterpMode` of `SmoothSols.py` | active |
| `kms_serial_chunk_load` | bool | `False` | Run killMS with `KMS_SERIAL_CHUNK_LOAD=1` (chunks loaded in the main process between solves) | noWriteCol |
| `ThSolve` | float | `0.0` | `kMS.py --ThSolve` for DD solves: directions whose apparent model flux is below `ThSolve` × brightest are not solved (J=1, masked); 0 disables | noWriteCol |
| `apply_sols` | list | `['P','AP','AP','AP','AP','AP','AP']` | Which part of solutions each image applies | active |

`NChanSols` detail: `None` means one solution per MS in frequency for `DDS0`,
`DDS1`, `DDS2_full`; `DDS3_full` and `DDS3_full_slow` always use one.
Direction-independent solves ignore it; `give_dt_dnu` computes the channel
and time steps from the data. An interval that is not a whole number of time
steps can stop/hang `kMS.py` (e.g. `dt_slow=0.14` on 8-s steps).

**`robust`** changes nothing in a solve: killMS receives `--Weighting Natural`
or `--Weighting Briggs --Robust=...`, but its code using them is commented out
(`CalcWeigths` in `ClassChunkServer.py`); weights come from `IMAGING_WEIGHT`
(`--WeightInCol`).

**`wtuv`** turns the hard baseline cut into down-weighting: with `wtuv` set,
`kMS.py` gets `--WTUV` and `--WeightUVMinMax`; otherwise `--UVMinMax` drops
short baselines.

**`smoothing=False`** leaves raw solutions in use and writes no merged/smoothed
file. `DDS3_full_slow` is always merged and never smoothed.

**`NIterKF`** entries, in solve order: 0 `DIS0`, 1 `DDS0`, 2 `DDS1`,
3 `DIS1`, 4 `DDS2_full`, 5 `DIS2_full`, 6 `DDS3_full`. Only KAFCA uses it;
DI solves (`CohJones`) leave `--NIterLM` at 7. `DDS3_full_slow` has no entry
(fixed 6). Fewer than seven entries raises `IndexError`.

**`normalize`**: index 0 = `image_phase1`, `image_ampphase1`, `Predict_DI1`,
`image_ampphase1_di`, `Predict_DDS2`; 1 = full-list images (and `_di`-less
names); 2 = `image_full_low*`. A value starting `Abs` gets prefix `Mean`;
`None` disables normalisation.

**`apply_sols`** (`P` = phases, `AP` = amplitudes and phases): 0
`image_phase1`; 1 `image_ampphase1`; 2 `Predict_DI1`; 3 `image_ampphase1_di`;
4 `Predict_DDS2`; 5 `image_full_ampphase_di`, `_di_m`; 6 low-resolution images
and `image_full_ampphase_di_m.NS`.

## Section `image`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `do_wide` | bool | `False` | Raises `NotImplementedError` before first image | raises |
| `wide_imsize` | int | `10000` | Wide-field subtraction image size (cannot run) | no effect |
| `wide_cell` | float | `10.0` | Wide-field pixel size (arcsec) | no effect |
| `wide_robust` | float | `-0.2` | Wide-field robustness | no effect |
| `wide_psf_arcsec` | float | `45.0` | Wide-field restoring beam | no effect |
| `imsize` | int | `20000` | Image size in pixels (`--Image-NPix`) | active |
| `cellsize` | float | `1.5` | Pixel size in arcsec (`--Image-Cell`) | active |
| `robust` | float | `-0.15` | Robustness of small-list images and `Predict_DDS2` | active |
| `wmax` | float | `50000.0` | Largest w (m): `--CF-wmax` and `kMS.py --wmax` | active |
| `deconv_mode` | str | `SSD` | Deconvolution algorithm (`--Deconv-Mode`) | active |
| `final_robust` | float | `-0.5` | Robustness of full-list images | active |
| `psf_arcsec` | float | `12.0` | Restoring beam of small-list images and `Predict_DDS2` | active |
| `final_psf_arcsec` | float | `6.0` | Restoring beam of full-list images | active |
| `final_psf_minor_arcsec` | float | `None` | Final beam minor axis; needs `final_psf_pa_deg` | active |
| `final_psf_pa_deg` | float | `None` | Final beam position angle (degrees) | active |
| `final_rmsfactor` | float | `1.0` | `--Deconv-RMSFactor` of `image_full_low_m` | active |
| `low_psf_arcsec` | float | `None` | Beam of low-resolution images; `None` skips the stage | active |
| `low_robust` | float | `-0.2` | Low-resolution robustness | active |
| `low_cell` | float | `4.5` | Low-resolution pixel size (arcsec) | active |
| `low_imsize` | int | `None` | Low-resolution image size; `None` keeps the same field | active |
| `vlow_psf_arcsec` | float | `None` | Beam of very-low-resolution cubes (cannot run) | no effect |
| `vlow_robust` | float | `-0.2` | Very-low-resolution robustness | no effect |
| `vlow_cell` | float | `50.0` | Very-low-resolution pixel size | no effect |
| `vlow_imsize` | int | `500` | Very-low-resolution size | no effect |
| `do_decorr` | bool | `True` | `--RIME-DecorrMode=FT` | active |
| `HMPsize` | int | `10` | `--GAClean-MinSizeInit` | active |
| `flux_threshold` | float | `0` | `--Deconv-FluxThreshold` (Jy) | active |
| `nfacets_di` | int | `11` | `--Facets-NFacets` of every `DDF.py` | active |
| `facets_diammax` | float | `1.5` | `--Facets-DiamMax` of every `DDF.py` | active |
| `uvmin` | float | `0.1` | Shortest baseline used in imaging (km) | active |
| `uvmax` | float | `1000.0` | Longest baseline in imaging (km) | active |
| `apply_weights` | list | `[False, True, True, True]` | Whether images use `IMAGING_WEIGHT`; 3 entries read | active |
| `use_weightspectrum` | bool | `False` | Use `WEIGHT_SPECTRUM` when not using `IMAGING_WEIGHT` | active |
| `clusterfile` | str | `None` | Direction catalogue in place of clustering | active |
| `centralfreqs` | list | `[128.0, 143.7, 160.2]` | Band centres of band images (cannot run) | no effect |
| `use_splitisland` | bool | `False` | Pass `--SSDClean-MaxIslandSize` | active |
| `splitisland_size` | float | `100` | Value of `--SSDClean-MaxIslandSize` | active |
| `ga_island_size` | str | `None` | `--SSD3-GAIslSize=[min,max]` if DDFacet knows it; larger islands keep their initial model | active |
| `BeamModel` | str | `LOFAR` | Beam model (`--Beam-Model`; `--BeamMode` in DD solves) | active |
| `AutoFlagNyquist` | bool | `False` | Pass `--Selection-AutoFlagNyquist 1` | active |
| `light_io` | bool | `False` | Intermediate images only: keep caches in `/dev/shm` (`--Cache-Remnant`) and skip residual cache writes | noWriteCol |
| `mask_from_mfs` | bool | `True` | Save the MFS restored image (`[f]`) and build masks/clustering catalogues from it | noWriteCol |

`nfacets_di`/`facets_diammax` are passed to every `DDF.py`, though described
for first images; once a cluster file exists `--Facets-CatNodes` sets facets.
`facets_diammax` is the largest facet size in degrees.

Low-resolution images cut baselines above `2.5*206.0/low_psf_arcsec` km. When
`low_imsize` is `None`, the size is `imsize*cellsize/low_cell`, keeping the
field size.

`apply_weights` has four declared entries, three read:

| Index | Images |
| --- | --- |
| 0 | DI images before `DIS0`, and `Predict_DDS2` |
| 1 | `image_phase1`, `image_ampphase1`, `Predict_DI1`, `image_ampphase1_di` |
| 2 | Full-list images |
| 3 | not read |

`image_dirin_SSD_m_c_di` / `_di_m` and low-resolution images always use
`IMAGING_WEIGHT`. A `True` entry gives `--Weight-ColName="IMAGING_WEIGHT"`;
otherwise `"None"`, or `"WEIGHT_SPECTRUM"` when `use_weightspectrum` is set.

`light_io`, `mask_from_mfs` and `masking.box_size` are read only by
`pipeline_noWriteCol.py`; `pipeline.py` ignores them.

## Section `masking`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `thresholds` | list | `[15,10,10,5]` | Mask thresholds in noise units; 3 entries read (see below) | active |
| `low_threshold` | float | `3.0` | `MakeMask.py` threshold on low-resolution images | active |
| `clustering_threshold` | float | `10.0` | Island/pixel threshold of `MakeCatalog.py` | active |
| `wide_threshold` | float | `3.0` | Mask threshold of wide-field subtraction | no effect |
| `force_disable_extmask` | bool | `False` | Make no external mask | active |
| `tgss` | str | `None` | TGSS catalogue for the external mask | active |
| `tgss_radius` | float | `8.0` | Mask radius per TGSS source (pixels) | active |
| `tgss_flux` | float | `300` | Keep TGSS sources with `Peak_flux` above this (catalogue mJy) | active |
| `tgss_extended` | bool | `False` | Mask large catalogue sources as ellipses | active |
| `tgss_pointlike` | float | `30` | Major axis (arcsec) above which a source is large | active |
| `region` | str | `None` | ds9 region merged into external mask | active |
| `external_fits_mask` | str | `None` | FITS mask merged into external mask | active |
| `extended_size` | int | `None` | Minimum island size (pixels) for bootstrap extended mask | active |
| `extended_rms` | float | `3.0` | Threshold (noise) for extended masks | active |
| `rmsfacet` | bool | `False` | One noise value per facet for extended masks; can hang | active |
| `thres_outmaskextended` | float | `15` | `MakeMask.py` threshold on `image_dirin_SSD.residual01.fits` | active |
| `use_maskdiffuse` | bool | `True` | Merge diffuse mask; pass polygons to `ClusterCat.py` | active |
| `box_size` | int | `50` | `MakeMask.py` box; read only by `pipeline_noWriteCol.py` (`pipeline.py` fixes `--Box=50,2`) | no effect |

`thresholds` has four entries, three read:

| Index | Applies to |
| --- | --- |
| 0 | DI images and their masks up to `image_dirin_SSD_m_c_di_m` |
| 1 | mask of `image_dirin_SSD_m_c_di_m`, DD small-list images/masks, `Predict_DDS2` |
| 2 | full-list images and mask of `image_full_ampphase_di_m` |
| 3 | not read |

For an image the value is `--Mask-SigTh`; for a mask, `--Th` of `MakeMask.py`.
Fixed values elsewhere: `image_full_ampphase_di` mask uses 10; low-resolution
images use 5, 5 and 4.

Without a catalogue, region or mask the external mask is empty and `DDF.py`
stops with `Provided external mask is empty!`; set
`force_disable_extmask=True`. With it, `external_fits_mask` is ignored
silently. `rmsfacet=True` can hang on low-resolution images
([Troubleshooting](../how-to/troubleshooting.md#the-run-hangs)). `extended_size`
needs `image_bootstrap.app.mean.fits`, only made by the bootstrap, so it
effectively runs only if that file already exists.

## Section `control`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `quiet` | bool | `False` | Programs' output to log files only | active |
| `nobar` | bool | `False` | Plain logs (`--Log-Boring=1`, `--DoBar=0`) | active |
| `logging` | str | `logs` | Log directory; `None` sends output to screen | active |
| `dryrun` | bool | `False` | Print commands and skip programs; not side-effect free | active |
| `restart` | bool | `True` | Skip steps whose output exists | active |
| `cache_dir` | str | `None` | DDF cache directory; `None` or missing → working directory | active |
| `monitor_dir` | str | `None` | Directory for `MemMonitor`/`IOMonitor`/register CSVs (`DDF_*.csv`): empty/`None` → home, `.` → run directory, else path (created); exports `DDF_MONITOR_DIR` | active |
| `clearcache` | bool | `True` | Also clear caches before `image_dirin_SSD_m_c` (both lists are always cleared at start) | active |
| `clearcache_end` | bool | `True` | Clear small-list cache after `image_ampphase1_di` | active |
| `skip_di` | bool | `False` | Skip every DI calibration | active |
| `bootstrap` | bool | `False` | Raises `NotImplementedError` after `DDS0` | raises |
| `catch_signal` | bool | `True` | Treat `SIGUSR1` as stop request | active |
| `exitafter` | str | `None` | Stop after a named stage with status 2 | active |
| `redofrom` | str | `None` | Raises `NotImplementedError` before first image | raises |
| `archive_dir` | str | `old` | Destination for `redofrom` | no effect |
| `msss_mode` | bool | `False` | Stops with `TypeError` at `image_full_ampphase_di` (`smooth` given twice) | raises |
| `remove_columns` | bool | `False` | Run `remove_columns.py` on the full list first | active |
| `spectral_restored` | bool | `False` | Raises `NotImplementedError` after final image | raises |
| `polcubes` | bool | `False` | Raises `NotImplementedError` after final image | raises |
| `split_polcubes` | bool | `False` | Split Q/U cubes (cannot run) | no effect |
| `stokesv` | bool | `False` | Stokes V image, after `return` of `main()` | no effect |
| `redo_DI` | bool | `False` | Redo DI correction with DP3 before first image | active |
| `redo_DI_type` | str | `GSM` | Sky model of `redo_DI`: `GSM` or `TGSS` | active |
| `beam_at` | str | `facet` | `--Beam-At` of `DDF.py` (if keyword exists); not passed to `kMS.py` | active |

`exitafter` stops with status 2 after:

| Value | Stops after |
| --- | --- |
| `initial` | `image_dirin_SSD_m` |
| `dirin` | `image_dirin_SSD_m_c` |
| `dirin_di` | `image_dirin_SSD_m_c_di_m` and its mask |
| `phase` | `image_phase1` |
| `ampphase` | `image_ampphase1` |
| `ampphase_di` | `image_ampphase1_di` |
| `fullampphase` | `image_full_ampphase_di` |
| `fulllow` | Low-resolution stage |

`cleanup` and `bootstrap` checks exist in the code after code that cannot
reach them (redofrom raises; bootstrap raises). An unknown value is ignored.

`dryrun=True` prints commands instead of running programs but still has side
effects: it adds `IMAGING_WEIGHT`, `MODEL_DATA`, `CORRECTED_DATA` to MSs,
leaves an empty `image_dirin_SSD_m_c.app.restored.fits` (skipped by a later
real run), and stops at the first step needing a skipped result (clustering
`Catalogue file does not exist!`, or `DIS0` missing `DD_PREDICT`).

`clearcache` note: `main()` always clears both lists' caches at the start;
`True` clears again immediately and clears the small list again before
`image_dirin_SSD_m_c`. The full-list cache clear at the end is unreachable.
`redo_DI` needs `wget`, `makesourcedb`, `DP3`, and reads `LOFAR_TARGET` from
the MS `OBSERVATION` table.

## Section `bootstrap`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `catalogues` | list | `None` | Catalogue files; startup checks they exist | active |
| `groups` | list | `None` | Group number of each catalogue | no effect |
| `frequencies` | list | `None` | Frequency of each catalogue (Hz) | no effect |
| `names` | list | `None` | Short name of each catalogue | no effect |
| `radii` | list | `None` | Cross-match radius of each catalogue (arcsec) | no effect |

`main()` raises `NotImplementedError` where the bootstrap would run; the other
four are read only by `scripts/bootstrap.py`, which cannot start in this
branch.

## Section `compression`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `compress_polcubes` | bool | `False` | Compress polarisation cubes (cannot run) | no effect |
| `fpack_q` | int | `4` | `fpack -q` value | no effect |
| `delete_compressed` | bool | `False` | Delete cubes after compression | no effect |
| `compress_ms` | bool | `False` | Archive MSs with Dysco, after `return` of `main()` | no effect |

## Section `offsets`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `method` | str | `None` | Catalogue to align with: `pslocal`, `panstarrs`, `wise`; any value fails after final image | raises |
| `fit` | str | `mcmc` | Histogram fit: `mcmc` or `chi2` | active |
| `mode` | str | `normal` | `normal` or `test`, read by `offsets.py` | active |

With `method` set, the run stops after the final image because `offsets.py`
never writes `facet-offset.txt`, so the shift step fails; never reaches
`Successfully ran ddf-pipeline` ([Bootstrap and
astrometry](../explanation/bootstrap-and-astrometry.md)).

## Section `spectra`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `do_dynspec` | bool | `False` | Dynamic spectra after `return` of `main()` | no effect |
| `bright_threshold` | float | `1.0` | Flux limit for bright sources | no effect |

## Section `inputmodel`

| Option | Type | Default | What it does | State |
| --- | --- | --- | --- | --- |
| `basedicomodel` | str | `None` | Root name of an existing sky model, without `.DicoModel`; skips small-list stages | active |
| `basemaskname` | str | `None` | Mask to start from | active |
| `baseimagename` | str | `None` | Image name passed to `kMS.py` as `--BaseImageName` | active |

When `basedicomodel` is set, `clusterfile`, `baseimagename` and `basemaskname`
must all be set too; otherwise the run prints `No clusterfile/baseimage/mask
file provided, stopping here`, writes `summary.txt` and stops with status 4.

## Options with no effect

Stages that raise (`do_wide`, `redofrom`, `bootstrap`, `spectral_restored`,
`polcubes`, `msss_mode`) make their subordinate options dead (`wide_*`,
`wide_threshold`, `vlow_*`, `centralfreqs`, `archive_dir`, `split_polcubes`,
three compression options). Code after `return` kills `stokesv`,
`do_dynspec`, `bright_threshold`, `compress_ms` and the final summary/cache
clear. `box_size` and `ThSolve`/`kms_serial_chunk_load`/`light_io`/
`mask_from_mfs` are read only by `pipeline_noWriteCol.py`; bootstrap
options by `bootstrap.py`; `solutions.robust` is ignored by killMS.
`beam_at` reaches `DDF.py` only. `method` always leads to a failing stage.

`quality_pipeline.py` has its own options in `utils/quality_parset.py`
(`machine`, `control`, `comparison_cats`); `pipeline.py` ignores its parset.

See [Example parsets](example-parsets.md), [What the pipeline
does](../explanation/pipeline-stages.md), [Restart logic](../explanation/restart-logic.md)
and [Scripts](scripts.md).
