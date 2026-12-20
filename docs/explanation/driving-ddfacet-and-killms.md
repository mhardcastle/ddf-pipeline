# How the pipeline drives DDFacet and killMS

*[All explanations](README.md) · [ddf-pipeline](../README.md)*

ddf-pipeline does no imaging or calibration. **DDFacet** makes images, **killMS**
measures errors; the pipeline writes their command lines, starts them, and
passes results. Most commands are built by `ddf_image` and `killms_data_serial`
in `scripts/pipeline.py`.

Terms: MS = Measurement Set; parset = settings file; dirty image = raw image;
*deconvolution* finds sources; a *major cycle* subtracts the model once; PSF =
point spread function; a *solve* is one calibration producing *solutions* (a
gain per station, for the sky or per *direction*); a *facet* is the image piece
of one direction.

## How a command is started

The pipeline runs each program as a child and trusts its *exit status* (0 =
success). In `utils/auxcodes.py`:

- `run` chooses MPI (`mpiManager.callParallel`) or serial (`run_serial`).
- Serial `run` prefixes `env DDF_FORCE_NOT_USE_MPI=1` and calls `run_serial`,
  which prints the command and starts it through a shell (so quoted values
  work).
- Output goes through `run_log` (`utils/pipeline_logging.py`: time-stamped
  log file, copied to screen unless `quiet`) or straight to the console.
- A non-zero status runs `CleanSHM.py` and `die` (raises `RuntimeError`);
  `proceed=True` only for `pwd`, `mkdir` and killing old monitors.

Only the exit status counts: a program that exits 0 after doing nothing useful
does not stop the run, and a program that never exits (a `kMS.py` that fails
after workers start) hangs it with no status. Search the last log for
`exception raised`/`Traceback` ([Restart a run](../how-to/restart.md)).

## Building the imaging command

**Fixed settings** (no parset option):

| Argument | Value | Effect |
| --- | --- | --- |
| `--Misc-ConserveMemory` | `1` | less memory, maybe slower |
| `--Beam-CenterNorm` | `1` | beam normalised at phase centre |
| `--Deconv-CycleFactor` | `0` | no sidelobe stopping threshold |
| `--Deconv-MaxMinorIter` | `1000000` | effectively no limit |
| `--CF-Nw` | `100` | w planes for wide-field correction |
| `--Freq-NDegridBand` | `1` | one image band for prediction |
| `--Beam-NBand` | `1` | one beam over the MS band |
| `--Facets-DiamMin` | `0.1` | minimum facet size (deg) |
| `--SSDClean-NEnlargeData` | `0` | |
| `--Data-Sort` | `1` | |
| `--Debug-Pdb` | `never` | errors to log, exit 1 |
| `--Cache-Weight` | `reset` | recompute weights each image |
| `--Log-Memory` | `0` | |

**From the parset:** image/pixel size, `wmax`, cores, beam model, etc.
([Options](../reference/options.md)).

**Per-image arguments of `ddf_image`:** `imagename` (`--Output-Name`);
`mslist` (`--Data-MS`); `colname` (`--Data-ColName`); `majorcycles`
(`--Deconv-MaxMajorIter`, 0 = dirty); `cleanmask` (`--Mask-External`);
`automask`/`automask_threshold` (`--Mask-Auto=1 --Mask-SigTh`); `ddsols`/
`applysols` (solutions applied and part `P`/`AP`); `use_dicomodel`/
`dicomodel_base` (`--Predict-InitDicoModel`); cache reuse; `PredictSettings`;
`clusterfile` (`--Facets-CatNodes`); `robust`, `beamsize*`
(`--Weight-Robust`, `--Output-RestoringBeam`); `smooth` (`--Beam-Smooth=1`);
`uvrange`, `apply_weights`, `use_weightspectrum`; deconvolution controls
`rms_factor`, `HMPsize`, `RMSFactorInitHMP`, `MaxMinorIterInitHMP`.

Parset options add `chunk_hours` (`--Data-ChunkHours`), `do_decorr`
(`--RIME-DecorrMode=FT`), `HMPsize` (`--GAClean-MinSizeInit`),
`flux_threshold`, `nfacets_di`, `facets_diammax`, `use_splitisland`
(`--SSDClean-MaxIslandSize`), `ga_island_size` (`--SSD3-GAIslSize`, if the
installed DDFacet knows it), `AutoFlagNyquist`, `beam_at` (`--Beam-At` if
known), weight column choice, `normalize`, `nobar`/`quiet`.

Real shortened command (`image_phase1`):

```text
env DDF_FORCE_NOT_USE_MPI=1 DDF.py --Misc-ConserveMemory=1
  --Output-Name=image_phase1 --Deconv-PeakFactor 0.001000
  --Data-ColName DATA_DI_CORRECTED --Parallel-NCPU=4 ...
  --Deconv-MaxMajorIter=2 --Deconv-Mode SSD ... --Data-MS=mslist.txt ...
  --Output-Mode=Clean --Predict-ColName DD_PREDICT ...
  --Mask-Auto=1 --Mask-SigTh=10.00
  --Mask-External=image_dirin_SSD_m_c_di_m.app.restored.fits.mask.fits
  --DDESolutions-GlobalNorm=BLBased
  --DDESolutions-DDModeGrid=P --DDESolutions-DDModeDeGrid=P
  --DDESolutions-DDSols=DDS0_smoothed
  --Predict-InitDicoModel=image_dirin_SSD_m_c_di_m.DicoModel ...
```

### Output modes and cache

`PredictSettings` chooses `--Output-Mode`: `None` = `Clean`; `("Clean",
"DD_PREDICT")` = deconvolve and predict into the column; `("Predict",
"DD_PREDICT")` = predict only (no image; writes
`_has_predicted_OK.<name>.info`).

Cache reuse tests a file before adding an option: `reuse_psf` →
`--Cache-PSF force` if `<cache>/PSF`; `reuse_dirty` → `--Cache-Dirty
forcedirty` if `<cache>/Dirty`; `dirty_from_resid` → `--Cache-Dirty
forceresidual` if `<cache>/LastResidual`. Missing cache costs time only.
At the end, `ddf_image` tests its output and skips with `already exists,
skipping DDF step` when `restart` is on.

## Building the calibration command

`killms_data` dispatches to `killms_data_mpi` (per-node jobs, gather, smooth)
or `killms_data_serial`, which calls `kMS.py` once per MS. Residual clipping is
inside `kMS.py` via `--ClipTh 10.0` (constant `KMS_CLIP_TH`); `ClipCal.py` is no
longer called after each solve.

**Direction-dependent** (KAFCA, `Scalar`, one solution per direction; KAFCA is
a Kalman filter). Real command, shortened:

```text
env DDF_FORCE_NOT_USE_MPI=1 kMS.py --MSName sim_sb02.ms --SolverType KAFCA
  --PolMode Scalar --BaseImageName image_phase1 --NIterKF 1 --CovQ 0.020000
  --LambdaKF=0.500000 --NCPU 4 --OutSolsName DDS1 --InCol DATA_DI_CORRECTED
  --wmax 3000.000000 --NChains 3 --Weighting Natural
  --UVMinMax=0.000000,1000.000000 --DoBar=0 --SolsDir=SOLSDIR
  --WeightInCol=IMAGING_WEIGHT --NChanSols 1 --BeamMode None
  --PhasedArrayMode=A --DDFCacheDir=. --NodesFile sim/nodes.npy
  --DicoModel image_phase1_masked.DicoModel --EvolutionSolFile DDS0_smoothed
  --dt 1.000000 --ClipTh 10.000000
```

`--DicoModel`, `--NodesFile`; killMS predicts the model itself with DDFacet's
code (hence `--DDFCacheDir`, `--BaseImageName`); `--EvolutionSolFile` follows
previous solutions. `--Weighting Natural`/`Briggs --Robust` has no effect:
weights come from `--WeightInCol` (killMS's weighting code is commented out),
so `[solutions] robust` only changes the command.

**Direction-independent** (`CohJones`, `IFull`, one solution for the sky):
`--SkyModelCol DD_PREDICT` is already in a column; later options override the
earlier `KAFCA Scalar` ones:

```text
... --SolverType KAFCA --PolMode Scalar ...
  --SolverType CohJones --PolMode IFull --SkyModelCol DD_PREDICT
  --OutCol DATA_DI_CORRECTED --ApplyToDir 0 --dt 0.800100 --NChanSols 4
```

It measures and writes corrected data in one job. `--NChains` for DI is
`NCPU_killms//4` (0 below 4 → `NameError: name 'stop' is not defined`);
keep `NCPU_killms ≥ 4`.

### `give_dt_dnu`

Aims at signal-to-noise `T=10` per solution. Each baseline has four
correlations; M = mean amplitude of the first, S = noise from the two
cross-hand correlations. Points needed: `n_b = T^2/(M/S)^2`. It splits them
about equally in frequency and time, rounding to a whole divisor of the channel
count. Bright fields get short intervals, faint long ones. With `dt_di=None`,
the `--dt` from the first MS stays for the list; `--NChanSols` stays the same
way.

### Solver settings fixed in code

| Solve | `CovQ` | Iterations | Interval |
| --- | --- | --- | --- |
| `DDS0`, `DDS1` | 0.02 | `NIterKF` | `dt_slow` |
| `DDS2_full` | 0.1 | `NIterKF` | `dt_slow` |
| `DDS3_full` | 0.1 | `NIterKF` | `dt_fast` |
| `DDS3_full_slow` | 0.1 | 6 | `dt_very_slow` |

DI solves use `CohJones`, ignore `NIterKF`, and leave `--NIterLM` at killMS's
default 7. `nobar` adds `--DoBar=0`. If the killMS parset has a bare
`Actions-NChains` key, chains are set (3 DD, `NCPU_killms//4` DI). Two bare
`DebugPdb`/`BeamAt` checks never match section-prefixed keys: `kMS.py` gets
neither `--DebugPdb=0` nor `--BeamAt` (its default `facet`, same as
`beam_at`; only `DDF.py` sees `beam_at=tessel`). `DebugPdb` default 1 installs
an error hook that opens a debugger only on a terminal; under `run_log` output
is a pipe, so no debugger appears.

## Solutions to what the imager applies

`kMS.py` writes `SOLSDIR/<MS>/killMS.<set>.sols.npz`. With `smoothing=True`,
`MergeSols.py` joins one observation's MSs across the band, `SmoothSols.py`
fits them (`TEC,PolyAmp`: phases with a TEC model, amplitudes with a time
polynomial), and a symlink in each MS directory points to the smoothed file
(recreated each pass with an absolute path, so a move is repaired on rerun).
`DDS3_full_slow` is merged and not smoothed; the final image applies
`[DDS3_full_smoothed,DDS3_full_slow_merged]`. `MergeSols.py` needs a regular
frequency grid and at least two files.

## What passes between programs

Files: `<image>.DicoModel`, `<image>.mask.fits`, `*_masked.DicoModel`,
`*.ClusterCat.npy`, solutions. MS columns:

| Column | Written by | Read by |
| --- | --- | --- |
| `IMAGING_WEIGHT` | `check_imaging_weight` (zeros), `kMS.py` | `DDF.py`, `kMS.py` |
| `DD_PREDICT` | `DDF.py` prediction | `kMS.py` DI solve |
| `DATA_DI_CORRECTED` | `kMS.py` (`--OutCol`) | `DDF.py`, `kMS.py` |

The columns that start as zeros: `check_imaging_weight` adds `IMAGING_WEIGHT`,
`MODEL_DATA`, `CORRECTED_DATA` (all zero) to an MS lacking `IMAGING_WEIGHT`.
Only `CORRECTED_DATA` is dangerous (default `colname`): `checkColName` runs
before it and guards the first run, checking only the first MS. After any run
creates the zero column, a later default run images zeros, exits 0, and stops
with `Provided external mask is empty!` ([Restart logic](restart-logic.md)).
Main variables: `colname` (returns to original before each DI solve),
`CurrentBaseDicoModelName`, `CurrentDDkMSSolName`, `CurrentMaskName`.

## Helper programs

`MakeMask.py`, `MakeCatalog.py`, `ClusterCat.py`, `MaskDicoModel.py`,
`CleanSHM.py`, `MemMonitor.py`, `IOMonitor.py` (DDFacet); `MergeSols.py`,
`SmoothSols.py`, `InterpSols.py` (killMS, called by `smooth_solutions`);
`ClipCal.py` (killMS; standalone, not called by the pipeline).

## Adapting to tool versions

Before building a command, `ddf_image`/`killms_data_serial` read the installed
package's `DefaultParset.cfg` via `parse_parset(..., use_headings=True)`, so
keys look like `Section-Name` and tests such as `'Beam-PhasedArrayMode' in
keywords` choose option names. Bare `'DebugPdb'`/`'BeamAt'` tests never match.
`ga_island_size` is passed only if `SSD3-GAIslSize` exists.

## Related

[What the pipeline does](pipeline-stages.md), [The self-calibration
loop](self-calibration-loop.md), [Restart logic](restart-logic.md), [Source
tour](../how-to/develop/source-tour.md), [Options](../reference/options.md).
