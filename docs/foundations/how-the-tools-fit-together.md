# How the tools fit together

*Explanation · [Foundations](README.md) · [ddf-pipeline](../README.md)*

The three tools are separate programs, and they cooperate mainly through
files: one program writes a file, the next one reads it. killMS also imports
DDFacet's Python code for prediction and for its process pool, so those two
are installed together. This page answers: which files pass from one tool to
the next, what each holds, and in which order they are made?

The page follows the data once through a single imaging and calibration pair,
then through the long sequence that ddf-pipeline runs on real observations. It
closes with the Measurement Set columns, which change as the work goes on. It
relies on [visibility](radio-interferometry.md), [Jones matrix](measurement-equation.md),
[dirty image, restored image and sky model](imaging-and-deconvolution.md), and
[solution, direction and self-calibration](calibration.md).

## The whole picture

```mermaid
flowchart TD
    tel["Telescope data"] --> ms[("Measurement Set")]
    ms --> ddf["DDFacet: DDF.py"]
    ddf --> img["FITS images"]
    ddf --> dico["Sky model: .DicoModel"]
    img --> tools["MakeMask.py, ClusterCat.py, MakeCatalog.py"]
    tools --> ddf
    tools --> kms["killMS: kMS.py"]
    dico --> kms
    ms --> kms
    kms --> sols["Solutions: killMS.<name>.sols.npz"]
    sols --> ddf
    pipe["ddf-pipeline: pipeline.py"] -.-> ddf
    pipe -.-> kms
    pipe -.-> tools
```

Everything starts from a Measurement Set and returns to it. Around that shared
object circulate a sky model, the directions, and the solutions. The rest of
the loop turns each one into the next.

## The objects that pass between the tools

| Object | File or place | Written by | Read by |
|---|---|---|---|
| visibilities | a Measurement Set directory, such as `<ms>` | telescope or earlier stage | DDFacet, killMS, ddf-pipeline |
| list of Measurement Sets | `mslist.txt`, `big-mslist.txt`, named by `[data] mslist` and `full_mslist` | `make_mslists.py` or you | ddf-pipeline |
| image | FITS files `<name>.*.fits` | DDFacet | you, `MakeMask.py`, `MakeCatalog.py` |
| sky model from an image | `<name>.DicoModel` | DDFacet | DDFacet, killMS, `MakeModel.py`, `MaskDicoModel.py` |
| sky model as a catalogue | a FITS catalogue or a NumPy file | `MakeCatalog.py`, you | killMS |
| mask | `<name>.mask.fits` | `MakeMask.py` | DDFacet |
| directions | a NumPy file `.npy`, such as `*.ClusterCat.npy` | `ClusterCat.py` or you | DDFacet, killMS |
| solutions | `killMS.<name>.sols.npz` | killMS | DDFacet, `MergeSols.py`, `SmoothSols.py`, `InterpSols.py`, `PlotSols.py` |
| predicted visibilities | a column of the Measurement Set, such as `DD_PREDICT` | DDFacet | killMS |
| corrected visibilities | a column of the Measurement Set, such as `DATA_DI_CORRECTED` | killMS | DDFacet, killMS |
| imaging weights | the column `IMAGING_WEIGHT` | `kMS.py`, `ClipCal.py` | DDFacet |
| cache | directory `*.ddfcache` | DDFacet | DDFacet, killMS |

Here `<name>` is the prefix passed to the program. The formats have reference
pages:
[DDFacet's file formats](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/file-formats.md),
[killMS's solution files](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/reference/solution-files.md)
and [Measurement Sets](measurement-sets.md).

Three objects deserve a closer look.

A **solution file** is a NumPy archive. Its main array `Sols` holds one record
per time interval; each record has fields `t0`, `t1`, `G`, `Stats` and
`HasSolved`. The array `G` has shape `(time intervals, frequency blocks,
stations, directions, 2, 2)`: one 2-by-2 Jones matrix for each station,
direction, time interval and frequency block. `HasSolved` says which
station/time/frequency slots were solved, and `Stats` holds four numbers per
station and frequency block. The archive also carries the positions of the
directions in `ClusterCat` (also named `SkyModel`), the frequency domains in
`FreqDomains`, and `StationNames`, `PreApplyTimes`, `BeamTimes` and
`MeanDataFreqPerSolBand`. A solution file therefore describes itself; a
program that reads it needs no other input to know what each gain applies to.

A **DicoModel** is the sky model as DDFacet found it: a Python dictionary
saved with Python's *pickle* format. Its entry `Comp` holds the components,
keyed by pixel position, each with a flux density and, where fitted, a
spectrum. A copy of the image settings is stored with them. A pickle file can
run code when loaded, so it must come from a trusted source.

The **directions** form a NumPy array of records with fields `Name`, `ra`,
`dec`, `SumI`, `Cluster`, `l` and `m`. The same file serves two tools: killMS
solves for one gain per station and per entry, and DDFacet cuts its image into
facets around the same entries through `--Facets-CatNodes` (or from the
`ClusterCat` of a solution file). The two tools share one partition of the
sky, so corrections are applied over the regions in which they were measured.

## One imaging and calibration pair

A single call to `DDF.py` creates a set of files named after the prefix passed
to `--Output-Name`:

| File | Holds |
|---|---|
| `<name>.dirty.fits` | the dirty image |
| `<name>.psf.fits` | the point spread functions, one per facet |
| `<name>.app.restored.fits` | the restored image, on the apparent flux scale |
| `<name>.app.model.fits` | the sky model as an image |
| `<name>.DicoModel` | the sky model, for use by programs |
| `<name>.parset`, `<name>.log` | every setting the run used, and the log |

It also leaves a cache directory named `<ms>.N<i>.F<f>.D<d>.ddfcache` (with
`.rank_<r>` before `.N<i>` in an MPI run), in the directory named by
`--Cache-Dir`. The cache keeps results that are expensive to compute so the
next run on the same data can reuse them. The directory name encodes the MS
index `i`, field `f` and data description `d`; DDFacet also judges entries by
the settings that made them, so a changed MS column needs a cache reset.

A call to `kMS.py` reads the column named by `--InCol` (default `DATA`) and a
sky model named by `--DicoModel` or `--SkyModel`, and writes
`killMS.<name>.sols.npz`. With `--SolsDir` unset it writes inside the
Measurement Set; with `--SolsDir DIR` it writes `DIR/<ms>/killMS.<name>.sols.npz`.
It also writes `IMAGING_WEIGHT` with the weights it computes (`--WeightOutCol`).

When DDFacet receives `--DDESolutions-DDSols=<name>` and
`--DDESolutions-SolsDir=<dir>`, it finds the matching solution file, applies
each direction's gains to the matching facet, and applies its beam model if
requested (`--Beam-Model`). A run with DD corrections can also write images on
the intrinsic flux scale, with `.int.` in the name beside the apparent `.app.`
images.

## The pipeline loop

On a real observation nothing is known in advance: the sky model comes from
images of the data. Each round takes the previous sky model, calibrates
against it, and makes a better image. [Calibration](calibration.md) explains
why the sequence alternates between direction-independent and
direction-dependent steps.

ddf-pipeline is told what to work on by two lists of Measurement Sets, one
path per line: `[data] mslist` (commonly `mslist.txt`), a subset or smaller
band for the early rounds, and `[data] full_mslist` (commonly
`big-mslist.txt`), the full band for the final rounds. `make_mslists.py`
writes both. The early rounds therefore run faster on less data.

The default sequence in `scripts/pipeline.py` is:

| Round | What is made | Main names |
|---|---|---|
| first images | dirty image, external mask, deep deconvolution | `image_dirin_SSD_init`, `external_mask.fits`, `image_dirin_SSD`, `image_dirin_SSD_m` |
| directions | source catalogue, then `ndir` directions (45 by default) | `image_dirin_SSD_m.npy.ClusterCat.npy` |
| first clustered images | image in facets around those directions, with a prediction | `image_dirin_SSD_m_c`, `DD_PREDICT` |
| first DI calibration | solutions, corrected data, new images | `DIS0`, `DATA_DI_CORRECTED`, `image_dirin_SSD_m_c_di`, `image_dirin_SSD_m_c_di_m` |
| first DD calibration | solve for DD gains, then image with phases applied (`P`) | `DDS0`, `image_phase1` |
| second DD calibration | solve for DD gains, then image with amplitudes and phases (`AP`) | `DDS1`, `image_ampphase1` |
| second DI calibration | a prediction, solutions, a new image | `Predict_DI1`, `DIS1`, `image_ampphase1_di` |
| full band | DD and DI calibration, then deep images | `DDS2_full`, `Predict_DDS2`, `DIS2_full`, `image_full_ampphase_di`, `image_full_ampphase_di_m` |
| final | fast and slow DD calibration, low-resolution images if `low_psf_arcsec` is set, final image | `DDS3_full`, `DDS3_full_slow`, `image_full_low`, `image_full_ampphase_di_m.NS` |

In the table, DI means direction-independent and DD direction-dependent. The
`skip_di` option skips the DI steps, and `exitafter` stops after a named step.

Between the rounds, the same smaller steps recur, each with its own file:

- **A mask from each image.** `MakeMask.py` turns a restored image into a
  mask, named by adding `.mask.fits` to the image name. The next DDFacet run
  receives it through `--Mask-External`.
- **A masked sky model.** `MaskDicoModel.py` keeps the components inside the
  mask and writes a new DicoModel, such as `image_phase1_masked.DicoModel`.
  Calibration uses this one so it does not rest on doubtful components.
- **Merging and smoothing.** After each direction-dependent calibration, the
  solutions per Measurement Set are joined and smoothed across the band.
  `MergeSols.py` writes `<name>_<time>_merged.npz` and `SmoothSols.py` writes
  `<name>_<time>_smoothed.npz` in the working directory, where `<time>` is the
  start time. A symbolic link named `killMS.<name>_smoothed.sols.npz` then
  gives each Measurement Set access to the smoothed result, and the next image
  uses the solution name `<name>_smoothed`. When `smoothing` is off, the
  merged file is used instead.
- **Clipping.** Each killMS solve run by the pipeline gets `--ClipTh 10`:
  visibilities whose residual exceeds 10 sigma get zero weight in
  `IMAGING_WEIGHT`. `ClipCal.py` remains available as a standalone helper;
  its own threshold is `--Th`, 20 sigma by default.

ddf-pipeline keeps solutions apart from the data: `[solutions] SolsDir`
defaults to `SOLSDIR`, so a solution of `a.ms` lies at
`SOLSDIR/a.ms/killMS.DDS0.sols.npz`. The pipeline passes that directory to
killMS through `--SolsDir` and to DDFacet through `--DDESolutions-SolsDir`.
Logs go to the directory set by `[control] logging` (default `logs`), one per
program and step. Monitoring CSVs go to `[control] monitor_dir`: unset means
the home directory, `.` the run directory.

The [How-to guides](../how-to/README.md), [reference](../reference/README.md),
[quality control](../quality-control.md) and [run reports](../runs.md) describe
the configuration and the products in full.

## Measurement Set columns during a run

A Measurement Set does not stay as delivered. Programs add columns and
rewrite them, and ddf-pipeline uses the MS as a shared blackboard between
steps.

| Column | Holds | Written by | Read by |
|---|---|---|---|
| the column named by `[data] colname`, default `CORRECTED_DATA` | the data delivered to the pipeline | earlier software | DDFacet, killMS |
| `IMAGING_WEIGHT` | the weight of each visibility in imaging | ddf-pipeline creates it with `addImagingColumns`, `kMS.py` and `ClipCal.py` update it | DDFacet, killMS |
| `DD_PREDICT` | visibilities predicted from the sky model, direction by direction | DDFacet, through `--Predict-ColName` | killMS, as a model column |
| `DATA_DI_CORRECTED` | the data after direction-independent calibration | killMS, through `--OutCol` | DDFacet, killMS |
| `MODEL_DATA` | visibilities predicted from a sky model | `addImagingColumns` or a calibration program | DDFacet, killMS |

The direction-independent calibration shows how the columns cooperate.
DDFacet first predicts the visibilities of the sky model into `DD_PREDICT`,
using the direction-dependent solutions if there are any. killMS then compares
this column with the data and finds one correction per station for the whole
sky. Writing the result into `DATA_DI_CORRECTED` applies it, and the following
rounds image that column. This is how a direction-independent error is found
in the presence of direction-dependent ones, and why the two kinds of
calibration alternate.

These writes have a practical consequence. A column is changed in place, and a
program that stops halfway may leave it half written. Two runs started from
the same Measurement Set would also overwrite each other's columns. Each run
therefore needs its own copy of the data.

## Before and after these tools

Real data does not reach these tools raw. For LoTSS, an earlier stage flags
interference, averages the data, and makes a first direction-independent
calibration with *prefactor*
([Shimwell et al., 2019](https://doi.org/10.1051/0004-6361/201833559)). What
ddf-pipeline receives is the result. Its option `[data] colname` names the
column that holds it (default `CORRECTED_DATA`); example configurations such
as `examples/mpi.cfg` and `examples/lotss_mpi-no_low.cfg` set `colname = DATA`.

After the final image, the LoTSS strategy stages for spectral images and
polarisation cubes (`spectral_restored`, `polcubes`) are not implemented on
this branch: setting either raises `NotImplementedError` when the run reaches
it. The offsets step, `do_wide` and `msss_mode` also fail or raise on this
branch; see the [reference](../reference/options.md) for the state of each
option. Source catalogues come from PyBDSF, run by `MakeCatalog.py`. Extraction
of a target and archiving are described in
[Extract a target](../how-to/extract-a-target.md) and
[Clean up and archive](../how-to/clean-up-and-archive.md).

## What this means in practice

- A tool that follows another needs its files and columns. A failure between
  tools often comes down to a name: a column that does not exist, or a
  solution file in another directory.
- The cache and the columns are shared state. Deleting the added columns of a
  Measurement Set, or moving it, can change what a later run does; clearing
  the cache costs time but no results.
- `.parset` files record each run's settings and `.log` files record what
  happened. Together they are the best description of how a result was
  obtained.

## Related

- [Measurement Sets](measurement-sets.md) explains the format the tools share.
- [Calibration](calibration.md) explains why the loop alternates.
- [Computing for astronomers](computing-for-astronomers.md) explains the
  process pools, shared memory and MPI behind a run.
- [Versions](versions.md) gives the commits this description matches.
