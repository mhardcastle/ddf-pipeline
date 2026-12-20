# Restart logic

*[All explanations](README.md) · [ddf-pipeline](../README.md)*

A full run can take days and will be interrupted: time limit, full disk, crash.
Starting the same command in the same directory resumes the run. This page
explains how it decides what to skip, what the test cannot see, and when a
rerun is unsafe. It also matters when changing code, because each step must
take part in the scheme.

Short version: `restart` works step by step, testing only whether an output
file exists. It does not test whether the file is complete, made with the same
options, or whether earlier steps changed. So a rerun is fast and safe after a
clean stop; after a kill or failure it can skip an unfinished step with no
message. Make sure the test gives the right answer ([A safe way to
resume](#a-safe-way-to-resume)).

## How the decision is made

`restart` is on by default. Each step builds its output name and tests it:

```text
if options['restart'] and os.path.isfile(fname):
    warn('File '+fname+' already exists, skipping MakeMask step')
else:
    run(runcommand, ...)
```

There is no record of the run or list of finished steps; files are the only
memory. `main()` runs from its first line each start, passing through every
stage and printing one line per skipped step. On a small test run, the first
run to `exitafter=initial` took 80 s and the rerun 4 s with all five steps
skipped.

## What each step tests

| Step | Function | Output tested | Tests `restart`? |
| --- | --- | --- | --- |
| Image, `majorcycles > 0` | `ddf_image` | `<name>.app.restored.fits` | Yes |
| Image, `majorcycles=0` | `ddf_image` | `<name>.dirty.fits` | Yes |
| Prediction only | `ddf_image` | `_has_predicted_OK.<name>.info` | Yes |
| Facet shift | `ddf_shift` | `<name>_shift.app.facetRestored.fits` | Yes |
| External mask | `make_external_mask` | the mask | Yes |
| Mask | `make_mask` | `<image>.mask.fits` | Yes |
| Directions | `clusterGA` | `ClusterCat.npy` | No: always skipped if it exists |
| Filtered model | `mask_dicomodel` | output `.DicoModel` | Yes |
| Calibration, per MS | `killms_data_serial` | `SOLSDIR/<MS>/killMS.<set>.sols.npz` | Yes |
| Merging solutions | `smooth_solutions` | `<set>_<time>_merged.npz` | Yes |
| Smoothing solutions | `smooth_solutions` | `<set>_<time>_smoothed.npz` | Yes |
| Facet offsets | `main` | `facet-offset.txt` | Yes |
| Extended mask of bootstrap | `main` | `bootstrap-mask-high.fits` | Yes |
| Extended mask of full band | `main` | `full-mask-low.fits` | Yes |
| Deep external mask | `main` | `external_mask_ext-deep.fits` | No: always skipped if it exists |

Calibration is finer: a list of 24 MSs gives 24 tests, so a crash mid-list
loses one MS. Links in `SOLSDIR` are recreated each pass, so a moved dataset
is repaired.

### What runs on every start

| Step | Effect on rerun |
| --- | --- |
| Monitors, `CleanSHM.py`, `mkdir -p logs` | none |
| `checkColName`, `check_imaging_weight` | none once columns exist (see [zero column](#a-column-of-zeros)) |
| Clearing the cache | cache is lost (below) |
| `MakeCatalog.py`, `ClusterCat.py` | run only if cluster file missing |
| `remove_columns` | **removes the columns**, if set |
| `redo_DI` | **recalibrates**, if set |

Turn `remove_columns=True` and `redo_DI=True` off before a rerun.

## What the test cannot see

### File content

A zero-byte file counts as finished. So does a partial one: programs write
under the final name, so a kill during writing leaves a truncated file that is
skipped. Consequences differ:

| Partial file | What follows |
| --- | --- |
| restored image | next `MakeMask.py` fails; run stops |
| smoothed solution | next `DDF.py` fails with `zipfile.BadZipFile` |
| solution of a DI solve | nothing reads it, so nothing fails at once (dangerous: its `DATA_DI_CORRECTED` column can be empty and weights zero; the run may later crawl or leave the MS out) |

`kMS.py` saves solutions before writing its column, so a kill can leave a
file that the next start skips while the column is unfilled. On a small run,
a killed `DIS0` left `DATA_DI_CORRECTED` at median 1.3e-44 (data ~2) and
weights zero; the rerun skipped it with no warning.

### The order of `kMS.py` and `ClipCal.py`

No longer an issue: `killms_data_serial` now passes `--ClipTh 10.0` to
`kMS.py` for residual clipping and does not call `ClipCal.py` after it.

### A change of options

A rerun compares no settings. Changing `final_robust` affects only later
images; a parset shows no sign of the mixture. `MakeCatalog.py` also reuses a
catalogue, so changing `clustering_threshold` does nothing until you delete
`image_dirin_SSD_m.app.restored.pybdsf.*` and the cluster file.

### Dependencies between steps

Each step tests only its own file. Delete one output in the middle and the
rerun repeats that step, then skips the next whose output exists. To redo a
stage, delete its output and **every later stage's** output
([What the pipeline does](pipeline-stages.md)).

### The columns

Columns are overwritten in place. `DD_PREDICT`, `DATA_DI_CORRECTED` and
`IMAGING_WEIGHT` are rewritten several times; after a rerun they hold what
the last executed writer wrote. Correct at a clean boundary, possibly wrong
if you deleted files in the middle.

### A column of zeros

`checkColName` sees existence, not content. On an MS lacking
`IMAGING_WEIGHT`, `check_imaging_weight` adds zero `IMAGING_WEIGHT`,
`CORRECTED_DATA` and `MODEL_DATA`. A later run with the default
`colname=CORRECTED_DATA` passes and images zeros, exits 0 and stops later with
an empty mask. `remove_columns.py` and `scripts/cleanup.sh` leave
`CORRECTED_DATA`/`MODEL_DATA`, so they do not repair it. Before changing
`colname` on existing MSs, check the column holds data.

## The cache and `clearcache`

`main()` clears the cache of both lists at every start, no test around it:

```text
if MPI_Manager.UseMPI:
    full_clearcache_mpi(MPI_Manager, o)
else:
    full_clearcache(o)
```

`clearcache=False` does not keep it; with `True` the code clears again and
also clears the small-list cache before `image_dirin_SSD_m_c`. At the end of
the small list, `clearcache_end` clears the small-list cache; the full-list
cache clear after the return of `main()` never runs. A missing cache costs
time only: `ddf_image` tests each entry before asking for it.

## Stopping a run cleanly

With `catch_signal=True` (default), `main()` handles `SIGUSR1`. The handler
sets a flag; each step calls `catcher.check()`, which runs `CleanSHM.py` and
raises if the flag is set. The running program finishes; no new step starts.

On a small run the signal arrived during `image_dirin_SSD_m_c`; the image
finished, `Signal handler called with signal 10` was printed, and the run
stopped with `Caught user-defined exception, terminating gracefully`. The next
start skipped everything done and continued at `DIS0`.

Consequences: the exit status is 1 (like failure; watch the message too), and
the stop is read only at the start of a step, so wait can be up to a step
length (hours). In MPI mode, `SIGUSR1` is not reliable after the first
in-process image ([MPI](mpi.md)).

## A safe way to resume

**After a clean `SIGUSR1` stop:** start the same command again; nothing to
delete.

**After a failure, kill, crash or time limit:** the last step may be
incomplete even if its file exists. First:

1. Ensure no program of the run is still alive (`pgrep -a -u $USER -f
   "DDF.py|kMS.py"`).
2. Find the last command started: `grep -a run_serial` in the console, or the
   log with no/non-zero last line.
3. Delete that step's output (table in [Restart a run](../how-to/restart.md));
   for `kMS.py`, delete the MS's solution file. The rerun then solves the MS
   again and its column/weights come back.
4. Clear leftover shared memory with `CleanSHM.py`.
5. Start the same command.

**After changing an option:** delete the output of the first affected step and
all later steps; if early, a new directory is simpler.

**To start from nothing:** use a new directory or `scripts/cleanup.sh`
(deletes products). `redofrom` raises `NotImplementedError` in this branch.
Neither route restores the original MS state: a new directory keeps every
column, including clipped weights; run `remove_columns.py` first. Both leave
`CORRECTED_DATA` and `MODEL_DATA`.

## Related

- [Restart a run](../how-to/restart.md)
- [What the pipeline does](pipeline-stages.md)
- [Output products](../reference/output-products.md)
- [Options: control](../reference/options.md#section-control)
