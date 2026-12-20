# Restart a run

*[All guides](README.md) · [ddf-pipeline](../README.md)*

Run the same command in the same directory: `pipeline.py` skips each step whose
product exists. This guide covers resuming safely and repairing what a kill
or a failed command leaves. Measured on small simulated runs.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| Stopped run's working directory | Yes | You |
| Same parset and lists (unless changing on purpose) | Yes | You |
| `[control] restart=True` | Yes (default) | You |

## How a restart decides

No record exists of finished steps; each step tests one file:

| Step | Skipped if this exists |
| --- | --- |
| image with deconvolution | `<image>.app.restored.fits` |
| dirty image | `<image>.dirty.fits` |
| prediction into a column | `_has_predicted_OK.<image>.info` |
| mask | `<image>.app.restored.fits.mask.fits` |
| masked sky model | the output `.DicoModel` |
| clustering | the `ClusterCat.npy` file, even with `restart=False` |
| calibration of one MS | `SOLSDIR/<ms>/killMS.<solutions>.sols.npz` |
| merging/smoothing | `<solutions>_<time>_merged.npz`, `_smoothed.npz` |

Consequences:

- **A partial file counts.** Programs write under the final name; a kill can
  leave a truncated file that the test accepts.
- **Side effects are not tested.** A calibration also writes columns and clips
  weights inside `kMS.py`. A stop after the solution file appeared leaves
  these undone and they are never redone.
- **A changed option is not noticed** (step 4).
- **A column is tested by name, not content** ([Prepare the data](prepare-data.md)).

Every start clears shared memory (`CleanSHM.py`), deletes the caches of both
lists whatever `clearcache` says ([Restart logic](../explanation/restart-logic.md)),
and overwrites the log of each step it reruns.

## Steps

1. Find how it stopped. 2. Repair what a kill/failure left. 3. Start the
command. 4. Change an option if needed. 5. Check the result.

## 1. Find how it stopped

```text
tail -n 20 pipeline.out
cp -a logs logs-before-restart
```

| Stop | What you see | Next |
| --- | --- | --- |
| Clean signal USR1 | `Caught user-defined exception, terminating gracefully` | step 3 |
| Failed command | `FAILED to run ...` | find cause; step 2 |
| Deliberate `exitafter` | `User specified exit after ...`, status 2 | step 3, without that option |
| Kill (time limit, memory, node, Ctrl-C) | console ends, no such line | step 2 |
| Hang stopped by you | console ends, no such line ([Troubleshooting](troubleshooting.md#the-run-hangs)) | step 2 |

## 2. Repair what a kill or failure left

Check no program of the run is alive:

```text
pgrep -a -u $USER -f "DDF.py|kMS.py"
```

Find the running step: its log lacks `Process terminated with return value`,
or has a non-zero status. Look for short solution files.

```text
grep -L "Process terminated with return value 0" logs/*
find SOLSDIR -type f -name "*.sols.npz" -size -4k
```

(`-type f` skips the links in `SOLSDIR/`.) Delete that step's product:

| Log | Delete |
| --- | --- |
| `logs/DDF-<image>.log` | `<image>.app.restored.fits` and `<image>.dirty.fits` |
| `logs/KillMS-<ms>_<solutions>.log` | `SOLSDIR/<ms>/killMS.<solutions>.sols.npz` |
| `logs/MM-<image>.app.restored.fits.log` | `<image>.app.restored.fits.mask.fits` |

`MergeSols.py`/`SmoothSols.py` leave no log; if the console ended on one,
delete that set's `_merged.npz`/`_smoothed.npz`.

> **Caution.** If a DI calibration (`DIS0`, `DIS1`, `DIS2_full`) is killed as
> its solution file appears, `DATA_DI_CORRECTED` is empty and weights are
> zero; the restart skips it silently. Deleting the solution file repairs it.
> A truncated file can also cause a repeated loud failure (e.g. `MakeMask.py`:
> `BucketCache::getBucket: bucket 2 exceeds nr of buckets`) until deleted.

## 3. Start the same command

```text
pipeline.py my-field.cfg > pipeline-2.out 2>&1
```

Use a new console file. Skipped steps are printed:

```text
File image_phase1.app.restored.fits already exists, skipping DDF step
Solutions file /path/to/SOLSDIR/sim_sb00.ms/killMS.DDS0.sols.npz already exists, not running killMS step
```

The first step that really runs rebuilds the DDFacet cache.

## 4. Change an option, if needed

A restart rereads the parset; the change reaches only steps not yet run.

| Goal | Do |
| --- | --- |
| turn off a stage that stopped the run | change option; restart |
| add a low-resolution image | set `low_psf_arcsec` etc.; restart (later steps are new) |
| change `ndir` or clustering | delete all products from clustering on, or new directory |
| change `clustering_threshold` | delete `image_dirin_SSD_m.app.restored.pybdsf.*` (`MakeCatalog.py` reuses them) |
| change `colname` | check the column holds data first |
| repeat one image with another setting | delete its products and all later steps |

`redofrom` raises `NotImplementedError`; `archive_dir` has no effect. To go
back, use a new directory or clear by hand ([Clean up and
archive](clean-up-and-archive.md)). Columns are not rewound; `remove_columns.py`
leaves `CORRECTED_DATA` and `MODEL_DATA`, so a later default `colname` can image
zeros.

## 5. Check the result

Compare images with earlier stages ([Check the quality](quality-checks.md)).
After a kill, look for zero imaging weights:

```text
python - <<'EOF'
from casacore.tables import table
for name in open("big-mslist.txt").read().split():
    t = table(name, ack=False)
    w = t.getcol("IMAGING_WEIGHT")
    print(name, "share of zero weights:", round(float((w == 0).mean()), 3))
EOF
```

Near 1 marks a calibration cut by a kill.

## Variations

- **`restart=False`** reruns every tested step and overwrites products;
  clustering still reuses an existing catalogue.
- **After a move** absolute links in `SOLSDIR/` break; a restart recreates
  them for steps it goes through. `utils/fixsymlinks.py` repairs final ones.
- **After `exitafter`** everything is whole; run again without it.

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| Same failure each restart within seconds | truncated file | delete it (step 2) |
| `KeyError: 'Comp'` at third image | zero column after `colname` change | [Troubleshooting](troubleshooting.md) |
| `MakeMask.py` fails on a restored image | truncated restored image | delete it |
| `DDF.py` fails reading solutions | truncated `_smoothed.npz` | delete it |
| Images unchanged after option change | finished steps skipped | step 4 |
| `NotImplementedError` | stage absent | [Start from the LoTSS parsets](lotss-parsets.md) |

See [Stop a run with a signal](stop-with-a-signal.md) and [Restart
logic](../explanation/restart-logic.md).
