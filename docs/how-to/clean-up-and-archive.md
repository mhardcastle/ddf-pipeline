# Clean up and archive a run

*[All guides](README.md) · [ddf-pipeline](../README.md)*

A finished run leaves far more on disk than needed: hundreds of images,
caches, and MSs grown by the pipeline's columns. This guide shows what to
keep, what to delete, how to compress, and how to clear shared memory. Figures
come from small simulated runs and show proportions only.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| Finished run, checked with [Check the quality](quality-checks.md) | Yes: deletion cannot be remade without rerunning | You |
| DP3 with Dysco | Optional, step 4 | You |
| `fpack` (CFITSIO) | Optional, images | You |

> **Caution.** `scripts/cleanup.sh` is meant for starting a run again from
> nothing. It moves two files this branch does not write into `old/`, then
> deletes every `image_*` (including final images), `SOLSDIR/`, logs, caches
> and monitor CSVs, and runs `remove_columns.py big-mslist.txt`. Do not run it
> on a run you want to keep.

## Steps

1. Save the products that matter.
2. Delete the caches.
3. Remove pipeline columns, or keep them.
4. Compress the Measurement Sets or images, if kept.
5. Clean shared memory and monitor files.

## 1. Save what matters

```text
mkdir -p ~/archive/P123+45
cp -a image_full_ampphase_di_m.NS.app.restored.fits \
      image_full_ampphase_di_m.NS.int.restored.fits \
      image_full_ampphase_di_m.NS.DicoModel \
      image_full_ampphase_di_m.NS.mask01.fits \
      image_full_ampphase_di_m.NS.tessel.reg \
      image_dirin_SSD_m.npy.ClusterCat.npy \
      DDS3_full_*_smoothed.npz DDS3_full_*_merged.npz \
      big-mslist.txt mslist.txt *.cfg \
      ~/archive/P123+45/
cp -a logs ~/archive/P123+45/
```

| File | Why keep |
| --- | --- |
| `...NS.app.restored.fits` | final image in apparent brightness (viewing, source finding) |
| `...NS.int.restored.fits` | beam-corrected final image (flux densities) |
| `...NS.DicoModel` | sky model of the final image |
| `...NS.mask01.fits` | mask of the final image (with the model) |
| `...NS.tessel.reg` | facet shapes (mosaic, per-facet measurement) |
| `image_dirin_SSD_m.npy.ClusterCat.npy` | calibration directions |
| `DDS3_full_*_smoothed.npz`, `_merged.npz` | final solutions |
| `logs/`, parsets, lists | record of the run |

Also keep `image_full_low_m.app.restored.fits` and `.int.restored.fits` if
you made a low-resolution image. For [extraction](extract-a-target.md) keep
`SOLSDIR/` and the MSs too.

## 2. Delete the caches

`*.ddfcache` directories can be remade and nothing needs them after a run.
The end-of-run cache clear is unreachable in this branch; only the small-list
cache is cleared at the switch to the full list. Delete them yourself, and in
`cache_dir` if set:

```text
rm -rf *.ddfcache
```

## 3. Remove the pipeline columns, or keep them

`remove_columns.py <mslist>` removes columns added by the pipeline:

| Column | Added by | Removed |
| --- | --- | --- |
| `IMAGING_WEIGHT` | pipeline | yes |
| `DD_PREDICT` | DDFacet prediction steps | yes |
| `DATA_DI_CORRECTED` | killMS DI calibrations | yes |
| `CORRECTED_DATA`, `MODEL_DATA` | pipeline with `IMAGING_WEIGHT` | no |
| `UVWDT` | killMS | no |

```text
remove_columns.py big-mslist.txt
```

Keep `DATA_DI_CORRECTED` and `IMAGING_WEIGHT` to image again with the
solutions or to run [extraction](extract-a-target.md). The removal does not
shrink files much (columns leave the table; space stays): a simulated 11 MB MS
grew to 29 MB and came back to 28 MB. Its value is giving a later run clean
columns; to recover space compress (step 4) or restore the original MSs.

## 4. Compress

`[compression] compress_ms=True` is never reached in this branch, so run it
by hand. `scripts/archivems.py` copies one column of each MS into a new MS
named `<ms>.archive`, compressed with Dysco (needs DP3). It defaults to
`big-mslist.txt` and copies imaging weights unless `--skipimweights`; it needs
a `WEIGHT_SPECTRUM` column.

```text
python <ddf-pipeline>/scripts/archivems.py -c DATA_DI_CORRECTED
```

Images: `fpack -q 4 <file>` writes `<file>.fz`.

## 5. Clean shared memory and monitor files

A run leaves entries in `/dev/shm`; `CleanSHM.py` removes DDFacet's entries.

```text
CleanSHM.py
```

> **Caution.** `CleanSHM.py` removes the shared memory of every DDFacet and
> killMS run of your account on that machine, including a running one. Run it
> only when no run of yours is active. Every `pipeline.py` start runs it too.

It leaves small OpenMP files `__KMP_REGISTERED_LIB_*`. Monitor/register CSVs
go to `$DDF_MONITOR_DIR` or `$HOME` (`DDF_monitor.*`, `DDF_io_monitor.*`,
`DDF_register.*`); `[control] monitor_dir=.` keeps them in the run directory.
`scripts/cleanup.sh` removes them from `DDF_MONITOR_DIR` or `$HOME`.

## Move a run to another directory

Links in `SOLSDIR/` hold absolute paths; moving breaks them. A restart
recreates the links for steps it goes through. `utils/fixsymlinks.py` makes
relative links for the final `DDS3_full` solutions in the working directory:

```text
python <ddf-pipeline>/utils/fixsymlinks.py
```

## Related

- [Output products](../reference/output-products.md) lists every file.
- [Restart a run](restart.md) says what must stay for a restart.
- [Extract a target](extract-a-target.md) says what extraction needs.
