# Logs

*[All reference pages](README.md) · [ddf-pipeline](../README.md)*

What a run records: console output, `logs/`, DDFacet `<image>.log`, monitor and
register CSVs. `[...]` stands for the `[host#rank@node]` tag.

## Where output goes

| Place | Holds |
| --- | --- |
| `pipeline.py` standard output | pipeline messages; output of commands without a log |
| `logs/` in the run directory | one file per program started with a log |
| `<image>.log` in the run directory | DDFacet's own log per image |
| `$DDF_MONITOR_DIR` or `$HOME` (`monitor_dir`) | `DDF_monitor.<host>_<rank>_<node>.csv`, `DDF_io_monitor...`, `DDF_register...` |

Redirect the console: `pipeline.py my.cfg > pipeline.out 2>&1`.

## Console messages

`report` (green): progress and commands; `warn` (blue): skipped steps and
notices; `die` (red): fatal error then `RuntimeError`. `report`/`warn` start
with `[host#rank@node]` (0s without MPI). Separators mark stages:
`=== Initial dirty ===`. Strip colours with
`sed 's/\x1b\[[0-9;]*m//g' pipeline.out > pipeline.txt`.

| To find | Search for |
| --- | --- |
| every command started | `run_serial:` |
| stages reached | lines starting `====` |
| skipped steps on rerun | `already exists` |
| failed command | `FAILED to run` |
| startup config error | `Configuration error` |
| failing `kMS.py` that hangs | `exception raised` or `Traceback` |
| normal end | `Successfully ran ddf-pipeline` |
| stop by `exitafter` | `User specified exit after` |
| stop by `SIGUSR1` | `Caught user-defined exception` |

`FAILED to run <command>: return value is <n>` names the failed command; read
its log. A `kMS.py` that fails after workers start prints no such line (it
never exits).

## Harmless lines

`Warning: a bytes-like object is required, not 'str'` (DDFacet terminal module);
`fatal: not a git repository ...` (version becomes `unknown`);
`SyntaxWarning: invalid escape sequence '\w'` (`utils/options.py`);
`mpi4py properly initialised, but size=1, not using MPI mode.` (normal serial);
debug output (`LDSLDFKJLD 1`, `CheckDistributedFS A`, `BBBB`, `CCCC`, options
dict printed twice, killMS `keywords={...}`). Monitors are installed with
DDFacet in this branch and run; no startup traceback.

## `logs/` files

Directory set by `[control] logging` (default `logs`; `None` = no files).

| File | Program | Function |
| --- | --- | --- |
| `DDF-<image>.log` | `DDF.py` | `ddf_image` |
| `DDF-<image>_shift.log` | `DDF.py` restore+shift | `ddf_shift` |
| `KillMS-<ms>_<set>.log` | `kMS.py` | `killms_data_serial` |
| `MM-<image>.log` | `MakeMask.py` | `make_mask` (whole file name) |
| `MaskDicoModel-<mask>.log` | `MaskDicoModel.py` | `mask_dicomodel` |
| `MakeCatalog-<image>.log` | `MakeCatalog.py` | `clusterGA` |
| `MakeCluster-<image>.log` | `ClusterCat.py` | `clusterGA` |

`<ms>` has `/` replaced by `_`. `pipeline.py` no longer calls `ClipCal.py`;
clipping is inside `kMS.py` (`--ClipTh 10`). A rerun overwrites the log of each
step it runs; skipped steps keep theirs.

**No log file:** `MergeSols.py`, `SmoothSols.py`, `InterpSols.py`,
`CleanSHM.py`, `pwd`, `mkdir`, monitors, `remove_columns.py`, `offsets.py`,
`redo_DI` programs — console only.

**Format:** line 1 the command, following lines time-stamped, last line exit
status.

```text
Running process with command: env DDF_FORCE_NOT_USE_MPI=1 MakeMask.py --RestoredIm=image_phase1.app.restored.fits --Th=10 --Box=50,2
2026-11-05 09:34:13: Warning: a bytes-like object is required, not 'str'
...
2026-11-05 09:34:13:  - 09:34:13 MakeMask                  | writting image image_phase1.app.restored.fits.mask.fits
Process terminated with return value 0
```

Check ends with `head -n 1` / `tail -n 1`. A log without a last line is still
running, killed, or failed and hanging (`kMS.py`); search `exception raised`
too, as a hanging program's final lines may never reach the log. DDFacet and
killMS lines inside logs have their own format ([DDFacet log format](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/log-format.md)).

In MPI mode there is no `logs/DDF-<image>.log`: DDFacet runs inside the ranks,
leaving `<image>.log` and per-rank caches; `kMS.py` logs stay on the node that
ran them ([MPI](../explanation/mpi.md)).

## Monitor and register files

`monitor_dir` chooses the CSV directory: unset/empty/`None` → `$HOME`; `.` →
run directory; other path → created if missing. `pipeline.py` exports
`DDF_MONITOR_DIR`. `DDF_register.<host>_<rank>_<node>.csv` gets start/stop
lines from DDFacet's `ClassRegister`:

```text
1793870269.3050015,[DDFacet] image_dirin_SSD_m_c,Imaging
1793870356.4804754,[DDFacet] image_dirin_SSD_m_c,Stop
```

Unix seconds: the image took 87 s.

## Measuring time

`analyse_logs.py` in the run directory reads first/last timestamps of
`logs/`, sorts by step kind from names, prints a table and draws a pie chart
(`MPLBACKEND=Agg` without display):

```text
Operation                 Time(s)
---------------------------------
Clipcal                        49
DDF dirin                     428
DDF phase 60sb                 90
DDF amp-phase 60sb            201
DDF full NS                   142
DDF full                      270
DDF full low                 1163
KillMS DIS0                    80
KillMS DDS0                    71
KillMS DIS1                   153
KillMS DDS1                    89
KillMS DIS2                   534
KillMS DDS2                   477
KillMS DDS3                   924
DDF predict                    11
---------------------------------
Total time 4682 seconds -- 0.05 days
```

It counts only commands with logs, leaves out `MergeSols`/`SmoothSols`/
`InterpSols`, and counts `DDF-Predict_DDS2.log` under `KillMS DDS2`, so the
total is shorter than the run. `Clipcal` appears only with legacy logs or
`cubical_data`.

## See also

[Output products](output-products.md), [Options: control](options.md#section-control),
[Troubleshooting](../how-to/troubleshooting.md).
