# Troubleshooting

*[All guides](README.md) · [ddf-pipeline](../README.md)*

Find what happened, then look up the message. Unless a row says otherwise,
cases were provoked on small simulated runs; none was seen on real LOFAR data.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| Console output of the run in a file | Yes: some steps leave no other trace | You |
| Working directory with `logs/` | Yes | You |

## Find what happened

**1. Read the end of the console.**

```text
grep -a -n -E "FAILED to run|NotImplementedError|Successfully ran|Configuration error" pipeline.out | tail -n 5
```

A failed command ends with `FAILED to run` and a traceback from `pipeline.py`;
the cause is above it in that command's log. If the console stopped with
neither, the run may have hung.

**2. Read the failed step's log.** No log means the program was `MergeSols.py`,
`SmoothSols.py` or `InterpSols.py` (console only), or the step failed before
logging.

| Program | Log in `logs/` |
| --- | --- |
| `DDF.py` | `DDF-<image>.log` |
| `kMS.py` | `KillMS-<ms>_<solutions>.log` |
| `MakeMask.py` | `MM-<image>.log` |
| `MaskDicoModel.py` | `MaskDicoModel-<mask>.log` |
| `MakeCatalog.py` | `MakeCatalog-<image>.log` |
| `ClusterCat.py` | `MakeCluster-<image>.log` |

Each log names its command on line 1, stamps each line, and ends with
`Process terminated with return value N`. No last line means still running,
killed, or failed and hanging (`kMS.py` can).

**3. Save the logs before restarting** (a restart overwrites the log of each
step it reruns):

```text
cp -a logs logs-$(date +%Y%m%d-%H%M)
```

**4. Keep console order.** With output redirected, set `PYTHONUNBUFFERED=1`.

## Harmless messages

- `fatal: not a git repository`, `Welcome to ddf-pipeline, version unknown`:
  the version comes from Git; no effect.
- `SyntaxWarning: invalid escape sequence`: from a pattern in `utils/options.py`.
- `Warning: a bytes-like object is required, not 'str'`: printed by DDFacet's
  terminal module.
- `mpi4py properly initialised, but size=1, not using MPI mode.`: normal serial
  run.
- Debug lines `LDSLDFKJLD 1`, `BBBB`, `CCCC`, the options dictionary printed
  twice, and killMS's `keywords={...}`.

## The run stops at once

| Message | Cause | Fix |
| --- | --- | --- |
| `Configuration error: ... has N MS for M MPI ranks` | fewer list entries than ranks | fewer nodes/ranks or more MSs ([MPI](mpi-mode.md)) |
| `... has blank MS entries at line(s) ...` | blank line/entry in list | remove it |
| `MS list must be specified` | `[data] mslist` unset or `[Data]` misspelt | [Write a parset](write-a-parset.md) |
| `TypeError: expected str ... not NoneType` | `[data] full_mslist` unset | set it (may equal `mslist`) |
| `Table ... does not exist` / `Failed to open table ...` | list names missing MS | correct list |
| `MSs lists not consistent: ...` | small-list MS missing from full list | correct lists |
| `Dataset does not contain the column "..."` | wrong `[data] colname` | set the data column |
| `You need to define the environment variable DDF_PIPELINE_CATALOGS ...` | `$$` in parset | [Catalogues](catalogues.md) |
| `Catalog ... does not exist` | named catalogue missing | provide it or `None` |
| `NotImplementedError: Subtraction not implemented in this version yet` | `[image] do_wide=True` | `False` |
| `NotImplementedError: Redofrom not implemented in this version yet` | `[control] redofrom` set | unset |
| `AttributeError: 'Process' object has no attribute 'cpu_affinity'` | macOS (unsupported) | Linux or container |

## Early stages

**`NameError: name 'stop' is not defined` in `kMS.py` at first calibration.**
`[machine] NCPU_killms` < 4; the DI solve asks for `NCPU_killms//4` chains
(0). Set ≥ 4.

**`Provided external mask is empty! Will not continue.`** No catalogue or
region gave the mask content. Set `[masking] force_disable_extmask=True` or
give a catalogue.

**`KeyError: 'Comp'` in `DDF.py` at `image_dirin_SSD_m`.** Either the first
deconvolution found nothing, or the pipeline is imaging a zero column. Check:

```text
grep -a -m 1 "Dirty image peak" logs/DDF-image_dirin_SSD.log
```

- peak `0 Jy` with `(min, max) = (0, 0)`: `colname` points to a zero column
  (`CORRECTED_DATA` created by an earlier run). Set `colname` to the data
  column.
- real peak: nothing passes the first threshold; lower the first value of
  `[masking] thresholds` (default 15).

Delete `image_dirin_SSD*` and their masks, then restart.

**`There are less sources than clustering directions (4 vs 5)`.**
`ClusterCat.py` needs at least `ndir` sources from the first image. Lower
`ndir`, or lower `[masking] clustering_threshold` (default 10). After changing
the threshold, delete the catalogue and cluster file; `MakeCatalog.py` reuses
a catalogue it finds:

```text
rm -f image_dirin_SSD_m.app.restored.pybdsf.* image_dirin_SSD_m.npy.ClusterCat.npy
```

**`QhullError: QH6154 ... Initial simplex is flat` in `ClusterCat.py`.**
`ndir` small with few sources. Clustering fixes random seeds so retrying the
same catalogue changes nothing; set `ndir` ≥ 5, change `clustering_threshold`
and delete the catalogue, or give `[image] clusterfile`.

**`ValueError` in `MergeSols.py` at first smoothing.** Small list holds one
MS; merging needs two. [Prepare the data](prepare-data.md).

**`Solutions have got to be equally spaced in frequency` / `doesn't have the
same width`.** Sub-bands not on one regular grid (`MergeSols.py`).

**`NotImplementedError: Bootstrap not implemented in MPI version`.**
`[control] bootstrap=True`. Set `False`; restart skips finished steps.

## Late stages

**`NotImplementedError: Spectral restored mode ...` / `Pol cubes not
implemented yet`.** Final image exists; set the option `False`
([Spectral and polarisation](spectral-and-polarisation.md)).

**`ModuleNotFoundError: No module named 'requests'`, `offsets.py: not found`,
or a failed `DDF.py` on `facet-offset.txt`.** `[offsets] method` set; keep
`method=None` ([Catalogues](catalogues.md)).

## A process dies of a signal

**`killed by signal SIGBUS` or status >128.** Exceeds `/dev/shm`, or a
per-user quota. The DDFacet log shows `worker ... killed by signal SIGBUS`. Not
a bug. Enlarge `/dev/shm` or reduce `imsize`, `ndir`, `nfacets_di`
([Hardware and memory](hardware-and-memory.md)).

**`Killed` or status 137.** Kernel OOM killer or job limit; shared memory
counts. If a worker is killed, the program may hang instead.

**`FileNotFoundError` under `/dev/shm`, or `error on island` while another run
is active.** Two runs on one machine: every `pipeline.py` start, failed
command and clean stop runs `CleanSHM.py`, removing the shared memory of all
your DDFacet/killMS processes on that machine. Use two accounts or containers
for two runs. Two users do not disturb each other.

## The run hangs

`pipeline.py` learns of failure from exit status and sets no timeout; a
program that never ends hangs the run with no `FAILED to run`. Under a
scheduler it idles until the time limit. Three known cases:

**Last log complete, no program running, `pipeline.py` waits for ever.**
`[masking] rmsfacet=True` making a low-resolution image: `get_rms_map3` starts a
process per direction, then loops `while mp.active_children()` reading results;
when the last child has sent its result but not exited, it waits for one more.
In 20 direct calls it hung 20 times. Same function serves `mosaic.py
--read_noise` and `make_facet_noise.py`. Recognise it when `pipeline.py` has no
running child (`ps --ppid 12345`). Stop it, set `[masking] rmsfacet=False` and
restart; the extended mask then uses one noise level for the image.

**`kMS.py` log stops, no CPU use, step never ends.** After a failure with
workers started, `kMS.py` stays alive idle. No `FAILED to run`, log has no last
line, `ClipCal.py` not started. The console may never show `Some distributed
jobs have failed`; search for `exception raised`:

```text
grep -a -n "exception raised" logs/KillMS-*.log
```

Stop both `kMS.py` and `pipeline.py`:

```text
pkill -9 -u $USER -f "kMS.py --MSName"
pkill -9 -u $USER -f "pipeline.py my-field.cfg"
CleanSHM.py
```

Fix the cause, delete the solution file of that MS if present, and restart.
Example trigger: `[solutions] dt_slow=0.14` on 8-second steps.

**`DDF.py` uses one core fully, log stops at `Deconvolve small islands`.**
A worker was killed (memory limit) and `DDF.py` waits in `DeconvListIsland` for
ever; children show `<defunct>`. Look for a kill in container memory events.
Stop, give more memory or a smaller `NCPU_DDF` (each process holds its own
island); a restart repeats the step (no restored image).

**killMS or DDFacet makes no progress.** Long `Initialise islands` with
deconvolution mode `SSD` is normal and grows with islands. Check `top` and the
log end.

## Run ends, result is bad

- **Intrinsic images wrong by a huge factor:** `BeamModel=LOFAR` on data
  without LOFAR station tables gives a zero beam with no error; set
  `BeamModel=None` (or `EveryBeam` with EveryBeam).
- **First images empty, run stops at third:** zero `colname` column, above.
- **One MS missing from images, odd images after a kill:**
  [Restart a run](restart.md).
- **Noise does not fall from stage to stage:** the run is a fixed sequence; it
  continues and reports success. Check directions and mask/model flux
  ([Check the quality](quality-checks.md)).

## Options that do nothing

Misspelt options in a parset, options from older versions, misspelt
`exitafter` values are ignored. A command-line option that does not parse
prints `Cannot parse option` and continues. Section names are case-sensitive
in files; option names are case-sensitive on the command line.

**`dryrun` is not a safe test.** `[control] dryrun=True` skips the programs but
still adds `IMAGING_WEIGHT`, `CORRECTED_DATA`, `MODEL_DATA`, leaves an empty
`image_dirin_SSD_m_c.app.restored.fits`, and stops at the first step needing a
skipped result. Use `exitafter=initial` on a copy.

## Related

- [Restart a run](restart.md)
- [Hardware and memory](hardware-and-memory.md)
- [Logs](../reference/logs.md)
- Support through issues on <https://github.com/mhardcastle/ddf-pipeline>.
