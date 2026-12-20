# Prepare the machine: hardware and memory

*[All guides](README.md) · [ddf-pipeline](../README.md)*

Decide whether a machine can carry a run, and prepare it. A LoTSS field needs
far more than an ordinary server; a run short of memory can die after a day of
work, so check first.

Figures for a full LOFAR field come from the manual (not measured here).
Figures for small fields were measured on simulated data; they show how the
needs behave.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| Linux machine (`/dev/shm`) | Yes | You or your centre |
| Administrator rights | Optional, steps 2–3 | Administrator |

## The steps

1. Compare the machine with the need.
2. Make `/dev/shm` large enough.
3. Set kernel and swap options.
4. Limit numerical library threads.
5. Put cache and data on fast disks.

## 1. Compare the machine

Manual figures for a full reduction of LOFAR data:

| Resource | Figure |
| --- | --- |
| Physical memory | at least 192 GB |
| Good configuration | 256 GB and 32 cores: full reduction in 4–5 days |
| Fast storage | several TB, ideally directly attached, for a 48-MHz, 8-h data set |
| Swap | about 100 GB |
| Hyperthreading | no significant advantage; can be disabled |

Two memory kinds matter:

- *Process memory*: what each program uses for itself.
- *Shared memory*: arrays several processes read at once. DDFacet workers need
  the same large arrays; Linux exposes shared memory as files in `/dev/shm`.

Shared memory counts as memory: on 256 GB, a 256 GB `/dev/shm` does not add
memory, it lets shared memory take all of it. A LoTSS image of 20,000 pixels
per side has 400 million pixels, 1.5 GiB for one 4-byte image; DDFacet holds
many at once per facet and band, plus correction kernels.

Small runs do not predict large ones. Simulated runs on four processes:

| Run | Image | Directions | Peak memory | Peak `/dev/shm` |
| --- | --- | --- | --- | --- |
| small simulated field | 720 px of 30″ | 5 | 6.1–7.2 GiB | 2.4 GiB |
| same, calibration/mask options at defaults | 720 px of 30″ | 5 | 3.2 GiB | 2.4 GiB |
| half the data | 300 px of 60″ | 4 | 4.3 GiB | 3.5 GiB |

The smallest image has the largest `/dev/shm` peak: image size alone does not
set the need. The first two runs differ by four options, and memory doubles.
Likely cause: lower mask thresholds make larger deconvolution islands, whose
matrices grow as the square of the island size (per process, outside
`/dev/shm`).

A new stage can need more than all others: a low-resolution stage died of
SIGBUS with 3 GiB of `/dev/shm`, although the run before it fitted, and it
reached 3.4 GiB of 4.

Leave a margin. Under a 6 GiB limit a small run lost a `DDF.py` worker and the
program waited for ever ([Troubleshooting](troubleshooting.md#the-run-hangs)).
Short runs stop before the last deconvolutions and hide the peak. On your data
watch `df -h /dev/shm` and memory in the first long runs.

## 2. Make `/dev/shm` large enough

A *mounted* file system is attached to the directory tree. Linux mounts
`/dev/shm` with a size limit, half of memory by default. When shared memory
reaches it, the next write kills the process with `SIGBUS`. On a 256-GB
machine, as root:

```text
mount -o remount -o size=256g /dev/shm
```

Check without rights:

```sh
df -h /dev/shm
```

The change lasts until reboot. Without rights, ask your administrator or use
a smaller `imsize`/fewer directions. Some systems also set a per-user quota
that DDFacet's startup check cannot see; if a run dies of SIGBUS with
`/dev/shm` apparently below its size, ask about quotas. In a Docker container
`/dev/shm` is 64 MiB unless you pass `--shm-size`.

## 3. Kernel and swap options

Recommended for a LoTSS field, needs administrator rights. The first turns off
one form of memory compaction (rearranging memory for large pages), which
costs time under load.

```text
echo never > /sys/kernel/mm/transparent_hugepage/defrag
```

Also keep about 100 GB of swap. Without rights, expect slower runs and less
margin when memory is short.

## 4. Limit numerical library threads

DDFacet and killMS already spread work over processes. If each process also
starts one thread per core in its numerical library, cores are shared over
many times. Set in the job environment (the SLURM env and `init_dev_venv.sh`
do this):

```sh
export OPENBLAS_NUM_THREADS=1
export OPENBLAS_MAX_THREADS=1
```

## 5. Put cache and data on fast disks

DDFacet's cache (directories `*.ddfcache`) is read and written heavily. It
lives in the working directory by default; on a real field the manual counts
about 1 TB. Move it to fast local disk:

```ini
[control]
cache_dir=/local/scratch/P123+45
```

If that directory does not exist on the machine, the pipeline silently falls
back to the working directory; create it in the batch script. Every start
clears the caches of both lists anyway, whatever `[control] clearcache` says
([Restart logic](../explanation/restart-logic.md)).

## Set the number of processes

By default `[machine] NCPU_DDF` and `NCPU_killms` take the processors the
process may use. On a shared node or for reproducible runs, set them; they
must not exceed the resources the job is given:

```ini
[machine]
NCPU_DDF=32
NCPU_killms=32
```

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| `killed by signal SIGBUS` in a DDFacet log | `/dev/shm` full or quota | enlarge it; reduce `imsize`, `ndir`, `nfacets_di` |
| Status 137 or `Killed` | kernel OOM killer or job memory limit | larger machine or smaller image |
| `DDF.py` log stops at `Deconvolve small islands`, one core busy | a worker killed; program waits for ever | [Troubleshooting](troubleshooting.md#the-run-hangs) |
| Every step much slower than expected | library threads compete with processes | `OPENBLAS_NUM_THREADS=1` |

See also [Run under a batch scheduler](batch-scheduler.md) and
[Write a parset](write-a-parset.md).
