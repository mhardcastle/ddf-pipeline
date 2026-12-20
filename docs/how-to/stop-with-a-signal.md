# Stop a run with a signal

*[All guides](README.md) · [ddf-pipeline](../README.md)*

The signal USR1 asks `pipeline.py` to stop when the program now running has
finished. A clean stop leaves every finished step whole. A kill leaves a step
half-written and needs [Restart a run](restart.md).

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| A running `pipeline.py` started by you | Yes | You |
| `[control] catch_signal=True` | Yes (default) | You |
| A shell on the run machine | Yes | You |

## 1. Find the process

```text
pgrep -a -u $USER -f pipeline.py
```

```text
12345 python .../bin/pipeline.py first-run.cfg
```

The first column is the process identifier. If you started the run from a
shell script, `$!` held it.

## 2. Send the signal

```text
kill -USR1 12345
```

The manual suggests `pkill -USR1 -f pipeline.py`, which signals every process
whose command line contains `pipeline.py` — another run of yours, or an editor
with the file open. Prefer the process identifier. A wrapper such as
`timeout pipeline.py ...` receives the signal and the pipeline never does.

The signal must reach `pipeline.py` and nothing else. Measured on small
simulated data:

| Signal reaches | What happens |
| --- | --- |
| `pipeline.py` alone | notes the request; running program continues; stops at next step |
| a standalone `DDF.py` | nothing; finishes with status 0 |
| a standalone `kMS.py` | dies at once, status 138 |
| the whole process group | current program is lost; `pipeline.py` reports `FAILED to run ... return value is -10` and stops like a failure |

A *process group* is a program and the processes it starts; `kill -USR1 --
-12345` signals all of them. Check what your scheduler or wrapper does
([Run under a batch scheduler](batch-scheduler.md)).

## 3. Wait for the stop

`pipeline.py` prints at once:

```text
Signal handler called with signal 10
```

It lets the current program finish, then checks before starting a DDFacet
image, mask, model step, or each MS of a killMS step. On a LoTSS field that
can take hours. A second signal changes nothing.

When it stops, the pipeline clears shared memory and ends with a traceback
ending:

```text
RuntimeError: Caught user-defined exception, terminating gracefully
```

and exit status 1. It looks like a crash; it is the normal end of a clean stop,
and batch systems mark the job failed.

## 4. Start the run again

Run the same command in the same directory; finished steps are skipped
([Restart a run](restart.md)).

## What a clean stop left

On a small simulated run, the signal was sent as `image_phase1` started:

- `DDF.py` finished the image 185 s later;
- the pipeline exited 1 without starting another program;
- every log was complete, and `/dev/shm` held none of DDFacet's arrays.

## Variations

- `[control] catch_signal=False`: `pipeline.py` does not handle USR1; the
  signal kills it at once.
- `[control] exitafter=<value>`: stop at a chosen stage with exit status 2.
  Values tested by the code, in order: `initial`, `dirin`, `dirin_di`,
  `phase`, `ampphase`, `ampphase_di`, `fullampphase`, `fulllow` (and
  `cleanup`/`bootstrap` exist in code paths that are not reached in this
  branch). An unknown value has no effect.
- Under MPI: see [Run in MPI mode](mpi-mode.md): USR1 is not reliable in MPI
  mode after the first in-process image.

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| Nothing happens for a long time | current step is long | wait; follow `logs/` |
| Process disappears at once, no message | `catch_signal=False`, or signal hit another process | check with `pgrep`; [Restart a run](restart.md) |
| `FAILED to run ...: return value is -10` | signal reached the running program | treat as a kill; [Restart a run](restart.md) |
| `kill: (12345) - No such process` | wrong number or run ended | list processes again |
| `kill: (12345) - Operation not permitted` | another user's process | ask an administrator |

See [Restart logic](../explanation/restart-logic.md).
