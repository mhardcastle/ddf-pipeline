# How-to guides

*[ddf-pipeline](../README.md) · [Reference](../reference/README.md) · [Explanations](../explanation/README.md)*

Each guide gives the steps to one goal for a reader who knows the basics.
For real data, start with [Install ddf-pipeline](install.md), [Prepare the
data](prepare-data.md) and [Write a parset](write-a-parset.md).

## Before a run

- [Install ddf-pipeline](install.md): installers, dependencies, environment.
- [Prepare the data](prepare-data.md): from delivered data to a working
  directory with its two MS lists.
- [Write a parset](write-a-parset.md): settings, overrides, silent mistakes.
- [Start from the LoTSS parsets](lotss-parsets.md): reduce a survey field from
  a `tier1` parset.
- [Hardware and memory](hardware-and-memory.md): machine requirements,
  `/dev/shm`, cache.
- [Catalogues and databases](catalogues.md): what each stage needs from
  outside, and how to turn it off.

## During a run

- [Run under a batch scheduler](batch-scheduler.md): the SLURM launchers and a
  clean stop before the time limit.
- [Run in MPI mode](mpi-mode.md): several nodes and ranks, startup checks.
- [Restart a run](restart.md): continue after a stop, crash or time limit;
  repair what a kill leaves.
- [Stop a run with a signal](stop-with-a-signal.md): stop at the next step,
  nothing half-written.

## After a run

- [Check the quality](quality-checks.md): tell a good image from a bad one.
- [Make a mosaic](mosaics.md): combine pointings into one image.
- [Extract a target](extract-a-target.md): cut a source out and calibrate it
  further.
- [Spectral and polarisation products](spectral-and-polarisation.md): band and
  Stokes images by hand.
- [Clean up and archive](clean-up-and-archive.md): free disk, keep what matters.

## At any time

- [Troubleshooting](troubleshooting.md): messages and fixes.

## For developers

- [Development guides](develop/README.md): read, understand and contribute to
  the code.

## Where to start

For a first real field: [Prepare the data](prepare-data.md), [Hardware and
memory](hardware-and-memory.md), [Start from the LoTSS parsets](lotss-parsets.md),
in that order.
