# Developing ddf-pipeline

*[All guides](../README.md) · [ddf-pipeline](../../README.md)*

For people who change ddf-pipeline. You need Python and shell; no radio
astronomy. Read [Source tour](source-tour.md), then [Contribute](contribute.md).

## Checks before reporting a change

```bash
source init_dev_venv.sh
python -m pytest -q                         # 55 unit tests; no DDFacet/killMS import
python -m compileall -q utils scripts       # syntax check (CI runs this too)
bash -n install/*.sh slurm/*.sh slurm/*.slurm   # after touching shell scripts
```

The unit suite needs numpy, psutil, pytest and future only. A changed step
must also be exercised on a small run; see the notes on restart and MPI
behaviour in [Restart logic](../../explanation/restart-logic.md) and
[MPI](../../explanation/mpi.md).

## Guides

| Guide | Goal |
| --- | --- |
| [Source tour](source-tour.md) | Find your way through the code in reading order |
| [Contribute](contribute.md) | Propose the change to the project |

## Read alongside

- [What the pipeline does](../../explanation/pipeline-stages.md)
- [How the pipeline drives DDFacet and killMS](../../explanation/driving-ddfacet-and-killms.md)
- [Restart logic](../../explanation/restart-logic.md)
- [MPI](../../explanation/mpi.md)
- [Source layout](../../reference/source-layout.md)
