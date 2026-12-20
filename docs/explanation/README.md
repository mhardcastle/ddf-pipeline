# Explanations

*[ddf-pipeline](../README.md) · [How-to](../how-to/README.md) · [Reference](../reference/README.md)*

How ddf-pipeline works and why it is built this way. These pages ask for no
action; they explain the reasons and name the real functions, options and
files so you can read them with the code open. They describe version 0.1.0 of
branch `HackathonRennes_June26_Adastra_CI`, including stages it cannot run.

## Understanding a run

| Page | Question |
| --- | --- |
| [What the pipeline does](pipeline-stages.md) | What are the stages, in which order, and why? |
| [The self-calibration loop](self-calibration-loop.md) | Why does the loop work, and what keeps it from going wrong? |
| [Masks](masks.md) | What are the masks, and how does each lead to the next? |
| [Bootstrap and astrometry](bootstrap-and-astrometry.md) | How are flux scale and positions corrected, and what happens here? |

## Understanding the machinery

| Page | Question |
| --- | --- |
| [How the pipeline drives DDFacet and killMS](driving-ddfacet-and-killms.md) | How does a line of `main()` become a command line? |
| [Restart logic](restart-logic.md) | What does a rerun skip, and when is that safe? |
| [MPI](mpi.md) | How is a run spread over nodes and ranks? |

## Understanding the context

| Page | Question |
| --- | --- |
| [The LoTSS context](lotss-context.md) | What was the pipeline made for, and how does this tree compare with the papers? |

Start with [What the pipeline does](pipeline-stages.md). If radio astronomy
is new, read the [foundations](../foundations/README.md) first.
