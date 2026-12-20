# Contribute a change to ddf-pipeline

*[Development guides](README.md) · [ddf-pipeline](../../README.md)*

From a working copy to a proposal the maintainers can review.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| A change that works locally | Yes | You: [Development guides](README.md) |
| GitHub account | To propose | You |
| Repository access | Not required: a fork is enough | |

## 1. Find where the change belongs

The project is <https://github.com/mhardcastle/ddf-pipeline>, by Martin
Hardcastle, Tim Shimwell, Cyril Tasse and Wendy Williams.

Branches differ a lot. This documentation describes `HackathonRennes_June26_Adastra_CI`
(ddf-pipeline 0.1.0), based on the June26 Adastra lineage; DDFacet and killMS
use `HackathonRennes_June26_Adastra`. The validated commit set is in
`VERSIONS.md`. A fix against this branch may not apply to `master`; check the
branch you mean to change, and ask in an issue if unsure.

Support is best-effort through GitHub issues, not email. A short issue with
the command, parset and log gets the best answer.

## 2. Check the change

Follow the checks in [Development guides](README.md): `pytest -q`,
`compileall`, and shell syntax checks. For anything touching a stage, run at
least the part of the sequence that includes it, and rerun once to show that
`restart` skips it. There is no acceptance suite in this repository yet; keep
the command, parset and last lines of output as evidence.

## 3. Conventions

`docs/legacy/developer_notes.md` states the rule: pull requests are welcome if
they keep to the coding style of the current scripts; PEP 8 is not strictly
followed. In practice:

| Convention | Meaning |
| --- | --- |
| A step is a function that can be skipped | tests `options['restart']` and its output file; see [Restart logic](../../explanation/restart-logic.md) |
| Commands go through `run` | never `os.system`, so failures stop the run and logs are written |
| Messages use `report`, `warn`, `die` | they add host and rank |
| Options live in `utils/parset.py` | every option has a description |
| Rank-0 steps use `_mpi_rank0_guard` | masks, catalogues and clustering run on one rank |

## 4. Check MPI mode

Every rank runs `main()`. A step writing a shared file must run on rank 0 and
the others must not wait for a result that never comes. Use the guard as
`make_mask` does; if you cannot test on several ranks, say so in the PR.

## 5. Update documents

If the change alters something a user sees, update the shipped pages under
`docs/` (and `examples/` if options change).

## 6. Propose the change

1. Fork the repository and clone it.
2. Branch from the branch identified in step 1.
3. Commit with a message saying what and why.
4. Open a pull request describing what you ran and saw.

```text
git switch -c fix-mask-box HackathonRennes_June26_Adastra_CI
git add utils/parset.py scripts/pipeline.py
git commit -m "Make the noise box of MakeMask an option"
git push origin fix-mask-box
```

## A good defect report

Include: the commit, the parset and command line, the last output lines and
the failed step's log from `logs/`, and what you expected.

## Related

- [Source tour](source-tour.md)
- [Source layout](../../reference/source-layout.md)
- [Versions](../../../VERSIONS.md)
