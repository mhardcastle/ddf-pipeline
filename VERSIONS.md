# Validated versions

The version set this branch was last validated with. Update this file when the
set changes.

`install/install_uv_adastra.sh` records the same commits in a comment but does
not enforce them: a clone follows the branch head, and `DDFACET_REF` /
`KILLMS_REF` pin a commit when a run has to be reproduced.

| Repository | Reference | Notes |
| --- | --- | --- |
| `mhardcastle/ddf-pipeline` | `HackathonRennes_June26_Adastra_mpiSmooth` | pipeline, MPI smoothing |
| `cyriltasse/DDFacet` | `HackathonRennes_June26_Adastra_mpiSmooth` (`8413e4d5`) | imaging |
| `cyriltasse/killMS` | `HackathonRennes_June26_Adastra_mpiSmooth` (`7fc09327`) | calibration |

## Status

- **Adastra (GENOA)**: installed from this branch with
  `install/install_uv_adastra.sh` (Python 3.12, Cray MPICH 9.0.1). No end-to-end
  run is recorded here yet.
- **Jean Zay (cpu_p1)**: the validated lineage there is
  `HackathonRennes_no_futures`, with DDFacet `ef582a2d` and killMS `f80239b`.
  This branch requires Python >= 3.11 and has not been run on Jean Zay.

## Checks

- `pytest -q`: 35 unit tests (utils modules, tools and comparison helpers).
- `slurm/adastra.slurm` runs `scripts/smoke_check.py` when `DDF_SMOKE_CHECK=1`.
