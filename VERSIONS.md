# Validated versions

The version set this branch was last validated with. Update this file when the set
changes.

`install/install_uv_adastra.sh` records the same commits in a comment but does not
enforce them: a clone follows the branch head, and `DDFACET_REF` / `KILLMS_REF` pin a
commit when a run has to be reproduced.

| Repository | Reference | Notes |
| --- | --- | --- |
| `mhardcastle/ddf-pipeline` | `HackathonRennes_June26_Adastra_CI` | pipeline + CI/CD |
| `cyriltasse/DDFacet` | `HackathonRennes_June26_Adastra` (`8413e4d5`) | imaging |
| `cyriltasse/killMS` | `HackathonRennes_June26_Adastra` (`7fc09327`) | calibration |

## Status

**Adastra (GENOA)** — validated on this branch, two runs at each size, on the simulated
dataset with 12 MS in both lists (`mslist = full_mslist = big-mslist.txt`) and
`NCPU_DDF = NCPU_killms = 192`:

| nodes | runs | elapsed | MaxRSS/rank | smoke |
| --- | --- | --- | --- | --- |
| 3 | 2 | 00:33:12 (first) | 4.7 GB | PASS |
| 6 | 2 | 00:24:00 and 00:29:08 | 3.9 and 3.7 GB | PASS |
| 12 | 2 | 00:25:07 (first) | 3.6 GB | PASS |

All runs `COMPLETED 0:0`, one MPI rank per node, no `Traceback`, final image present.
Twelve ranks at 12 nodes, six at 6, three at 3.

Run-to-run spread over the three pairs: mean **2.3 / 0.4 / 3.1 %**, std **0.7 / 1.0 /
0.7 %**, max **1.6 / 1.9 / 2.0 %** (3 / 6 / 12 nodes). Pixel-level difference stays at
`rms_ratio` 0.24–0.37 and the facet partition moves by 3.6–7.2°: reproducibility is
statistical, as documented in ADR-0003, not pixel-level or solution-level.

The smoke reference is per machine **and per configuration**:
`tests/data/smoke_reference_june26.json` was pinned from the four 3/6-node runs and
passes all five statistics at 12 nodes (worst 2.3 % against a 5 % tolerance).

**Jean Zay (cpu_p1)** — first pair at 3 nodes on the same dataset and configuration
(`NCPU_DDF = NCPU_killms = 40`; first run job `1162858`):

| | run A | run B | spread |
| --- | --- | --- | --- |
| mean | 0.001686 | 0.001684 | 0.12 % |
| std | 0.1095 | 0.1091 | 0.37 % |
| p1 | −0.1643 | −0.1642 | 0.06 % |
| p99 | 0.1655 | 0.1659 | 0.24 % |
| max | 10.29 | 10.26 | 0.29 % |

Pixel difference `rms_ratio` 0.24 / 0.24 / 0.34. The facet partition is **identical**
between the two runs (`9.3e-06 rad`), unlike Adastra (3.6–7.2°): with the facets aligned
the gains are comparable, and the degeneracy-projected residual is p50 3.3 %, p99 6.6 %,
max 8.8 %, with one antenna at 80 % of the slot gain scale in the worst slot. This is
recorded as an observation for this pair, not yet as a property of the machine.

The first run is marked `FAILED` only because it used the astra reference; its statistics
match the June26 file to 0.3–1.0 %. The second run uses that file.

## Checks

- `pytest -q`: 35 unit tests (utils modules, tools and comparison helpers).
- `slurm/adastra.slurm` runs `scripts/smoke_check.py` when `DDF_SMOKE_CHECK=1`, with
  `tests/data/smoke_reference_june26.json` (override with `DDF_SMOKE_REFERENCE`).
