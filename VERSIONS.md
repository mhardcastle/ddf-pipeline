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

**Jean Zay (cpu_p1)** — two pairs, 3 and 6 nodes, same dataset and configuration
(`NCPU_DDF = NCPU_killms = 40`; jobs `1162858`, `1168712` and `1171985`):

| | 3 nodes | 6 nodes |
| --- | --- | --- |
| mean spread | 0.12 % | **5.76 %** |
| std | 0.37 % | 1.0 % |
| p1 | 0.06 % | 0.6 % |
| p99 | 0.24 % | 0.8 % |
| max | 0.29 % | 1.0 % |
| facet positions | 9.3e-06 rad | 7.1e-06 rad |
| gains p50 / max | 3.3 / 8.8 % | 3.2 / 9.5 % |

Pixel difference `rms_ratio` 0.24–0.34 in both pairs. The facet partition is **identical**
at both sizes, unlike Adastra (3.6–7.2°): on this machine the clustering converges to the
same facets, so the gains are comparable — degeneracy-projected residual p50 ~3 %, max
~9 %, with one antenna at ~80 % of the slot gain scale in the worst slot.

The 6-node `mean` spread is explained: the final masks are identical (49,134 against
49,125 pixels, 5.17 % each), the model peaks agree to 0.3 % (13.22 / 13.26 Jy), but the
model differs by 10 % RMS. The deconvolution splits the flux differently between model and
residual, which moves `mean` (a flux-scale statistic) while `std`, `p1`, `p99` and `max`
agree to 1 %. The two 6-node jobs ran on the same nodes (`r2i7n8`–`r2i7n13`), which also
explains 10:52 against 28:32 through a warm Lustre cache.

The smoke statistics are checked against `tests/data/smoke_reference_june26.json`, shared
with Adastra: the 3-node runs agree to 0.3–1.0 %, the 6-node runs to 2.5–3.1 %.

## Checks

- `pytest -q`: 35 unit tests (utils modules, tools and comparison helpers).
- `slurm/adastra.slurm` runs `scripts/smoke_check.py` when `DDF_SMOKE_CHECK=1`, with
  `tests/data/smoke_reference_june26.json` (override with `DDF_SMOKE_REFERENCE`).
