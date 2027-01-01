# Validated versions

The version set this branch was last validated with. Update this file when the set
changes.

`install/install_uv_adastra.sh` records the same commits in a comment but does not
enforce them: a clone follows the branch head, and `DDFACET_REF` / `KILLMS_REF` pin a
commit when a run has to be reproduced.

| Repository | Reference | Notes |
| --- | --- | --- |
| `mhardcastle/ddf-pipeline` | `HackathonRennes_June26_Adastra_CI` (`638cf7c`; pipeline `5ad6460` + noWriteCol smoke fixes) | pipeline + CI/CD |
| `cyriltasse/DDFacet` | `HackathonRennes_June26_Adastra_CI` (`58543529`; code identical to `9342496d`) | imaging |
| `cyriltasse/killMS` | `HackathonRennes_June26_Adastra_CI` (`58fa22b`; adds `/dev/shm` guard and `AsyncPredict` fallback) | calibration |

The cluster runs recorded below used the previous heads (`8413e4d5`, `7fc09327`). Both
Adastra branches have since been **rewritten** by the main developer: those commits now
live only on `HackathonRennes_June26_Adastra_mpiSmooth`, and the new heads change
`JonesZarrIO` (DDFacet) and the solver (`killMS`, `UpdateWeights` removed).

Two fixes sit on top of the new heads:

- ddf-pipeline `9387c5d`: the per-node mslist fix (`utils/pernode.py`,
  `node_mslist_dict`, `per_node_config`). It only bites above 12 nodes now that
  `mslist = big-mslist` (12 MS), but it removes the `KeyError` and the silently skipped MS.
- DDFacet `9342496d`: the atomic writes (`ModAtomicSave`, 9 unit tests).

The new heads were first re-run on the cluster for the 1-node simulated smoke on Adastra
(job `6299249`, 2026-12-18, `e2c37cc` / DDFacet `9342496d` / killMS `eb27de4`):
`COMPLETED 0:0`, elapsed `00:35:21`, MaxRSS/rank 3.0 GB, smoke `PASS` against
`tests/data/smoke_reference_june26.json` (mean 3.17 %, std 0.40 %, p1 0.70 %, p99
1.08 %, max 1.63 %). The Adastra 12-node 1-rank LoTSS big run (job `6334097`,
2026-12-31, 24 MS, 192 threads/rank) completed `05:00:49` and passed the LoTSS smoke
reference (see `docs/runs.md`); the 12-node 2-rank run is queued.

The same heads were used for the multi-rank simulated smoke matrix on Adastra: 1 node ×
2 ranks (job `6323862`), 3 nodes × 2 ranks (`6323897`), 3 nodes × 3 ranks (`6323899`) and
6 nodes × 2 ranks (`6323454`) all completed with smoke `PASS`. The 12 nodes × 2 ranks
run (`6323898`) deadlocked because it had 24 MPI ranks for 12 MS; the pipeline now
rejects that configuration at startup (`59ba68a`). The realistic LoTSS big 6 nodes × 2
ranks run (`6324418`, 24 MS) completed in `05:12:43` and passed the LoTSS smoke
reference (see `docs/runs.md`).

## Status

**Adastra (GENOA)** — validated on this branch, two runs at each size, on the simulated
dataset with 12 MS in both lists (`mslist = full_mslist = big-mslist.txt`) and
`NCPU_DDF = NCPU_killms = 192`:

| nodes | runs | elapsed | MaxRSS/rank | smoke |
| --- | --- | --- | --- | --- |
| 1 | 1 | 00:35:21 | 3.0 GB | PASS |
| 3 | 2 | 00:33:12 (first) | 4.7 GB | PASS |
| 6 | 2 | 00:24:00 and 00:29:08 | 3.9 and 3.7 GB | PASS |
| 12 | 2 | 00:25:07 (first) | 3.6 GB | PASS |

All runs `COMPLETED 0:0`, one MPI rank per node, no `Traceback`, final image present.
The 1-node run (job `6299249`) used the new heads (`e2c37cc`, DDFacet `9342496d`,
killMS `eb27de4`); the 3/6/12-node runs used the previous heads. Twelve ranks at 12
nodes, six at 6, three at 3, one at 1.

Run-to-run spread over the three pairs: mean **2.3 / 0.4 / 3.1 %**, std **0.7 / 1.0 /
0.7 %**, max **1.6 / 1.9 / 2.0 %** (3 / 6 / 12 nodes). Pixel-level difference stays at
`rms_ratio` 0.24–0.37 and the facet partition moves by 3.6–7.2°: reproducibility is
statistical, as documented in ADR-0003, not pixel-level or solution-level.

The smoke reference is per machine **and per configuration**:
`tests/data/smoke_reference_june26.json` was pinned from the four 3/6-node runs and
passes all five statistics at 12 nodes (worst 2.3 % against a 5 % tolerance).

**Jean Zay (cpu_p1)** — three pairs, 3, 6 and 12 nodes, same dataset and configuration
(`NCPU_DDF = NCPU_killms = 40`; jobs `1162858`, `1168712`, `1171985`, `1256076`,
`1267077`):

| | 3 nodes | 6 nodes | 12 nodes |
| --- | --- | --- | --- |
| mean spread | 0.12 % | 5.76 % | 3.63 % |
| std | 0.37 % | 1.0 % | 1.2 % |
| p1 | 0.06 % | 0.6 % | 1.2 % |
| p99 | 0.24 % | 0.8 % | 1.5 % |
| max | 0.29 % | 1.0 % | 2.6 % |
| facet positions | 9.3e-06 rad | 7.1e-06 rad | **6.3e-02 rad (3.6°)** |
| gains | p50 3.3 / max 8.8 % | 3.2 / 9.5 % | incomparable |

Pixel difference `rms_ratio` 0.24–0.35 at all sizes. The facet partition is identical at 3
and 6 nodes but **differs at 12** (3.6°), as on Adastra: the determinism is not a property
of the machine, it holds while the job is small enough for the clustering input to be
stable, and breaks when each rank carries a single MS. The gains are therefore comparable
at 3 and 6 nodes (degeneracy-projected residual p50 ~3 %, max ~9 %, one antenna at ~80 % of
the slot gain scale) and incomparable at 12.

The `mean` spread is the deconvolution depth, not the mask: at 6 nodes the final masks were
identical (49,134 against 49,125 pixels, 5.17 %) and the model peaks agreed to 0.3 %, but
the model differed by 10 % RMS, so the clean splits the flux differently and `mean` — a
flux scale — moves while the other four statistics hold to ~1–2.5 %. The 6- and 12-node
second runs used nodes already warmed by the first, which explains 10:52 against 28:32 and
10:32 against 27:19.

The smoke statistics are checked against `tests/data/smoke_reference_june26.json`, shared
with Adastra, with `mean` at 10 %: the 3-node runs agree to 0.3–1.0 %, the 6-node runs to
2.5–3.1 %, the 12-node runs to 0.7–2.9 %.

**Jean Zay new heads and multi-rank smoke (2026-12-20)** — ddf-pipeline `28400a9`,
DDFacet `9342496d`, killMS `eb27de4`, simulated dataset (12 MS in both lists):

| layout | job | elapsed | MaxRSS/rank | smoke |
| --- | --- | --- | --- | --- |
| 1 node × 1 rank × 40 threads | `48573` | 00:27:09 | 31.4 GiB | PASS |
| 1 node × 2 ranks × 20 threads | `48574` | 00:15:56 | 16.2 GiB | PASS |
| 3 nodes × 2 ranks × 20 threads | `48575` | 00:09:48 | 6.9 GiB | PASS |
| 12 nodes × 1 rank × 40 threads (a) | `48576` | 00:07:38 | 0.37 GiB | PASS |
| 12 nodes × 1 rank × 40 threads (b) | `48577` | 00:08:03 | 0.57 GiB | PASS |

All five `COMPLETED 0:0`, no `Traceback`, final images present; the 12-node pair with
the new heads completes the Jean Zay revalidation (worst deviation from the June26
reference 2.35 %). The 1-node and 2-rank-per-node layouts were previously untested on
Jean Zay.

**Jean Zay LoTSS big (2026-12-22/28)** — ddf-pipeline `5ad6460`, DDFacet `9342496d`
(`58543529` docs-only CI commit), killMS `58fa22b`, real 24-MS dataset with
`imsize = 10000`, `cellsize = 3`: 6 nodes × 1 rank × 40 threads (job `219573`)
`COMPLETED 0:0`, elapsed `14:43:24`, final restored images present, smoke `PASS`
against `tests/data/smoke_reference_lotss.json`; at `DDS3_full_slow` the `AsyncPredict`
fallback switched to per-antenna prediction without `SIGBUS`, run directory total
1 147.04 GiB. The 12 nodes × 1 rank run (job `314673`, 2026-12-24) `COMPLETED 0:0`
in `08:59:17`, smoke `PASS`, run directory 1 315.81 GiB. The 3 nodes × 1 rank
(job `350208`, 2026-12-26) and 24 nodes × 1 rank (job `492069`, 2026-12-27) runs
completed in `1-01:58:25` and `06:05:40`, both `COMPLETED 0:0` and smoke `PASS`;
run directories 1 055.43 GiB and 1 637.15 GiB. See `docs/runs.md` and
`docs/machines/jean-zay.md`.

## Checks

- `pytest -q`: 55 unit tests (utils modules, tools and comparison helpers).
- `slurm/adastra.slurm` runs `scripts/smoke_check.py` when `DDF_SMOKE_CHECK=1`, with
  `tests/data/smoke_reference_june26.json` (override with `DDF_SMOKE_REFERENCE`).
