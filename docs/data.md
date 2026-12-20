# Datasets and data access

The DDF Pipeline experiments use three datasets plus a shared set of catalogs. All
downloads are public shares on the CNRS sdrive. Keep code and compressed data on `WORK`;
decompress into `SCRATCH` for each experiment.

> **Restart caveat.** `pipeline.py` skips a step whose product exists, without checking
> whether the file is complete. After a kill, repair the last step first
> ([Restart a run](how-to/restart.md)); a fresh decompressed copy is the safe fallback.
>
> **Stale locks.** The archived Measurement Sets contain `table.lock` files; remove them from
> each copy before a run (`find <dir> -name table.lock -delete`) or casacore can deadlock on
> Lustre when two steps touch the same table. Only `table.lock` is a lock — the
> `table.f0/f1/f0i/f1i` files are the StandardStMan/TiledStMan *data* and must be kept.

## Catalogue

### LoTSS L234026 "big" — realistic, several GB
- Measurement Sets (zip export of the folder): <https://sdrive.cnrs.fr/s/azWk38oXb6BwrRS>
  (downloaded by `install/install_data_big.sh` as `lotss-big.zip`, SHA256-pinned)
- List `mslist.txt`: <https://sdrive.cnrs.fr/s/YjPXwZJ62FwX6Jo>
- List `big-mslist.txt`: <https://sdrive.cnrs.fr/s/NRHNdrLGZs6o7a4>
- Configuration `lotss_mpi.cfg`: <https://sdrive.cnrs.fr/s/omnAgeZL5cPHAAn>

### Simulated LOFAR "small" — the smoke test
- Measurement Sets and lists `Sim.tgz`: <https://sdrive.cnrs.fr/s/PNmRiW3zc7XmEwN>
- Configuration `Simul-Hackaton.cfg`: <https://sdrive.cnrs.fr/s/qgptXzGa6BCE56J>

### Simulated SKA Low AAstar
- Measurement Sets: on Adastra, `$WORK_cad14221_SHARED` (no download)
- Configuration `skalow_aastar_mini.cfg`: <https://sdrive.cnrs.fr/s/Rn6sdE5n85K8SjY>

### SKA-LOW AA* streaming test set — `LoTSS_example_field.tgz`
Inputs of the column-free pipeline ([ddf-stream](ddf-stream.md)): a real LoTSS field predicted
into empty SKA-LOW AA4 MSs. **2.1 GB** (2,235,597,094 bytes).
- Archive: <https://share.obspm.fr/s/CtiqSbsdcFDXKPM> (DAV:
  `/public.php/dav/files/CtiqSbsdcFDXKPM/?accept=zip`)

| File in `LoTSS_example_field/` | What it is | Used by |
| --- | --- | --- |
| `ska1_low_aa4_telescope.tm/` | telescope model directory: array position, 512 station layouts, element layouts | `generate_ms_set_simms.py`, EveryBeam |
| `image_full_ampphase_di_m.NS.DicoModel` | Deconvolved sky model of the LoTSS field | `--Predict-InitDicoModel` |
| `DDS3_full_4912062204.01_smoothed.zarr` | LoTSS DD solutions, 24 frequency domains, zarr | `--DDESolutions-DDSols` |
| `DDS3_full_4912062204.01_smoothed.npz` | Same solutions, killMS format | reference |
| `image_dirin_SSD_m.npy.ClusterCat.npy` | Direction catalogue of the solutions | reference |
| `Template_big_image_full_ampphase_di_m.NS.parset` | LoTSS imaging parset, base of the predict | DDF predict |
| `SelectedSubFields.reg` | ds9 circles around the test sources S1–S4 | `plot_source_cutouts.py` |
| `last_npz2xarray.obj` | Options of the npz → zarr conversion | reference |

This is not a set of Measurement Sets: the MSs are generated from it (400 MSs at full size,
~20 TB), so keep the archive on `WORK` and generate into `SCRATCH`.

### Catalogs
- `CATALOGS.zip`: <https://sdrive.cnrs.fr/s/awWCRsaoeax8t4K>

## Downloading

Download from the link, or with `wget` against the DAV endpoint
(`/public.php/dav/files/<id>`):

```bash
wget -O mslist.txt             https://sdrive.cnrs.fr/public.php/dav/files/YjPXwZJ62FwX6Jo
wget -O big-mslist.txt         https://sdrive.cnrs.fr/public.php/dav/files/NRHNdrLGZs6o7a4
wget -O lotss_mpi.cfg          https://sdrive.cnrs.fr/public.php/dav/files/omnAgeZL5cPHAAn
wget -O Sim.tgz                https://sdrive.cnrs.fr/public.php/dav/files/PNmRiW3zc7XmEwN
wget -O Simul-Hackaton.cfg     https://sdrive.cnrs.fr/public.php/dav/files/qgptXzGa6BCE56J
wget -O skalow_aastar_mini.cfg https://sdrive.cnrs.fr/public.php/dav/files/Rn6sdE5n85K8SjY
wget -O CATALOGS.zip           https://sdrive.cnrs.fr/public.php/dav/files/awWCRsaoeax8t4K
wget -O LoTSS_example_field.tgz 'https://share.obspm.fr/public.php/dav/files/CtiqSbsdcFDXKPM/?accept=zip'
```

The **big** Measurement Sets are a folder share (several GB); download them from the web
link on `WORK`. The **SKA Low** Measurement Sets are already on Adastra.

## Repackaging (remove the stale locks)

The archived `Sim.tgz` carries 384 stale `table.lock` files (one per table and sub-table),
and the LoTSS "big" share carries the same. Re-archive a clean copy with
`scripts/repackage_dataset.sh`:

```bash
wget -O Sim.tgz https://sdrive.cnrs.fr/public.php/dav/files/PNmRiW3zc7XmEwN
scripts/repackage_dataset.sh Sim.tgz Sim_clean.tgz   # removes 384 table.lock, prints SHA256
```

Then update the `SIM_SHA256` pin in `install/install_data_jean_zay.sh` to the printed value once the
clean archive is published. The same `find <dir> -name table.lock -delete` applies to an
already-extracted dataset on `SCRATCH`.

## First run (simulated "small")

1. **Install** the software with `install/install_uv_jean_zay.sh` (loads the modules,
   clones DDFacet + killMS on `HackathonRennes_June26_Adastra`, builds the Python 3.12
   `mpi-support` venv; set `DDFACET_REF`/`KILLMS_REF` to pin commits).
2. **Install the data** with `install/install_data_jean_zay.sh` — it downloads and SHA256-verifies
   `CATALOGS.zip`, `Sim.tgz` and `Simul-Hackaton.cfg`.
3. **Prepare** — code and compressed data on `WORK`; decompress to `SCRATCH` per experiment.
   After a kill, repair the last step ([Restart a run](how-to/restart.md)).
4. **Run** — `pipeline.py <config.cfg>`, or on a cluster `sbatch slurm/<platform>.slurm`
   from the repo root.
5. **Verify** — the run succeeded if `image_full_ampphase_di_m.NS.app.restored.fits` exists.

> The big dataset is several GB and realistic; expect it to take much longer than the
> simulated one.

## Smoke check

Run the simulated dataset with the smoke check enabled; the job then calls
`scripts/smoke_check.py`, which asserts the final artefacts exist, scans the logs for a
`Traceback`, and checks the restored image's global statistics against
`tests/data/smoke_reference_june26.json` (simulated 12-MS config) or
`tests/data/smoke_reference_lotss.json` (LoTSS big) within tolerance, with the
reference chosen by the launcher (`DDF_SMOKE_REFERENCE` overrides). The pipeline
is not pixel-reproducible, but the statistics are stable run-to-run.

```bash
DDF_SMOKE_CHECK=1 DDF_SIM_DIR=... sbatch --time=00:40:00 slurm/jean-zay.slurm
```

## Scripts

- `install/install_uv_adastra.sh` — Adastra GENOA environment (CrayPE modules + `uv sync`,
  Python 3.12, Cray MPICH). DDFacet/killMS follow the branch head unless `DDFACET_REF` /
  `KILLMS_REF` pin them.
- `install/install_uv_jean_zay.sh` — Jean Zay cpu_p1 environment (modules + `uv sync`, Python 3.12);
  shared copy under `/lustre/fswork/projects/rech/doz/commun/astra/continuum/ddf-pipeline/install/`.
- `install/install_data_jean_zay.sh` — the simulated "small" dataset + catalogs, SHA256-pinned.
- `install/install_data_big.sh` — the LoTSS "big" dataset (lists, config, catalogs; SHA256-pinned)
  for a realistic run. Not used by CI: it needs the multi-GB Measurement Sets.

The **SKA Low AAstar** dataset has no install script; download `skalow_aastar_mini.cfg`
manually and use the Measurement Sets already on Adastra.

The **SKA-LOW streaming test set** has no installer either: it is a single 2.1 GB archive,
pinned above. Its Measurement Sets are generated from it, not downloaded; see
`docs/ddf-stream.md` for `generate_ms_set_simms.py`, the predict step and
`chunk_ms_time.py`.

`scripts/compare_runs.py manifest DIR OUT [--exclude PAT]` / `compare A B` hashes two run
directories and reports what stayed identical, so a stable smoke oracle can be picked from
real runs. Use `--exclude 'DDF_monitor*,DDF_register*,DDF_io_monitor*'` to keep monitoring
artefacts out of the science diff.

## Checksums (SHA256)

| File | SHA256 |
| --- | --- |
| `CATALOGS.zip` | `8a0edbebc67613266251f9871b09c588c1c8102368daf1161045ecc26d4d701d` |
| `Sim.tgz` | `bd6fe6e9b93e0934714c7134743ebf2f0d2ff442572825e27a7568cd55397338` |
| `Simul-Hackaton.cfg` | `47aeef54b9572c0d345ff4b8dfd6adf1773717162d4d1d5ab47e522b739cb769` |
| `mslist.txt` | `8fdadfc4a9e1cf9e85cd621f2a3883cc57560beb0934e2b19ad155c29ce06397` |
| `big-mslist.txt` | `33d6b67cdab8ee17f50def90ac5ba936999ff9685d48a7341874912072044a5c` |
| `lotss_mpi.cfg` | `e0d0a16ad0cfd39183ab9d4c70d0cce8fae501e220cb0dd7f960f4bf3ee3ecfe` |
| `skalow_aastar_mini.cfg` | `ff20c95ba36a891e732c8bdad4eaa157d16cd35507e9c8e06e4074d815efd9aa` |
| `LoTSS_example_field.tgz` | `75eb180573805ca857896595e38304c875720e5946a0f46ad56152b6474d23f6` |
