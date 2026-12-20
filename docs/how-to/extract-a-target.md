# Extract a target and calibrate it further

*[All guides](README.md) · [ddf-pipeline](../README.md)*

A LoTSS image covers several degrees and its calibration is a compromise over
the field. For one source (a galaxy cluster, say) you can do better:
*extraction* subtracts everything outside a box around the target, shifts the
phase centre to it, and averages the data. That leaves a small data set for
self-calibration tuned to one spot (van Weeren et al. 2021).

Not run here: needs survey products, LOFAR metadata, DP3 and WSClean. This
guide rests on the code and the legacy [extraction note](../legacy/extract.md).

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| >100 GB RAM and many cores for extraction (hours on 32 cores) | Yes | You or your centre |
| Ordinary multi-core machine for self-calibration | Yes | You |
| DDFacet, killMS, DP3, WSClean, and `losoto`, `aplpy`, LOFARBeam | Yes | You ([Install ddf-pipeline](install.md)) |
| `lotss-hba-survey` on `PYTHONPATH` (`db_utils`) | Yes for `extraction.py` | `git clone https://github.com/mhardcastle/lotss-hba-survey.git` |
| `scripts/` on `PATH` and `PYTHONPATH` | Yes: `extraction.py`, `sub-sources-outside-region.py` are not commands | You |
| `DDF_DIR` naming a directory that holds `DDFacet/` | Yes for `sub-sources-outside-region.py` | You |
| Network access | Yes (object position, pointings, data) | Your centre |
| `RCLONE_CONFIG_DIR` with a macaroon | Only for fields outside DR2 | LoTSS collaboration |

## Steps

1. Set up the environment.
2. Run the extraction.
3. Check what it wrote.
4. Self-calibrate the target.
5. Check the flux scale.

## 1. Environment

`<source-dir>` holds `DDFacet/`, `ddf-pipeline/`, `lotss-hba-survey/`:

```text
export DDF_DIR=<source-dir>
export PATH=$DDF_DIR/ddf-pipeline/scripts:$PATH
export PYTHONPATH=$DDF_DIR/lotss-hba-survey:$PYTHONPATH
```

## 2. Run the extraction

`extraction.py` takes a name (an object resolver name or a LOFAR `ILTJ` name);
default box width 0.5°:

```text
extraction.py NGC507
```

Or give size (degrees), RA and Dec; the name then only names the directory:

```text
extraction.py myfield 0.4 286.1918961 59.8494461
```

Options before the name pass to `sub-sources-outside-region.py` (memory/speed):

```text
extraction.py --chunkhours=1.0 --ncpu=8 NGC507
```

What it does:

1. Finds the target position.
2. Reads the survey pointing list from `lofar-surveys.org`, keeps finished
   fields within 2.2°.
3. Makes `<target>/` and writes the box `<target>.ds9.reg`.
4. Downloads each field into `<target>/<field>/` (products + compressed MSs).
5. Runs `sub-sources-outside-region.py` in each field: predicts everything
   outside the box with the final solutions, subtracts, shifts the phase centre
   to the target, averages, writes one MS per observation.
6. Moves those MSs to `<target>/`.

## 3. Check what it wrote

The script prints the step-4 command. Extracted sets end in
`.dysco.sub.shift.avg.weights.ms.archive0` and so on, one per observation:

```text
cd NGC507
ls -d *.dysco.sub.shift.avg.weights.ms.archive?
```

No output means subtraction stopped; read the `extraction.py` output.

## 4. Self-calibrate the target

In the target directory, `runwsclean.py` alternates WSClean imaging with
phase, then amplitude and phase, calibration by DP3:

```text
runwsclean.py -b NGC507.ds9.reg -i NGC507 *.dysco.sub.shift.avg.weights.ms.archive?
```

It assumes all sets are equally good and runs cycles 0–9 (`--stop`). Takes
hours to days depending on sets, field and machine. Follow progress in
`NGC507_*.png` and `plotlosoto*/*.png`. Exclude bad sets and rerun if needed.
The final image is `NGC507_9-MFS-image.fits` (the manual's
`NAME_9-MFS.image.fits` is wrong; the code writes the first).

## 5. Check the flux scale

Survey flux-scale corrections are in the input data, but check anyway against
released DR2 mosaics (which had a further correction) or a known flux density.
`scripts/align-extrationimage-fluxes.py` aligns an extracted image with the
LoTSS DR2 catalogue.

## Variations

**Your own run.** `sub-sources-outside-region.py` works in any pipeline
directory with the final products. It reads `summary.txt`, which this branch
does not write; write it yourself:

```text
ddf-pipeline completed at 2026-11-05 10:00:00
ddf-pipeline version was 0.1.0
DDF version was 0.9.1.0
killMS version was 3.3.0
```

It also reads `LOFAR_TARGET` from the MS `OBSERVATION` table and uses the
LOFAR beam, so it serves LOFAR data only.

**Partial runs.** `--noconcat` stops after `DATA_SUB`; `--onlyPredict` stops
after prediction; `--nopredict`, `--nosubtract` skip those steps on repeat.
`--uselowres` uses `image_full_low_m` instead of the final image.

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| `No fields within 2.2 degrees of pointing position` | no finished field covers target | check position |
| `ModuleNotFoundError: No module named 'db_utils'` | `lotss-hba-survey` not on `PYTHONPATH` | step 1 |
| `KeyError: 'DDF_DIR'` | variable unset | step 1 |
| `FileNotFoundError` for `summary.txt` | field has none | write it (Variations) |
| `Warning MS exists`, then stops | earlier attempt left output | `--overwriteoutput` |

See [Make a mosaic](mosaics.md), [Check the quality](quality-checks.md) and
[Scripts](../reference/scripts.md).
