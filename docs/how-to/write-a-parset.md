# Write a parset

*[All guides](README.md) · [ddf-pipeline](../README.md)*

A *parset* is the text file of settings `pipeline.py` reads. It chooses the
data, image size, number of directions and optional stages. This guide shows
how to write one, override it, and avoid mistakes the parser does not report.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| ddf-pipeline installed ([Install ddf-pipeline](install.md)) | Yes | You |
| A working directory with MSs and lists ([Prepare the data](prepare-data.md)) | To run | You |

## 1. See options and defaults

```sh
pipeline.py
```

With no argument `pipeline.py` prints every option with its type, default and
help, then exits 1. Two defaults depend on the machine: `[machine] NCPU_DDF`
and `NCPU_killms` come from `getcpus()` at startup (number of lines in
`PBS_NODEFILE` if present, otherwise the cores this process may use). A login
node prints different values from a compute node. Set both in the parset to
compare runs.

## 2. Write the file

Sections in square brackets, then `name=value` lines. Example for a small
field:

```ini
[data]
mslist=mslist.txt
full_mslist=big-mslist.txt
colname=DATA

[machine]
NCPU_DDF=4
NCPU_killms=4

[image]
imsize=720
cellsize=30
wmax=3000
psf_arcsec=300
final_psf_arcsec=300
nfacets_di=3
BeamModel=None

[solutions]
ndir=5
normalize=['None','None','None']
NIterKF=[6, 6, 6, 6, 6, 6, 6]
uvmin=.1

[masking]
force_disable_extmask=True
clustering_threshold=5
thresholds=[15,5,5,5]

[control]
nobar=True
```

Parser rules (`utils/options.py`):

- **Sections are case-sensitive.** `[Data]` is a different section and is
  ignored: the run then reports `MS list must be specified`, or uses defaults.
- **Option names in a file are case-insensitive.** `ncpu_ddf` sets `NCPU_DDF`.
- **Unknown options in a file are ignored silently.** A misspelt `imsise=720`
  leaves `imsize=20000`.
- **Comments take a whole line.** A line starting `#` or `;` is a comment. A
  `#` after a value becomes part of a string, stops a list parse harmless, and
  stops an int/float with `ValueError`.
- **List values are Python expressions**, evaluated with `eval`:
  `thresholds=[15,10,10,5]`.
- **Booleans:** `True`/`False`, `1`/`0`, `yes`/`no`, `on`/`off` (any case);
  anything else raises `ValueError`.
- **`None`** becomes the Python value `None` for a str or list option; an
  int/float option cannot be `None` in a file.
- **Duplicates** of a section or option in one file stop the parser with
  `DuplicateOptionError`/`DuplicateSectionError`.

## 3. Set what your data decides

| Option | Meaning | Default | How to choose |
| --- | --- | --- | --- |
| `[data] colname` | MS column holding the data | `CORRECTED_DATA` | check your data; set it in every parset ([caution](prepare-data.md#4-check-the-lists)) |
| `[data] mslist`, `full_mslist` | two MS lists | `None` | both required; check at startup they hold at least one MS per MPI rank |
| `[image] imsize`, `cellsize` | image size (pixels), pixel size (arcsec) | 20,000, 1.5 | cellsize about a quarter of the resolution; product gives field width |
| `[image] psf_arcsec`, `final_psf_arcsec` | restoring beam, early/final (arcsec) | 12, 6 | close to the resolution of your array |
| `[image] wmax` | largest w imaged (metres) | 50,000 | above the largest w of your data, as low as allowed |
| `[image] nfacets_di` | facets per side in first images | 11 | fewer for a small field |
| `[image] BeamModel` | station beam model | `LOFAR` | `None` for non-LOFAR data; `EveryBeam` with EveryBeam |
| `[image] ga_island_size` | SSD3 GA island size range (pixels) | `None` | e.g. `[0,50]` keeps large islands on their initial model |
| `[image] light_io` | save only needed images; keep caches in `/dev/shm` | `False` | for intermediate images; useful on a streaming run |
| `[image] mask_from_mfs` | build masks/catalogues from the MFS restored image (`[f]`) | `True` | leave on; use `RefFreq` `.app.restored.fits` only if you must |
| `[solutions] ndir` | calibration directions | 45 | no more than the first-image catalogue holds |
| `[solutions] ThSolve` | skip DD solve for directions below this fraction of the brightest model flux; 0 disables | 0.0 | e.g. `0.01` for faint/edge directions |
| `[solutions] kms_serial_chunk_load` | run killMS with `KMS_SERIAL_CHUNK_LOAD=1` | `False` | try when chunk loading limits a run |
| `[machine] NCPU_DDF`, `NCPU_killms` | workers for DDFacet and killMS | `getcpus()` | set explicitly; `NCPU_killms` ≥ 4 |
| `[control] monitor_dir` | directory for monitor/register CSVs | `None` (home) | `.` keeps one set per run directory |

Terms: *resolution* is the smallest detail, set by longest baseline and
wavelength. The *restoring beam* is the Gaussian used to draw sources. The
*w coordinate* measures distance from the sky plane; large `wmax` costs memory.
A *facet* is a flat piece of image; a *direction* is a sky region calibrated as
one, becoming a facet in later images.

## 4. Calibration options: start from LoTSS

The defaults of `utils/parset.py` are not survey values. Recent `tier1`
parsets set these four together:

```ini
[solutions]
normalize=['None','None','None']
NIterKF=[6, 6, 6, 6, 6, 6, 6]
uvmin=.1

[masking]
thresholds=[15,5,5,5]
```

| Option | Sets | Default |
| --- | --- | --- |
| `normalize` | solution normalisation in three self-cal steps | `['BLBased','BLBased','SumBLBased']` |
| `NIterKF` | KAFCA iterations for seven solves | `[1, 1, 1, 1, 6, 1, 6]` |
| `uvmin` | shortest baseline used in calibration (km) | `None` |
| `thresholds` | mask thresholds (noise units) | `[15,10,10,5]` |

On two simulated fields the four changed together cut final noise from 4.21 to
0.76 mJy/beam and from 10.05 to 1.31. The four changed at once, and both
simulations have errors belonging to exactly the solved directions, so read
this as proof the defaults can fall short, not as a forecast. Lower mask
thresholds lengthen deconvolutions and raise memory use.

## 5. Turn off what you do not have

`pipeline.py` checks at startup that every file named in `[masking] tgss` and
`[bootstrap] catalogues` exists, even when the stage is off. Leave them out or
set `None`. Without a catalogue, also set:

```ini
[masking]
force_disable_extmask=True
```

Otherwise DDFacet receives an empty external mask and stops
([Catalogues and databases](catalogues.md)).

## 6. Override on the command line

`pipeline.py` accepts any mixture of parset files and options. Precedence,
last wins: default → parset files in order → command line.

```text
pipeline.py site.cfg my-field.cfg --image-imsize=1000 --solutions-ndir=10
```

Command-line rules differ from files:

- **Names are case-sensitive**: `--machine-NCPU_DDF=4` works;
  `--machine-ncpu_ddf=4` stops with `Option ... does not exist!`.
- **An unknown name stops the program** (exit 2).
- **A malformed option is skipped**: `--image_imsize=720` prints
  `Cannot parse option ...` and the run continues with the parset value.
- `--help` is not help (`-h` is taken for a parset name); run `pipeline.py`
  alone for the option list.

## 7. Check the options in force

```text
python <ddf-pipeline>/utils/options.py my-field.cfg
```

It prints the options dictionary `pipeline.py` would use. Do not start
`pipeline.py` for this check: it clears shared memory and adds columns to the
MSs before the first stage. A name existing in two sections appears prefixed:
`solutions_uvmin`, `image_uvmin`, `solutions_robust`, `image_robust`.

> **Caution.** `[control] dryrun=True` is not a side-effect-free check: it
> still adds columns and leaves an empty `image_dirin_SSD_m_c.app.restored.fits`
> that a later restart skips, then stops at the first calibration. See
> [Troubleshooting](troubleshooting.md).

## If something goes wrong

| Message | Cause | Fix |
| --- | --- | --- |
| `Config file ... does not exist!` | wrong name or directory | run from the working directory |
| `Option ... does not exist!` | wrong name on command line | check names; command line is case-sensitive |
| `Cannot parse option ...` | not `--section-name=value` | fix it before the long run |
| `MS list must be specified` | `[data] mslist` absent or `[Data]` misspelt | lower-case section |
| `TypeError: expected str ... not NoneType` | `[data] full_mslist` absent | set it; it may name the same file as `mslist` |
| `Dataset does not contain the column ...` | wrong `[data] colname` | set the column holding data |
| `KeyError: 'Comp'` at third image | zero-filled `CORRECTED_DATA` | set `colname=DATA` or the right column |
| `Configuration error: ...` | MS list shorter than MPI ranks | fewer ranks or longer list |

See [Options](../reference/options.md), [Example parsets](../reference/example-parsets.md)
and [Start from the LoTSS parsets](lotss-parsets.md).
