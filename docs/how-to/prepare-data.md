# Prepare the data and the Measurement Set lists

*[All guides](README.md) · [ddf-pipeline](../README.md)*

`pipeline.py` needs a working directory with your Measurement Sets (MSs) and
two text files listing them. One field, one directory, with space for the
whole run.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| ddf-pipeline installed ([Install ddf-pipeline](install.md)) | Yes | You |
| MSs of one field, calibrated for direction-independent effects (prefactor) | Yes | LOFAR chain or simulation |
| Disk space ([Hardware and memory](hardware-and-memory.md)) | Yes | You |
| Access to the LoTSS archive | Optional, step 1 | The survey |

A LoTSS 8-h observation arrives as 24 or more MSs, one per sub-band or small
group of sub-bands.

## Steps

1. Get the data. 2. Check its shape. 3. Make the lists. 4. Check the lists.

## 1. Get the data

**From the LoTSS archive** (survey processed): `download.py` fetches by
identifier into a directory of that name and `unpack.py` unpacks it. Replace
`<ddf-pipeline>` with the source tree, `L123456` with the observation ID.

```text
python <ddf-pipeline>/scripts/download.py L123456
cd L123456
python <ddf-pipeline>/scripts/unpack.py
```

`download.py` stops if the archive shows fewer than 24 files. `unpack.py`
skips names containing `tokens`, `LINC`, `cal_solutions`, `logs`,
`inspection` and moves MSs up.

**Otherwise** move or copy your MSs into one directory:

```text
mkdir P123+45
mv /path/to/calibrated/*.ms P123+45/
cd P123+45
```

## 2. Check the shape

| Point | Why | Otherwise |
| --- | --- | --- |
| Names end in `.ms`, lower case | `make_mslists.py` looks for `*.ms` | `*.MS` not found; lists stay empty |
| Same channel count in all MSs | compared with the first | others left out |
| One width and regular frequency grid | `MergeSols.py` merges sub-bands | `Solutions have got to be equally spaced in frequency`, `Solutions don't have the same width` |
| `[data] colname` column exists | checked at start | `Dataset does not contain the column ...` |
| No international stations | manual | not tested |

Manual recommendation: average to two channels per sub-band and 8 s (one
channel and 16 s takes about twice as long). Check columns with:

```text
python -c "from casacore.tables import table; print(table('L123456_SB000_uv.ms', ack=False).colnames())"
```

The first run adds columns, including a zero-filled `CORRECTED_DATA` (step 4).

## 3. Make the two lists

- **`mslist`** (small list): a few sub-bands spread over the band, for early
  imaging/calibration while the model is poor.
- **`full_mslist`** (full list): all data, for final rounds.

Every small-list entry must be in the full list. Both options are required:
the pipeline opens both files at startup and validates them.

### With `make_mslists.py`

In the working directory:

```text
make_mslists.py
```

It finds `*.ms` alphabetically, drops MSs ≥80 % flagged and any with a channel
count differing from the first kept, groups by observation start time, writes
all kept MSs to `big-mslist.txt` and every fourth from the third to
`mslist.txt`.

Fewer than 18 usable MSs: prints `Too few MS found for normal running`, writes
nothing, exits 0. `make_mslists.py force` writes anyway. The small list needs
at least two MSs (`MergeSols.py` refuses one); every fourth from the third
gives two from seven MSs. With fewer than three MSs, `mslist.txt` is empty.

### By hand

For small data or control. Relative names, no blank lines. Example with four
sub-bands:

```text
printf 'sim_sb00.ms\nsim_sb02.ms\n' > mslist.txt
printf 'sim_sb00.ms\nsim_sb01.ms\nsim_sb02.ms\nsim_sb03.ms\n' > big-mslist.txt
```

Both options may name one file:

```ini
[data]
mslist=big-mslist.txt
full_mslist=big-mslist.txt
```

An entry may carry `host:path` or `host@N:path` for MPI
([Run in MPI mode](mpi-mode.md)).

## 4. Check the lists

```text
wc -l mslist.txt big-mslist.txt
cat mslist.txt
```

Every line must name an existing directory; otherwise `Table <name> does not
exist` or `Failed to open table ...`. Blank lines give `MS list must have no
blank lines`. A list with fewer entries than MPI ranks is rejected at startup.

> **Caution.** The default `[data] colname` is `CORRECTED_DATA`, which exists
> after any run. If you ran with `colname=DATA` and later use a parset default,
> the check passes on zeros: first images are zeros, both programs exit 0, and
> the run stops at the third image with `KeyError: 'Comp'`. Look for `Dirty
> image peak = 0 Jy` in `logs/DDF-image_dirin_SSD.log`. Keep `colname` in every
> parset; `remove_columns.py` removes columns
> ([Clean up and archive](clean-up-and-archive.md)).

## Variations

**Several observations of a field.** `make_mslists.py` samples each;
`MergeSols.py` merges per start time while sub-bands share one grid.

**Data on slow storage.** Keep MSs and set `[control] cache_dir` to fast local
disk.

## If something goes wrong

| Message | Cause | Fix |
| --- | --- | --- |
| `Too few MS found for normal running`, no list | <18 usable MSs | `make_mslists.py force` or by hand |
| `mslist.txt` is empty | <3 usable MSs | write it by hand |
| `MS list must have no blank lines` | blank line | remove it |
| `MSs lists not consistent` | small-list MS missing from full list | correct lists |
| `ValueError` in `MergeSols.py` | small list holds one MS | add at least two |
| `Configuration error: ... MS for ... MPI ranks` | list shorter than ranks | fewer ranks or more MSs |

Next: [Write a parset](write-a-parset.md). See [Measurement Sets](../glossary.md).
