# Measurement Sets

*Explanation · [Foundations](README.md) · [ddf-pipeline](../README.md)*

A *Measurement Set* (MS) is the format in which radio interferometers store
their visibilities. DDFacet, killMS and ddf-pipeline read it and write to it.
This page explains how an MS is organised and how to look inside one.

Many options of these tools name a column of an MS, and a run that uses the
wrong column gives a wrong result with no error. Reading an MS from Python is
the most direct way to see what it holds.

The page assumes [Radio interferometry](radio-interferometry.md). Its examples
need Python with python-casacore, NumPy and Astropy. Set `msname` to the path
of your Measurement Set and run the code in Python from any directory:

```python
msname = "<your-ms>"
```

## A directory of tables

An MS is a directory of tables in the format of Casacore, the library radio
astronomy software uses to read and write this data. A *table* holds rows and
named columns, as in a database. The format is defined by
[Kemball and Wieringa (2000)](https://casa.nrao.edu/Memos/229.html); these
tools read version 2.0, held in the keyword `MS_VERSION`.

The upper-case names inside an MS are sub-tables; files named `table.*` belong
to the main table:

```text
ANTENNA  DATA_DESCRIPTION  FEED  FIELD  FLAG_CMD  HISTORY  OBSERVATION
PHASED_ARRAY  POINTING  POLARIZATION  PROCESSOR  SOURCE  SPECTRAL_WINDOW
STATE  table.dat  table.f0  ...  table.lock
```

Other files in an MS are not part of the format. killMS stores its solutions
there by default (`killMS.*.sols.npz`), and Casacore ignores files it does not
know. This makes an MS a convenient place to keep results with their data.

The numbered files hold the columns. A *storage manager* lays out a column in
a file. The size of an MS follows from the counts of
[Radio interferometry](radio-interferometry.md#field-of-view-and-data-size):
rows times channels times correlations times bytes per value, with little
overhead around the data.

## The main table

The main table has one row per baseline and per time step. A row holds all
the channels and correlations of that baseline at that moment as a matrix in
one cell.

| Column | Shape of a cell | Holds |
|---|---|---|
| `TIME` | one number | the middle of the time step, in seconds since the start of modified Julian day 0 |
| `INTERVAL` | one number | the nominal length of the time step, in seconds |
| `EXPOSURE` | one number | the effective length of the time step, in seconds |
| `ANTENNA1`, `ANTENNA2` | one number each | the stations of the baseline, as row numbers of the `ANTENNA` table |
| `UVW` | 3 | the baseline coordinates $`(u,v,w)`$, in metres |
| `DATA` | channels × correlations | the complex visibilities |
| `FLAG` | channels × correlations | true where a visibility is bad |
| `FLAG_ROW` | one value | true where the whole row is bad |
| `WEIGHT` | correlations | the data weight of the row, per correlation |
| `SIGMA` | correlations | the estimated noise of one channel, per correlation |
| `WEIGHT_SPECTRUM` | channels × correlations | the data weight per channel, when present |
| `DATA_DESC_ID`, `FIELD_ID` | one number each | row numbers of `DATA_DESCRIPTION` and `FIELD` |

Three remarks apply:

- **`UVW` is in metres.** The coordinates of
  [Radio interferometry](radio-interferometry.md#the-uv-plane) are in
  wavelengths, so each channel gives a different uv position from one stored
  value.
- **Stations are called antennas in the format.** The table `ANTENNA` has one
  row per station.
- **Each pair appears in one order.** A baseline is stored once; a program
  that needs the other order takes the conjugate.

The word *field* has several meanings: a region of sky observed, the table
`FIELD` that lists such regions, and a named part of a record in Python or
NumPy.

## Data columns

A column with visibilities holds a matrix per row. The format names `DATA`,
and processing adds others with the same shape. Each program chooses a column
by name.

| Column | Holds | Written by |
|---|---|---|
| `DATA` | the visibilities as delivered | the telescope or earlier stage |
| `CORRECTED_DATA` | visibilities after a calibration | earlier software, or `addImagingColumns` |
| `MODEL_DATA` | visibilities predicted from a sky model | a calibration or imaging program |
| `DATA_DI_CORRECTED` | visibilities after a direction-independent calibration | killMS, in ddf-pipeline |
| `DD_PREDICT` | visibilities predicted from the sky model | DDFacet, in ddf-pipeline |

Defaults differ between the tools:

| Program | Reads by default | Option |
|---|---|---|
| `DDF.py` | `CORRECTED_DATA` | `--Data-ColName` |
| `kMS.py` | `DATA` | `--InCol` |
| `pipeline.py` | `CORRECTED_DATA` | `[data] colname` |
| `ClipCal.py` | `CORRECTED_DATA` | `--ColName` |

A column that does not exist gives a clear failure: `DDF.py` stops with exit
status 1 and a message such as

```text
RuntimeError: TableProxy::getColumnSliceVH: column CORRECTED_DATA does not exist
```

A column that exists and holds the wrong thing gives no failure.
python-casacore has `addImagingColumns`, which adds `MODEL_DATA`,
`CORRECTED_DATA` and `IMAGING_WEIGHT` to an MS. ddf-pipeline calls it for any
MS that lacks `IMAGING_WEIGHT`, and it leaves the new data columns filled with
zeros. Imaging such a column succeeds and writes an image of zeros. The
presence of a column proves nothing about its content; read a few values.

## Flags and weights

`FLAG` marks visibilities that should not be used, and `True` means bad. The
common cause is *radio-frequency interference*: signals from transmitters and
electronics that swamp the sky in some channels or moments. An earlier stage
usually sets these flags. Tools also use flags to exclude data. `ClipCal.py`,
a helper of killMS, can write to `FLAG` when `--WeightCol` names that column;
it first keeps the original in `FLAG_BACKUP_CLIPCAL`.

Two kinds of weight live in an MS:

- A *data weight* comes from the noise of a visibility and belongs to the
  data. `WEIGHT` and `WEIGHT_SPECTRUM` hold data weights, and `SIGMA` holds
  the estimated noise. `WEIGHT` has one number per correlation for a whole
  row; `WEIGHT_SPECTRUM` also has one per channel. DDFacet reads
  `WEIGHT_SPECTRUM` by default (`--Weight-ColName`) and takes the mean across
  correlations. With `--Weight-ColName WEIGHT` it reads the per-row weights.
- An *imaging weight* is a choice made when forming an image.
  `IMAGING_WEIGHT` has one number per row and channel and is the column
  through which killMS and ddf-pipeline pass their weights to DDFacet.
  `kMS.py` writes it (`--WeightOutCol`, `IMAGING_WEIGHT` by default) and
  `ClipCal.py` sets elements to zero there. ddf-pipeline tells DDFacet to read
  it with `--Weight-ColName IMAGING_WEIGHT`. The original flags and data stay
  as they were.

See [Imaging and deconvolution](imaging-and-deconvolution.md#weighting) for
how imaging weights are used.

## Sub-tables

Sub-tables hold what does not change from row to row. A row of the main table
refers to them by number. The main link goes through `DATA_DESC_ID`: a row of
`DATA_DESCRIPTION` names one spectral window and one polarisation setup, which
say what the axes of the `DATA` matrix mean.

| Sub-table | Holds | Why a reader cares |
|---|---|---|
| `SPECTRAL_WINDOW` | frequency and width of each channel | turns `UVW` into wavelengths |
| `POLARIZATION` | type of each correlation | says which index is XX |
| `FIELD` | phase centre | says where the image is centred |
| `ANTENNA` | names and positions of stations | identifies a bad station |
| `OBSERVATION` | telescope and time range | says where the data came from |
| `HISTORY` | log of programs | can tell what was done |
| `FEED`, `POINTING`, `STATE`, `PROCESSOR`, `FLAG_CMD`, `DATA_DESCRIPTION` | instrument and observing details | rarely needed by hand |

The format allows more than one spectral window in an MS. LOFAR data is
usually split by frequency into many separate MSs, and ddf-pipeline works from
lists of them.

## Reading a Measurement Set with python-casacore

*python-casacore* is the Python interface to Casacore. Its class `table` opens
a table read-only by default, and `ack=False` turns off a message on opening.
This block prints the number of rows and the column names:

```python
from casacore.tables import table

ms = table(msname, ack=False)
print(ms.nrows())
print(ms.colnames())
```

Listing the columns is the first thing to do with an unknown MS: the names
show which processing has already touched it.

To read values, `getcell` takes a column and a row number, and `getcol` reads a
range of rows. A cell of `DATA` has the shape channels by correlations:

```python
print(ms.getcol("ANTENNA1", startrow=0, nrow=5))
print(ms.getcol("ANTENNA2", startrow=0, nrow=5))
print(ms.getcell("UVW", 0))
print(ms.getcell("DATA", 0).shape)
print(ms.getcell("DATA", 0)[0])
```

A sub-table opens under the name of the MS, two colons and the sub-table name.
This block reads the channels in MHz, the width of a channel in Hz, the
correlation types, the phase centre in degrees, and the first station:

```python
import numpy as np

spw = table(msname + "::SPECTRAL_WINDOW", ack=False)
print(spw.getcol("CHAN_FREQ")[0] / 1e6)
print(spw.getcol("CHAN_WIDTH")[0][0])

pol = table(msname + "::POLARIZATION", ack=False)
print(pol.getcol("CORR_TYPE"))

field = table(msname + "::FIELD", ack=False)
print(np.degrees(field.getcol("PHASE_DIR")))

antenna = table(msname + "::ANTENNA", ack=False)
print(antenna.nrows(), antenna.getcol("NAME")[0], antenna.getcol("POSITION")[0])
```

The numbers 9, 10, 11 and 12 are Casacore's codes for XX, XY, YX and YY, so
index 0 of the last axis of `DATA` is XX. `POSITION` holds Earth-centred
coordinates in metres. `PHASE_DIR` gives the phase centre in right ascension
and declination.

`TIME` holds seconds counted from the origin of the *modified Julian date*,
so it is a large number. This block finds the time steps and converts the
first one with Astropy:

```python
from astropy.time import Time

times = np.unique(ms.getcol("TIME"))
print(len(times), times[1] - times[0])
print(Time(times[0] / 86400, format="mjd").iso)
```

This block looks at flags and weights. The mean of a boolean array is the
fraction of true values, so the flagged fraction of real data is a useful
figure:

```python
print(ms.getcell("FLAG", 0).shape, ms.getcol("FLAG").mean())
print(ms.getcell("WEIGHT", 0), ms.getcell("SIGMA", 0))
print(ms.getcoldesc("DATA")["valueType"], ms.getcoldesc("DATA")["dataManagerType"])
print(ms.getkeyword("MS_VERSION"))
```

## Querying with TaQL

*TaQL*, the Table Query Language, is the query language of Casacore
([van Diepen, 2022](https://casacore.github.io/casacore-notes/199.html)). It
looks like SQL and knows about arrays. It is useful when a question concerns
part of a table, because it spares reading a whole column into memory.

In python-casacore, `query` selects rows from an open table. Its argument is
the `WHERE` part of a query, and the result refers to rows of the original.
This picks one baseline:

```python
baseline = ms.query("ANTENNA1 == 0 && ANTENNA2 == 1", columns="TIME,UVW")
print(baseline.nrows())
uvw = baseline.getcol("UVW")
print(uvw[0], uvw[-1])
```

The function `taql` runs a whole statement. This counts the time steps:

```python
from casacore.tables import taql

t = taql("select unique TIME from " + msname)
print(t.nrows())
```

Expressions are computed row by row. This query finds the longest baselines
using the first two elements of `UVW`; `orderby desc` sorts from largest to
smallest and `limit` keeps the first rows:

```python
t = taql("""select ANTENNA1, ANTENNA2,
                   sqrt(sumsqr(UVW[:2])) as UVDIST
            from %s
            orderby desc UVDIST limit 3""" % msname)
for row in t:
    print(row)
```

`groupby` and functions whose names start with `g` compute one result per
group. This gives, for three baselines, the number of rows and the mean
amplitude of XX; `DATA[,0]` means all channels of correlation 0:

```python
t = taql("""select ANTENNA1, ANTENNA2,
                   gcount() as ROWS,
                   gmean(mean(abs(DATA[,0]))) as MEAN_AMPLITUDE
            from %s
            where ANTENNA1 == 0 and ANTENNA2 < 4
            groupby ANTENNA1, ANTENNA2""" % msname)
for row in t:
    print(row)
```

A query can combine columns without reading them into Python. This measures
the root mean square of the difference between two columns:

```python
t = taql("""select sqrt(gmean(mean(abs(DATA[,0] - CORRECTED_DATA[,0])**2))) as RMS
            from %s""" % msname)
print(t[0])
```

The flagged fraction needs no column in memory:

```python
t = taql("""select gsum(ntrue(FLAG)) as BAD, gsum(nelements(FLAG)) as TOTAL
            from %s""" % msname)
print(t[0])
```

Casacore adds functions for an MS under the prefix `mscal`. These compute
station names and geometry, such as the hour angle and azimuth-elevation of
the phase centre:

```python
t = taql("""select mscal.ant1name() as STATION1, mscal.ant2name() as STATION2,
                   mscal.ha1() as HOUR_ANGLE, mscal.azel1() as AZEL
            from %s limit 1""" % msname)
print(t[0])
```

Derived quantities deserve a check: on some MSs `mscal.pa1()` returns 0 for
the parallactic angle. Check against the geometry before relying on it.

## Rules for working with a Measurement Set

**Read in pieces.** `getcol` loads a whole column into memory; on large data
use `startrow` and `nrow`, a `query`, or a TaQL expression.

**Treat it as shared and changing.** A program changes an MS in place, so a
column read today may differ tomorrow. This is how the steps of ddf-pipeline
pass data; see
[How the tools fit together](how-the-tools-fit-together.md#measurement-set-columns-during-a-run).
To keep an MS as it was, copy the directory before the run, for example with
`cp -r`.

**Respect the locks.** Casacore uses the file `table.lock` so that one process
at a time can write to a table. Opening a table for reading while another
process writes can give inconsistent values, and locks may not work across a
network file system or between a container and its host. A run on Lustre can
also deadlock on a stale `table.lock`: archives often carry one, and the data
notes show how to remove them (`../data.md`). Only `table.lock` is a lock; the
`table.f*` files are data.

**Expect columns to vary.** Column names, the number of correlations and the
number of channels differ between datasets. A script should read them from the
MS and not assume them. Rows may also hold a station correlated with itself,
an *auto-correlation*; not every MS has them.

**Expect compression.** A column can be compressed with *Dysco*, a storage
manager for visibilities. Reading such a column needs the Dysco library in
addition to Casacore. ddf-pipeline's manual lists it for compressing an MS.

## Related

- [Radio interferometry](radio-interferometry.md) explains what the columns
  mean.
- [How the tools fit together](how-the-tools-fit-together.md) shows how the
  columns change during a run.
- [Data](../data.md) lists the datasets and the stale-lock cleanup.
- [DDFacet options](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/ddf-options.md)
  describes the `--Data-MS` and `--Selection-*` options that restrict what it reads.
- [Bibliography](bibliography.md) gives the format and TaQL definitions.
