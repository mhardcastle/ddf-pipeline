# Glossary

*Reference · [Foundations](foundations/README.md) · [ddf-pipeline](README.md)*

This page explains, from A to Z, the terms that the documentation relies on: radio astronomy, computing, measurement sets, and the names that belong to ddf-pipeline, DDFacet and killMS. Each entry starts with what the thing is, in plain language. Options, files and columns are written in `code`. Acronyms have their own entries.

[A](#a) · [B](#b) · [C](#c) · [D](#d) · [E](#e) · [F](#f) · [G](#g) · [H](#h) · [I](#i) · [J](#j) · [K](#k) · [L](#l) · [M](#m) · [N](#n) · [O](#o) · [P](#p) · [R](#r) · [S](#s) · [T](#t) · [U](#u) · [V](#v) · [W](#w) · [X](#x) · [Z](#z)

## A

### A-projection
A method that corrects direction-dependent effects during gridding, by building the Jones matrices into the convolution kernel. It gives a smooth correction.

### absorption
The word of the pages on ddf-pipeline for [source suppression](#source-suppression): real emission that the sky model lacks ends up in the calibration solutions.

### acceptance test
A test that runs a whole program and compares its results with stored references. DDFacet's acceptance tests run `DDF.py` and need reference data.

### adjoint
Another name for the conjugate transpose of a matrix or operator. DDFacet's gridder multiplies each visibility by the adjoint of the Jones matrices of a facet, where one might expect their inverse.

### affinity
The set of processor cores on which the operating system may run a process. Setting it is also called *pinning*.

### AIPS
Astronomical Image Processing System, a software package for the reduction and analysis of data from radio telescopes.

### AIPS-style faceting
Faceted imaging with no correction of the w-term. DDFacet enables it when `--CF-Nw` is 1.

### aliasing
Power from outside an image that folds back into it when a Fourier transform is sampled too coarsely. A good gridding kernel suppresses it, and so does padding a facet.

### ambiguity
In calibration, a change of the gains that leaves every visibility unchanged, so that no amount of data can reveal it. A phase common to all stations is one example.

### AMD
Advanced Micro Devices, a maker of processors and GPUs.

### amplitude
The size of an oscillation, or the magnitude of a complex number. A complex number $`a e^{i\phi}`$ has the amplitude $`a`$ and the phase $`\phi`$.

### antenna
A conductor in which a passing radio wave makes a small voltage. In a Measurement Set, the word has another use: the table `ANTENNA` and the columns `ANTENNA1` and `ANTENNA2` name stations.

### aperture array
A station made of many fixed antennas, whose signals are combined electronically with chosen delays. Its beam is steered by those delays, with no moving part.

### aperture synthesis
Filling the uv plane by letting the rotation of the Earth turn the baselines. As the Earth turns, each baseline traces an ellipse in that plane, so one observation gives many more samples of the sky's Fourier transform.

### APP
AsyncProcessPool, the pool of worker processes of DDFacet, which killMS uses too. `APP` is also the usual name of its object in the code, and pool names such as `APP_Chunk` appear in logs.

### apparent flux
Flux density as the telescope sees it. See [apparent flux scale](#apparent-flux-scale).

### apparent flux scale
The brightness scale of an image as the telescope sees the sky, with the station beam and the calibration corrections still in. A source away from the centre looks fainter on this scale, and the noise is even across the image.

### apparent image
An image on the [apparent flux scale](#apparent-flux-scale), with `.app.` in its name.

### Apptainer
A container system that runs images with no privileges at run time, common on clusters. It is also known as Singularity.

### arcminute
One 60th of a degree, a unit of angle on the sky.

### arcsecond
One 3,600th of a degree, the usual unit of small angles on the sky. A LoTSS image resolves about 6 arcseconds.

### ARM
A family of processor designs, of which arm64 is the 64-bit form. See [arm64](#arm64).

### arm64
A family of 64-bit processors, found in Apple silicon computers and in some servers. It is also called aarch64.

### array factor
The part of a station beam that comes from adding the signals of the antennas with their weights, apart from the response of one antenna. The station beam is the product of the array factor and the element pattern.

### astrometric correction
The alignment of the positions in an image with an optical catalogue, with one offset per facet. It is needed because self-calibration leaves each facet free to sit at a small offset of its own.

### astrometry
The measurement of positions on the sky. See [astrometric correction](#astrometric-correction).

### Astropy
The Python package that the tools use for FITS files, coordinates and times.

### ATCA
The Australia Telescope Compact Array, a radio telescope in Australia. DDFacet and killMS offer a beam model for it, with the value `ATCA` of `--Beam-Model` and `--BeamModel`.

### auto-correlation
The correlation of a station with itself, which measures the station's total power. Imaging does not use it, and killMS drops such rows before solving.

### automatic mask
A mask that DDFacet makes during deconvolution, and that grows from one major cycle to the next. `--Mask-Auto=1` asks for it, with the algorithms HMP, SSD, SSD2 and SSD3.

### averaging block
A set of visibilities that DDFacet's gridder treats as one. All its rows belong to one baseline and form a run in time, and its channels form a run in frequency.

### azimuth
The direction of a point along the horizon, as an angle measured from north. Together with the elevation, it locates a point of the sky for an observer on the ground.

### Application Microservices (AM)
In the SC26 service-access model, the component that executes scientific jobs on users' behalf under a community maintainer (maintainer-mediated job execution). See [Scientific applications as a service](foundations/computing-for-astronomers.md#scientific-applications-as-a-service-on-french-supercomputers).

## B

### band
A range of frequencies. The word has several uses here, and the context tells which.

### band image
An image of part of the frequency band, made from the sky model of the final image and part of the data of a run of ddf-pipeline. It costs one imaging step and no new calibration.

### bandpass
The shape of a receiver's response across frequency. The calibration literature writes it $`\mathbf{B}`$, the letter that these pages keep for the brightness matrix.

### bandwidth
The width of a range of frequencies, in hertz. *Fractional bandwidth* is that width divided by the central frequency.

### bandwidth smearing
The [smearing](#smearing) caused by the width of a channel.

### barrier
A point in a parallel program at which each participant waits for all the others. In ddf-pipeline it is the MPI call `MPI.COMM_WORLD.Barrier()`, a collective operation.

### baseline
A pair of stations, and also the vector that joins them. An array of $`N`$ stations has $`N(N-1)/2`$ baselines.

### baseline-dependent averaging
Averaging visibilities by an amount that depends on the baseline: more on short baselines, which change slowly, and less on long ones. DDFacet does this while it grids, inside each facet, and leaves the stored data as it was.

### basis
The set of building blocks of a deconvolution, also called a [dictionary](#dictionary).

### batch job
A piece of work that a cluster's batch scheduler starts on a compute node when resources are free. See [Clusters and batch schedulers](foundations/computing-for-astronomers.md) and [job](#job).

### batch scheduler
The program that queues users' work on a cluster, and starts it when resources are free. Slurm is a common one, and PBS and Torque are others.

### Bayesian information criterion
A score that penalises a model for each free parameter. DDFacet's SSD can add it to its fitness as `BIC`, which penalises each non-zero pixel.

### BBS
BlackBoard Selfcal, a calibration package of LOFAR. See the [killMS documentation](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/README.md).

### BDA
Baseline-dependent averaging. See [baseline-dependent averaging](#baseline-dependent-averaging).

### BDA mapping
The list of the averaging blocks of a chunk of data. DDFacet computes one for gridding and one for degridding, `BDA.Grid` and `BDA.Degrid`, and it caches both.

### beam
A word with several meanings. Most pages say which one they use.

### beam power
The power response of a station in a given direction, averaged over the stations and the observation. It is the fraction of a source's brightness that the station beam lets through, and it is the factor between the apparent and intrinsic flux scales.

### BeamAt
An option of killMS, `--BeamAt`, that says where on the sky beams and pre-applied solutions are evaluated: `facet`, `tessel`, `meansource` or `preapply`.

### beamforming
Delaying and adding the signals of antennas, so that they are in step for one direction. A station made of fixed antennas is steered in this way.

### BIC
Bayesian information criterion. See [Bayesian information criterion](#bayesian-information-criterion).

### big-mslist
`big-mslist.txt`, the usual name of the full list of Measurement Sets of a run of ddf-pipeline, given by the option `[data] full_mslist`. See [full list](#full-list).

### BLAS
Basic Linear Algebra Subprograms, the standard set of matrix and vector operations. NumPy hands its heavy linear algebra to a BLAS library such as OpenBLAS.

### BLAS thread
A thread that a numerical library starts for one matrix operation. Too many of them slow a parallel run down, so runs of these tools set `OPENBLAS_NUM_THREADS=1`.

### bootstrap
A correction of the flux density scale, by comparison with catalogues of other surveys: it takes sources that also appear at other frequencies, assumes a power-law spectrum, and derives a factor per frequency. The `bootstrap` stage is not implemented in this MPI version of ddf-pipeline; the word also names the statistical bootstrap of `utils/crossmatch_utils.py`.

### Briggs weighting
An imaging weighting that moves smoothly between natural and uniform weighting. It is also called *robust* weighting, and its parameter *robustness*.

### brightness
Flux density per unit of solid angle: how strong the sky is at one point. An image of the sky is a map of brightness.

### brightness matrix
The 2-by-2 matrix built from the Stokes parameters of a source, written $`\mathbf{B}`$. In the convention here, $`\mathbf{B}`$ is the identity for an unpolarised source of 1 Jy. See [The measurement equation](foundations/measurement-equation.md).

### brutal deconvolution
The quick HMP deconvolution that DDFacet runs to build an automatic mask. The log calls it `Running Brutal deconvolution`.

### bus error
The message that a process prints when it dies with the signal SIGBUS. For DDFacet and killMS, it usually means a full `/dev/shm`.

## C

### cache
A store of results kept for reuse: in DDFacet, the directory named `*.ddfcache` that holds intermediate results, judged by the settings that made it, so a changed Measurement Set column needs `--Cache-Reset=1`; ddf-pipeline clears it at each start. On a processor, the word also names the small fast memory next to the cores.

### cache directory
The directory that holds DDFacet's [cache](#cache). Its name ends in `.ddfcache`, and `--Cache-Dir` chooses where it goes.

### calibration
The measurement of the errors in the data, by comparison with a sky model, so that they can be undone. The result is a set of gains or Jones matrices.

### calibrator
A bright, compact source of known flux density, observed before or after the target. The gains found on it are transferred to the target, which sets the flux scale and corrects the electronics.

### CASA
Common Astronomy Software Applications, a radio astronomy package.

### CASA phase convention
The sign convention of baseline coordinates and phases that CASA uses: the phase of the geometric term has a positive sign with the column `UVW`. The opposite convention gives complex-conjugate visibilities and negated coordinates; the two describe the same data.

### Casacore
The C++ library that reads and writes Measurement Sets. The three tools rest on it, directly or through python-casacore.

### catalogue
A list of sources on the sky, stored as a file. It can be a catalogue of sources found in an image (made by `MakeCatalog.py` with PyBDSF), a reference catalogue of another survey (such as TGSS) used for masks, flux scales and positions, or a sky model with a direction for each source.

### Cattery
A Python package of the MeqTrees project. DDFacet uses it to read beams stored as FITS files.

### cell
The size of one pixel of an image, an angle. DDFacet sets it with `--Image-Cell`, in arcseconds, and ddf-pipeline with `cellsize`.

### CF
Convolution function, in DDFacet. The options of the section `CF`, such as `--CF-Nw`, control them.

### CFITSIO
A C library that reads and writes FITS files.

### chain
In killMS, a group of consecutive solution intervals of a chunk, solved by one solver object on its own share of the processor cores. `--NChains` sets their number.

### channel
A narrow band of frequencies in the data; this is the usual meaning here. In computing it also names a communication link between processes, and in conda a source of packages.

### chi-square
The weighted sum of the squared differences between data and a model, written $`\chi^2`$. A fit looks for the values that make it smallest.

### chunk
A piece of something larger. The word has several meanings, each tied to one tool or format.

### circular polarisation
A polarisation in which the electric field turns in a circle as the wave travels. Stokes V measures it.

### Clark CLEAN
The form of CLEAN that splits the work into minor cycles, with an approximate point spread function, and major cycles. Clark (1980) introduced it.

### CLEAN
A family of deconvolution algorithms that represent the sky as point components. The basic step finds the brightest pixel, records a component, and subtracts the point spread function, scaled by a fraction of that pixel, from the image.

### CleanSHM
`CleanSHM.py`, DDFacet's command that removes what DDFacet and killMS left in `/dev/shm` after a crash. It removes the entries of every run of the same user, and it does not check that a run is dead.

### ClipCal
`ClipCal.py`, the killMS program that removes outlying visibilities from later work. For each channel and correlation of a column, it estimates the spread of the amplitudes, and it sets to zero the weight of every visibility above `--Th` times that spread, 20 by default.

### closure phase
The phase of a product of visibilities around a triangle of stations. With one gain per station, each gain appears once with its conjugate and cancels, so this phase depends on the sky alone.

### cluster
In computing, a set of computers called nodes joined by a fast network. In calibration it is a group of sources treated as one direction (the word appears in `ClusterCat.py` and the field `Cluster`); in astronomy, a group of galaxies.

### ClusterCat
`ClusterCat.py`, the command of DDFacet's SkyModel package that groups the sources of a catalogue into directions. Its output is a file `*.ClusterCat.npy`.

### clustering
The step that groups sources into directions. `ClusterCat.py` does it, and by default it looks for a partition that makes the flux and the number of sources as even as possible across directions.

### CMake
A program that examines a computer and prepares the compilation of a C or C++ project.

### CohJones
The solver of killMS that fits each solution interval with that interval's data alone, using the Levenberg-Marquardt method and Wirtinger derivatives. The name stands for complex half-Jacobian optimisation for N-directional estimation.

### collective operation
An MPI call that every rank must reach before any of them can go on. A barrier is the plainest one. ddf-pipeline's ranks stay in step through these calls, so a failure on one rank leaves the others waiting.

### colname
An option of ddf-pipeline, `[data] colname`, that names the column of the Measurement Sets that holds the data to process. Its default is `CORRECTED_DATA`.

### column
A named series of values in a table, with one value per row. In a Measurement Set, a cell of a data column holds a whole matrix.

### commit
In Git, one recorded state of the files of a project, named by a hash.

### compiled extension
A shared library of compiled code that Python imports as a module. It is a file ending in `.so` on Linux.

### complex conjugate
For a complex number $`a + ib`$, the number $`a - ib`$: the same amplitude, and the opposite phase. It is written with a star or a bar over the symbol.

### component
One entry of a sky model. In a deconvolution it is a value at one pixel, possibly with a spectrum.

### compression
Making data smaller. In DDFacet it is the share of visibilities removed by baseline-dependent averaging, printed in the log as `Effective compression [grid]`; in killMS it is averaging data and model per baseline towards chosen directions (`--CompressionMode auto`); in a Measurement Set it is a storage manager such as Dysco that packs a column.

### compute node
A machine of a cluster on which batch jobs run. See [Clusters and batch schedulers](foundations/computing-for-astronomers.md).

### conda
A program that installs software and its libraries into folders of their own, with no administrator rights.

### condition number
The ratio of the largest to the smallest singular value of a matrix. A value near 1 means that all unknowns are well determined, and a large value means that noise is amplified.

### conjugate transpose
The transpose of a matrix with every element conjugated. See [Hermitian transpose](#hermitian-transpose).

### container
A process, or a tree of processes, that runs with its own view of the file system, on the same operating system kernel as the machine. It starts from an image, which holds everything that a program needs.

### convolution
Replacing each point of a signal by a scaled copy of a pattern, and adding the copies. A dirty image is the true sky convolved with the point spread function.

### convolution function
The small complex array that spreads a visibility over nearby grid cells during gridding. The usual word elsewhere is *convolution kernel*.

### convolution kernel
The usual name of a [convolution function](#convolution-function). The word *kernel* alone has other meanings: see [kernel](#kernel).

### convolution theorem
The result that a product in one domain is a convolution in the other, under a Fourier transform. It is why gaps in the uv plane become a pattern convolved with the image.

### core
The piece of hardware that runs one thread at a time, also called a processor core. `--Parallel-NCPU` of DDFacet and `--NCPU` of killMS set how many workers run, and these tools start one worker per core.

### CORRECTED_DATA
A column of a Measurement Set that holds visibilities after a calibration. It is the default input of `DDF.py` and `pipeline.py`.

### correlation
One of the four polarisation products of a visibility: XX, XY, YX or YY (or RR, RL, LR, LL for circular receivers), stored on the last axis of `DATA`. The word also names the operation of the correlator, and in statistics a measure of how two quantities vary together.

### correlator
The machine that multiplies the voltage of each station by the conjugate of every other, and averages the products over a short time and a narrow band. Its output is the visibilities.

### covariance
A measure of how much two random quantities vary together. In the language of statistics, a visibility is a covariance between two signals.

### CPU
Central processing unit, the main processor of a computer. The word also names one core in the options and logs of these tools, as in `--Parallel-NCPU`.

### CPU cycle
One tick of a processor's clock. It has nothing to do with the major and minor cycles of deconvolution.

### CPU pinning
Another name for [pinning](#pinning), the tying of a process to one core.

### CSV
Comma-separated values, a text format of tables. DDFacet's task log uses it.

### cube
A stack of images along a further axis, usually frequency. DDFacet writes one plane per image band in files whose names hold `.cube.`, and `--Output-Cubes` asks for them.

### CUDA
NVIDIA's interface for running computations on its GPUs. It works on NVIDIA hardware only.

### cycle
In deconvolution, one pass of a loop: a major cycle or a minor cycle. In hardware it is a CPU cycle, one tick of a processor's clock; a wave also has cycles, one per period.

## D

### Dask
A Python library for arrays and computations too large for memory. DDFacet needs a version below 2024.11.0.

### dask-ms
An optional library that reads Measurement Sets and related stores through Dask. DDFacet uses it for data formats other than Measurement Sets.

### DATA
The column of a Measurement Set that holds the visibilities as delivered by the telescope. `kMS.py` reads it by default; `--InCol` chooses another.

### data backend
A class of DDFacet that hides a storage format from the imager. See [Add a data backend](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/how-to/develop/add-a-data-backend.md).

### DATA_DI_CORRECTED
A column that a direction-independent solve of ddf-pipeline writes: the data after that correction. The images that follow read it.

### data release
A published set of images and catalogues of a survey. DR1 and DR2 are the first and second data releases of LoTSS.

### data weight
The weight of a visibility, set by its noise: the inverse of its noise variance. It belongs to the data, and the columns `WEIGHT` and `WEIGHT_SPECTRUM` hold it.

### DD
Direction-dependent. See [direction-dependent](#direction-dependent).

### DD_PREDICT
A column of ddf-pipeline that holds the visibilities predicted from the sky model by DDFacet. Direction-independent solves read it as their model.

### DDE
Direction-dependent effect. See [direction-dependent](#direction-dependent).

### DDF
A short form of DDFacet, as in `DDF.py`, the program that makes the images.

### ddf-pipeline
The tool that runs DDFacet and killMS in a long automatic sequence on real observations. It alternates imaging and calibration in a fixed sequence of rounds, and no test of convergence decides when it ends.

### DDFacet
The imager these pages describe. It turns visibilities into images, with direction-dependent corrections applied facet by facet.

### ddfcache
The ending of the name of a DDFacet cache directory. See [cache](#cache).

### DDID
Data description identifier, the number that names a spectral window in a Measurement Set. `--Selection-DDID` of DDFacet chooses one.

### DDS solution sets
The direction-dependent solution sets of a run of ddf-pipeline, in order: `DDS0`, `DDS1`, `DDS2_full`, `DDS3_full` and `DDS3_full_slow`. See [What the pipeline does](explanation/pipeline-stages.md).

### DEAP
The Python library of evolutionary algorithms on which DDFacet's SSD builds its genetic algorithm. See [Deconvolution algorithms](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/deconvolution-algorithms.md#ssd-and-its-genetic-algorithm).

### declination
The sky coordinate that corresponds to latitude on the Earth, in degrees from the celestial equator. Together with right ascension, it gives a position on the sky.

### deconvolution
Recovering a sky from a dirty image and its point spread function. The missing points of the uv plane mean that many skies fit the data, so an algorithm has to assume something about the sky.

### decorrelation
The loss of amplitude caused by averaging over a changing phase, in time or in frequency. In an image it appears as smearing.

### degridding
Computing visibilities from a regular grid, the reverse of gridding. A Fourier transform takes a model image to the grid, and a kernel interpolates the grid at the position of each visibility.

### degridding band
A frequency at which DDFacet evaluates a model to predict visibilities. `--Freq-NDegridBand` sets their number, and the default of 0 means one per channel.

### delay tracking
Removing the geometric delay of the phase centre from every baseline, so that a source there has a phase of zero. See [The uv plane](foundations/radio-interferometry.md).

### dev shm
The directory `/dev/shm`, where shared memory appears as files on Linux. The name is written into the code of DDFacet, which is why `DDF.py` and `kMS.py` run on Linux only.

### DFT
Discrete Fourier transform: a direct sum over the data, with one term per visibility for each pixel.

### DI
Direction-independent. See [direction-independent](#direction-independent).

### DicoModel
DDFacet's file of the sky model of a run, `<name>.DicoModel`. It is a Python dictionary saved as a pickle.

### dictionary
The set of building blocks of a deconvolution, also called a *basis*. In SSD it is the collection of shapes and spectra that an island is fitted with.

### diffuse emission mask
The mask `MaskDiffuse.fits` of ddf-pipeline, which holds large faint structures found in a residual image. See [Masks](explanation/masks.md).

### dipole
A simple antenna made of two straight conductors.

### direction
In calibration, a region of sky treated as one, whose sources share one gain per station and time; killMS solves for each direction and DDFacet makes a facet around each. The word also names a position on the sky.

### direction cosines
The coordinates $`(l, m, n)`$ of a direction, relative to the phase centre. $`l`$ grows to the east and $`m`$ to the north, and $`n = \sqrt{1 - l^2 - m^2}`$. See [The uv plane](foundations/radio-interferometry.md).

### direction-dependent
Differing from one part of the sky to another. The ionosphere and the station beam are direction-dependent effects (DDE), which the measurement equation puts inside the sum over the sky.

### direction-dependent calibration
A calibration that finds one solution per station for each direction of the sky. killMS does this. A column of visibilities can carry the correction of one direction only, so the whole result is applied during imaging.

### direction-independent
The same for the whole sky seen by a station, such as the electronics of the receiver. Its short form is DI, and its correction can be removed from the visibilities as a whole.

### direction-independent calibration
A calibration that finds one solution per station for the whole sky. Its result can be applied to the visibilities directly.

### dirty beam
Another name for the [point spread function](#point-spread-function).

### dirty image
The image computed directly from the visibilities: the inverse Fourier transform of the sampled data. It is the true sky convolved with the point spread function, so every source carries sidelobes.

### DIS solution sets
The direction-independent solution sets of a run of ddf-pipeline, in order: `DIS0`, `DIS1` and `DIS2_full`. See [What the pipeline does](explanation/pipeline-stages.md).

### Docker
A container system whose images and containers are managed by a service with administrator rights. It suits personal machines and servers.

### DOI
Digital object identifier, a permanent name for a publication, reachable through <https://doi.org/>. See [Bibliography](foundations/bibliography.md).

### double precision
Floating-point numbers of 8 bytes, with about 16 significant decimal digits. See [precision](#precision).

### DP3
The Default Preprocessing Pipeline, a LOFAR program that flags, averages, phase-shifts and calibrates Measurement Sets. ddf-pipeline uses it for compression, for some averaging, for the option `redo_DI`, and in the extraction of a target. See [How-to guides](how-to/README.md).

### DR1 and DR2
The first and second data releases of the LOFAR Two-metre Sky Survey. The first covers 424 square degrees of the sky.

### DS9
SAOImageDS9, an image viewer of astronomy. It defines the text format of the region files that DDFacet and ddf-pipeline read and write.

### dynamic range
The ratio of the brightest source of an image to its noise. It serves as a measure of the quality of an image.

### Dysco
A compression method for visibilities, and the storage manager of Casacore that implements it. Reading a compressed column needs the Dysco library. ddf-pipeline's manual lists it for compressing a Measurement Set.

### data logistics
The movement, staging and lifecycle of scientific data between storage, compute and users. In the SC26 work, Ephemeral Buffers (EB) provide transient data logistics for applications exposed as a service.

## E

### ECEF
Earth-centred, Earth-fixed: Cartesian coordinates with their origin at the centre of the Earth, turning with it.

### effective area
The collecting area of a station as seen by a wave, written $`A_\mathrm{eff}`$. With the system temperature it sets the sensitivity of a station.

### elevation
The angle of a point of the sky above the horizon. A source at low elevation is seen through the array foreshortened, which gives a longer point spread function.

### ENU
East, North, Up: local Cartesian coordinates at a position on the Earth.

### environment module
On a cluster, a software package that a command such as `module load` adds to your shell, by adjusting `PATH` and other variables. It has nothing to do with a Python module.

### environment variable
A named string that a process inherits from its parent and passes to its children. `PATH` and `HOME` are two of them, and each tool reads some of its own.

### EveryBeam
A library of station beam models for several telescopes. DDFacet reaches it with `--Beam-Model=Everybeam`, and killMS with `--BeamModel EveryBeam`.

### exit status
The number that a process leaves when it ends. Zero means that it reports success, and any other value means failure.

### extended Kalman filter
A Kalman filter for a non-linear model, which linearises the model around its current estimate, normally once per step. KAFCA is of this kind, and it adds repeats of the update within each interval, set by `--NIterKF`.

### extended mask
In ddf-pipeline, a mask of large islands found in a low-resolution image, written `<root>-mask-low.fits` and `<root>-mask-high.fits`. See [Masks](explanation/masks.md).

### extended source
A source spread over more than the resolution of an image, in contrast with a compact one.

### external mask
In DDFacet, any FITS mask given with `--Mask-External`, in contrast with an automatic mask. In ddf-pipeline, the file `external_mask.fits`, built from a catalogue, regions and extended masks, and merged into the masks the pipeline makes unless `force_disable_extmask` is set.

### extraction
Subtracting everything outside a small box around a target from the visibilities, shifting the phase centre to the target, and averaging the data. The result is a small data set for further self-calibration of that target.

### Ephemeral Buffers (EB)
Temporary data buffers used in the application-as-a-service framework to move transient inputs and outputs without a permanent shared storage area.

### exascale data volumes
The data scale expected from next-generation radio telescopes such as SKA, motivating execution on national supercomputing infrastructure and the service-access model.

## F

### facet
A part of an image that DDFacet treats as one unit, with its own centre, its own Fourier grid and its own point spread function. A facet is small enough for the sky inside it to be treated as flat, and to share one correction.

### facet offset
The shift of the positions of one facet against an optical catalogue. See [astrometric correction](#astrometric-correction).

### faceting
Cutting an image into small pieces, each imaged around its own centre, to deal with the w-term and with direction-dependent corrections. See [Imaging and deconvolution](foundations/imaging-and-deconvolution.md).

### FacetNorm
An image of DDFacet, the sum of the spatial weights of all facets. Stitched images are divided by it.

### Faraday rotation
A rotation of the plane of linear polarisation of a wave in a magnetised plasma, here the ionosphere. It grows as the inverse square of the frequency, and it mixes X and Y.

### fast Fourier transform
A fast algorithm for a Fourier transform on a regular grid, which takes about $`N^2 \log_2 N^2`$ operations for $`N \times N`$ pixels. It needs its input on a grid, which is why visibilities are gridded first.

### FFT
Fast Fourier transform. See [fast Fourier transform](#fast-fourier-transform).

### FFTW
Fastest Fourier Transform in the West, a C library of Fourier transforms, which DDFacet uses.

### FFTW wisdom
Stored knowledge of the fastest way to run a transform of a given size. FFTW measures it once, and later transforms reuse it.

### field
A region of sky observed, chosen by `--Selection-Field` in DDFacet, and also the `FIELD` table of a Measurement Set that lists such regions and their phase centres. The word also names a named part of a record in Python or NumPy, such as the field `ra` of a cluster catalogue.

### field of view
The area of sky that one station sees, inside the width of its beam. A smaller station or a lower frequency gives a wider field.

### fitness
The score of an individual in a genetic algorithm. In SSD, it measures how well a candidate model explains an island, by default with the terms `Chi2` and `MinFlux`.

### FITS
Flexible Image Transport System, the standard image format of astronomy. A FITS file holds a header of named values and data arrays.

### FITS beam
A station beam stored as FITS files: eight of them, a real and an imaginary part for each Jones term. DDFacet reads one with `--Beam-Model=FITS`, through Cattery.

### flag
A mark on a visibility that says it must not be used; the columns `FLAG` and `FLAG_ROW` hold these marks, and `True` means bad. On a command line the word also names an option such as `--Deconv-Mode`.

### flux density
The power from a source per square metre and per hertz, in janskys. It is the usual measure of the strength of a source.

### flux density scale
The absolute calibration of the brightness of an image. Self-calibration cannot fix it, so it has to come from a calibrator or from catalogues.

### fork
The creation of a child process that starts as a copy of its parent. The workers of DDFacet and killMS are forked, which is how they receive the options and other objects with no copying.

### Fourier transform
The operation that expresses a function as a sum of ripples of different frequencies. Each visibility is one value of the Fourier transform of the sky.

### frequency
The number of cycles of a wave per second, in hertz. LoTSS observes from 120 to 168 MHz.

### frequency block
In killMS, one solution in frequency. `--NChanSols` sets how many blocks divide the band, and the code calls the index `iChanSol`.

### fringes
The stripes that the real part of a visibility draws on the sky as a direction sweeps across it. A longer baseline gives closer fringes.

### Frobenius norm
The square root of the sum of the squared magnitudes of the entries of a matrix, a measure of its overall size. See [Wirtinger calculus and the Jacobian](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/wirtinger-calculus.md#the-structure-of-the-matrix-to-invert).

### full list
In ddf-pipeline, the list of all the Measurement Sets of an observation, given by the option `[data] full_mslist`, usually in `big-mslist.txt`. The late rounds use it.

### full width at half maximum
The width of a peak at half of its height. The acronym is FWHM.

### fw-kernel
The convolution function of DDFacet that depends on the facet, a name from Tasse et al. (2018). See [W-projection and the convolution functions](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/w-projection.md).

### FWHM
Full width at half maximum. See [full width at half maximum](#full-width-at-half-maximum).

## G

### gain
A complex factor applied to a signal. In calibration, a station gain multiplies the voltage of one station; in CLEAN, the loop gain is the fraction of a peak subtracted at each step; in a Kalman filter, the Kalman gain turns a misfit into a correction.

### Gauss-Newton
An iterative method for non-linear least squares, which solves a linear problem at each step. See [Wirtinger calculus and the Jacobian](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/wirtinger-calculus.md#how-least-squares-uses-a-jacobian).

### Gaussian
The bell-shaped function of statistics.

### GCC
The GNU Compiler Collection, the C, C++ and Fortran compilers of Linux. See [Versions](foundations/versions.md).

### genetic algorithm
A search that imitates evolution. It keeps a population of candidate solutions, and in each generation it selects the better ones, mixes them and alters them at random.

### geometric delay
The extra time that a wavefront takes to reach one station of a baseline after the other. See [Radio interferometry](foundations/radio-interferometry.md).

### global interpreter lock
The mechanism that lets standard Python run Python code in one thread at a time. It is why DDFacet and killMS use worker processes, and not threads, to reach many cores.

### GMRT
The Giant Metrewave Radio Telescope, in India. TGSS was observed with it, and DDFacet and killMS have a beam model for it.

### GNU
A project of free software, whose name appears in the GNU Compiler Collection and in the GNU General Public License, the licence of DDFacet, killMS and ddf-pipeline.

### GPS
Global Positioning System. Its coordinate system is WGS84.

### GPU
Graphics processing unit, a processor with thousands of simple cores, suited to one small operation on a large array. It has its own memory, so data must be copied to it and back.

### grating lobe
A copy of the main lobe of a beam, caused by antennas spaced regularly by more than half a wavelength.

### gridding
Placing visibilities on a regular grid with a convolution kernel, so that a fast Fourier transform can be used. Gridding and degridding take most of the time of a large run.

### gridding band
In DDFacet, one slice of the image cube, also called an image band. `--Freq-NBand` sets their number.

## H

### H5parm
An HDF5 file of calibration solutions, in the layout of the LoSoTo tool. `--DDESolutions-DDSols` of DDFacet can read one.

### half Jacobian
The part of the complex Jacobian that holds the derivatives with respect to the gains, and not those with respect to their conjugates. CohJones and KAFCA work with it alone, which breaks the problem into one small block per station.

### halo
A ring around a source in an image. Here the word names a negative ring, darker than the background, left around bright sources by calibration errors.

### hang
A failure in which a program stops making progress and never ends, so it leaves no exit status. A `kMS.py` that fails after its worker pools have started does this: it prints a traceback, and its processes stay alive and idle.

### HasSolved
A field of a killMS solution file that says whether a station was solved in a time slot and frequency block. It is false when under 20 % of the station's visibilities were usable, and for a station left out by `--FlagAnts`.

### HDF5
Hierarchical Data Format version 5, a binary file format for large arrays.

### HDU
Header data unit, one block of header and data in a FITS file.

### Hermitian transpose
The transpose of a matrix with every element conjugated, written with a superscript $`H`$. It is also called the conjugate transpose or the adjoint.

### hertz
The unit of frequency, written Hz: one cycle per second. A megahertz (MHz) is a million of them, and a gigahertz (GHz) a thousand million.

### HMP
Hybrid matching pursuit, DDFacet's default deconvolution algorithm. At each peak it fits a set of shapes and spectra to a local region of the image.

### Hogbom CLEAN
The classic CLEAN of Högbom (1974), which works on one peak at a time with point components. `--Deconv-Mode=Hogbom` selects it, and it is the only algorithm here that deconvolves polarisation.

### hour angle
The angle that a point of the sky has moved past the local meridian, a measure of the time since it stood highest.

### Huber penalty
A penalty that is quadratic for small values and linear for large ones. DDFacet's `Orieux` solver uses it.

### hybrid matching pursuit
The full name of [HMP](#hmp), DDFacet's default deconvolution algorithm.

### hyperthreading
Presenting two hardware threads per core, which makes the operating system report twice as many processors. ddf-pipeline's manual notes that it gives no significant advantage here, so count physical cores. See [Processes, threads and cores](foundations/computing-for-astronomers.md).

## I

### IAU
The International Astronomical Union. Its definitions of the Stokes parameters, with those of the IEEE, are the subject of Hamaker and Bregman (1996).

### IEEE
The Institute of Electrical and Electronics Engineers, a professional society. Its journals and standards appear in the bibliography.

### IERS
The International Earth Rotation and Reference Systems Service, whose tables describe the rotation of the Earth. Casacore's measures data holds them, and a missing table gives the warning `MeasIERS::findTab`.

### ill-conditioning
The state of a problem in which small noise in the data causes large changes in the solution. Calibration at low frequency is strongly ill-conditioned.

### image
A picture of the sky, usually a FITS file. In the world of containers, the word also names the frozen set of files from which a container starts.

### image band
Another name for a [gridding band](#gridding-band), one slice of DDFacet's image cube. `--Freq-NBand` sets the number of image bands.

### image cube
The set of images of DDFacet's gridding bands. A cube of $`N`$ bands costs $`N`$ grids, whatever the order of the spectral fit.

### imaging
Computing an image of the sky from visibilities. See [Imaging and deconvolution](foundations/imaging-and-deconvolution.md).

### imaging weight
The factor that decides how much a visibility counts in an image. It is the data weight changed by a weighting scheme: natural, uniform or Briggs.

### IMAGING_WEIGHT
A column of a Measurement Set with one number per row and channel, holding the imaging weights that killMS computes (and that `ClipCal.py` can zero). DDFacet reads it when told to with `--Weight-ColName IMAGING_WEIGHT`.

### incoherent
Describes sources that radiate independently of each other, so that the cross terms between them average to zero. It is the reason why the visibilities of separate sources add.

### INI
A text format of settings: sections in square brackets, and one setting per line. See [Parset syntax](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/parset-syntax.md).

### integration time
The time over which the correlator averages one visibility. The column `INTERVAL` holds the nominal length of a time step.

### interferometer
An array that combines separate stations to reach the resolution of their spread. See [Radio interferometry](foundations/radio-interferometry.md).

### interval
Short for a [solution interval](#solution-interval), the stretch of time and frequency that one solution covers.

### intrinsic flux
Flux density with the beam and the corrections divided out. See [intrinsic flux scale](#intrinsic-flux-scale).

### intrinsic flux scale
The brightness scale of an image with the station beam and the calibration corrections divided out, which shows the true flux density of sources. The noise rises towards the edges of the beam on this scale.

### intrinsic image
An image on the [intrinsic flux scale](#intrinsic-flux-scale), with `.int.` in its name.

### IO worker
The worker process of DDFacet that reads and writes data, named `io00` in logs. It has a queue of its own, so a long read does not hold up the compute jobs.

### ionosphere
The upper layer of the atmosphere, where the Sun's radiation has freed electrons from atoms. These electrons shift the phase of a passing radio wave, by an amount that changes across the sky and in time.

### island
A connected region of emission in an image, as a unit of work. The SSD algorithms find their islands in the mask, and fit each one jointly, so they need a mask.

### isoplanatic
Describes a field over which the phase of the ionosphere is the same. One gain per station can then correct the whole field.

### ITU
The International Telecommunication Union.

### individual accountability
The French ZRR/PPST requirement that named individuals be responsible for access to and use of national supercomputers; it conflicts with a shared-account model in which a community maintainer runs jobs for many users.

## J

### J2000
A standard reference for sky coordinates, tied to the start of 2000.

### Jacobian
The matrix of all the partial derivatives of a model with respect to its unknowns. A least-squares solver uses it to compute a step.

### jansky
The unit of flux density, written Jy.

### jansky per beam
The unit of a radio image, written Jy/beam: the flux density inside one beam. A point source of $`S`$ Jy reads $`S`$ Jy/beam at its peak, in a restored image.

### job
One work item of DDFacet's or killMS's process pool, given to one worker. On a cluster it is the whole allocation of nodes from a batch scheduler, and in ddf-pipeline also a program that the pipeline starts.

### Jones chain
The product of the Jones matrices of one station, in the order of the signal's path. The matrix on the right acts first, and the order matters because matrices do not commute.

### Jones matrix
A 2-by-2 complex matrix that describes a linear effect on the two polarisations of a station. See [The measurement equation](foundations/measurement-equation.md).

### Jones terms
The usual effects of the measurement equation, each with a one-letter name: $`\mathbf{K}`$ the geometric phase, $`\mathbf{Z}`$ the phase of the ionosphere, $`\mathbf{F}`$ Faraday rotation, $`\mathbf{E}`$ the station beam, and $`\mathbf{G}`$ the electronics. See [The measurement equation](foundations/measurement-equation.md).

### JonesNorm
The image of DDFacet whose square root says, at each pixel, how much of the true flux an image shows. That square root is the factor between the intrinsic and apparent flux scales.

### JSON
JavaScript Object Notation, a text format of named values.

### Jy
The symbol of the [jansky](#jansky).

## K

### KAFCA
The solver of killMS that is a Kalman filter: it follows the gains from one solution interval to the next, using the Wirtinger Jacobian. `--SolverType KAFCA` selects it, and ddf-pipeline uses it for its direction-dependent solves.

### Kalman filter
A recursive estimator of a quantity that changes with time. It keeps an estimate and its uncertainty, and it updates both with each new measurement.

### Kalman gain
The matrix that turns a misfit in the data into a correction of the state of a Kalman filter. It has nothing to do with a station's gain.

### kappa
The factor $`\kappa`$ of KAFCA, which compares the residuals with what the filter expected, and scales the process covariance. It is at least 1.

### kernel
In DDFacet, the small pattern that spreads a visibility over grid cells; in killMS, the visibility that one direction alone would produce with unit gains. On a GPU it is a function run on many data items at once, and in an operating system the central program that manages the hardware and processes.

### killMS
The direction-dependent calibration tool these pages describe. It compares a sky model with the data, and writes solutions per station, direction, time and frequency.

### kMS
The short form of killMS in `kMS.py`, the program that runs a calibration. See [The options of `kMS.py`](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/reference/kms-options.md).

### Kogan shear
The $`w`$-dependent change of the coordinates $`u`$ and $`v`$ of a visibility, by $`w`$ times a constant of the facet. It places all facets on one tangent plane.

## L

### L1 and L2
Names of calibration products in the help of DDFacet's `--katdal-ApplyCal`, whose value `default` applies L1 + L2. In the library katdal, `l1` is a calibration stream, and `l1.G` is its product `G`.

### leakage
Polarisation leakage: part of Stokes I that an instrument turns into Q, U or V. Spectral leakage: power that spreads into neighbouring frequencies in a Fourier transform.

### least squares
A fit that looks for the values minimising the sum of the squared differences between data and model.

### Levenberg-Marquardt
An iterative algorithm for non-linear least squares, which is Gauss-Newton with a damping term that shortens the step. CohJones is built on it, with the damping `--LambdaLM`.

### linear polarisation
A polarisation in which the electric field oscillates along a fixed line across the direction of travel. LOFAR's receivers X and Y are linear, and Stokes Q and U measure it.

### LOFAR
The Low-Frequency Array, a radio telescope of fixed antennas spread over the Netherlands and beyond. A LOFAR station is a group of antennas whose signals are combined electronically.

### LOFARBeam
The library that provides the Python module `lofar.stationresponse`, the station beam of LOFAR. `--Beam-Model=LOFAR` uses it, and it needs a Measurement Set with LOFAR's own tables.

### log
A text record of what a program did. `DDF.py` writes `<name>.log`, and ddf-pipeline keeps one log per program in the directory named by `[control] logging`.

### login node
The machine of a cluster on which a user edits and submits work. It is not meant for computing.

### loop gain
The fraction of a peak that CLEAN subtracts at each step, `--Deconv-Gain` in DDFacet, 0.1 by default. It is a number of the algorithm, unrelated to a station's gain.

### LoSoTo
The LOFAR solutions tool, the software that defines the H5parm format. See [File formats](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/file-formats.md#h5parm).

### LoTSS
The LOFAR Two-metre Sky Survey, a survey of the northern sky from 120 to 168 MHz, at a target resolution of 6 arcseconds. ddf-pipeline was written for it. See [The LoTSS context](explanation/lotss-context.md).

### low-resolution image
An image made from the shorter baselines only, which is more sensitive to extended emission. ddf-pipeline makes them with `low_psf_arcsec`. See [Masks](explanation/masks.md).

### Lustre
A parallel file system for clusters. See [shared file system](#shared-file-system).

## M

### main lobe
The central peak of a point spread function or of a station beam. Its width sets the resolution of an image, and a Gaussian fitted to it gives the restoring beam.

### main process
The first process of a run of DDFacet or killMS. It decides what happens next, and it runs the minor cycle of most algorithms.

### main table
The table of a Measurement Set that holds the visibilities, with one row per baseline and per time step. See [Measurement Sets](foundations/measurement-sets.md).

### major cycle
A pass of deconvolution that goes back to the data. It predicts the sky model found so far, subtracts it from the visibilities, and grids what remains into a new residual image.

### MakeCatalog
`MakeCatalog.py`, the command of DDFacet's SkyModel package that runs PyBDSF on an image. See [SkyModel commands](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/skymodel-commands.md).

### MakeMask
`MakeMask.py`, the command of DDFacet's SkyModel package that makes a mask from an image, above a threshold in units of the local noise. See [SkyModel commands](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/skymodel-commands.md) and [Masks](explanation/masks.md).

### MakeModel
`MakeModel.py`, the command of DDFacet's SkyModel package that turns a DicoModel into a catalogue, and groups it into directions. See [SkyModel commands](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/skymodel-commands.md).

### Markov chain
A sequence of random steps, each of which depends only on the one before. A fit by Markov chain Monte Carlo, `fit=mcmc` in ddf-pipeline, uses such a chain to explore the possible values.

### mask
An image of zeros and ones that tells deconvolution where it may place components; masks may be automatic or external, and the SSD algorithms need one. In computing a bit mask is an integer whose bits serve as marks; these pages do not use the word in that sense.

### MaskDicoModel
`MaskDicoModel.py`, the command that removes from a DicoModel any component outside a mask. ddf-pipeline runs it from `image_phase1` on, and the next calibration and the next image start from the filtered model. See [Masks](explanation/masks.md).

### MaskedSols
An array of a merged solution file, true where no input file covered a block. `SmoothSols.py` drops it.

### MCMC
Markov chain Monte Carlo. See [Markov chain](#markov-chain).

### measurement equation
The formula that links the sky to the recorded visibilities, through all the effects on the way. For one source it has the form $`\mathbf{V}_{pq} = \mathbf{J}_p \mathbf{B} \mathbf{J}_q^H`$, with the Jones matrices of the two stations and the brightness matrix.

### Measurement Set
The format in which radio interferometers store their visibilities: a directory of tables in the format of Casacore. The acronym is MS.

### measures data
Casacore's tables of facts about the Earth and the sky: observatory positions, Earth orientation, leap seconds and ephemerides.

### MeerKAT
A radio telescope of 64 antennas in South Africa. DDFacet can read its archive format through katdal.

### memory leak
Memory that a long-running program fails to give back. DDFacet replaces its workers between major cycles, at most once every 600 seconds, to work around it.

### memory map
A way of reaching a file as if it were an array in memory. DDFacet's shared arrays are files in `/dev/shm` mapped in this way, and the system limit `vm.max_map_count` caps how many mappings a process may have.

### MergeSols
`MergeSols.py`, the killMS program that joins the solutions of several Measurement Sets into one file. Its file lacks `HasSolved` and holds zeros in `Stats`, so it does not show what was unsolved.

### MFS
Multi-frequency synthesis. See [multi-frequency synthesis](#multi-frequency-synthesis).

### MiB
Mebibyte, 1,024 × 1,024 bytes. These pages write powers of 1,024 as KiB, MiB and GiB, and powers of 1,000 as kB, MB and GB.

### minimum statistics
Estimating the noise from the lowest value in a box. Sources are positive, so the negative extreme of an area measures the noise alone.

### minor cycle
A loop of deconvolution that works in the image alone. It finds a peak, adds it to the sky model, and subtracts the point spread function, scaled, from the residual.

### MJD
Modified Julian Date. See [modified Julian date](#modified-julian-date).

### model
A sky model: a description of the sky as components. A beam model is a formula or library that computes a station beam, and in DDFacet and killMS the word alone means the sky model.

### MODEL_DATA
A column of a Measurement Set for visibilities predicted from a sky model. DDFacet can write it with `--Predict-ColName`.

### modified Julian date
A count of days from midnight at the start of 17 November 1858. The column `TIME` of a Measurement Set holds it in seconds, so it is a very large number.

### module
In Python, a file or package that a program imports. On a cluster, an environment module is software added to the shell by `module load`.

### Montblanc
An optional library for prediction by a direct Fourier transform, which works with a TensorFlow server. It is DDFacet's one exception to running on the CPU alone, through `--RIME-ForwardMode=Montblanc`.

### MORESANE
MOdel REconstruction by Synthesis-ANalysis Estimators, a deconvolution algorithm based on sparse representations. It is optional in DDFacet, through the package `pymoresane`, and it serves as an initial model for SSD.

### MPI
Message Passing Interface, the standard way for processes on several machines to exchange data. An MPI program runs as a fixed set of processes called ranks.

### mpi4py
The Python package that gives access to MPI. It needs an installed MPI library, such as Open MPI.

### mpirun
The launcher that starts the processes of an MPI program together.

### MS
Measurement Set. See [Measurement Set](#measurement-set).

### mscal
A set of TaQL functions specific to Measurement Sets, such as `mscal.ant1name()`. See [Querying with TaQL](foundations/measurement-sets.md).

### mslist
An option of ddf-pipeline, `[data] mslist`, that names the small list of Measurement Sets, and also the common name of such a file. See [small list](#small-list).

### MSMF
Multi-scale, multi-frequency: the name of the directory `DDFacet/Imager/MSMF/`, which holds the code of HMP. See [HMP](#hmp).

### MTMS-CLEAN
Multi-term multi-scale CLEAN, a wideband CLEAN that uses Taylor terms in frequency and several scales (Rau and Cornwell, 2011). Tasse et al. (2018) compare HMP with it.

### Mueller matrix
A 4-by-4 matrix that acts on the four correlations at once. It describes the same physics as a pair of Jones matrices.

### multi-frequency synthesis
Using a wide band to fill the uv plane, since one baseline falls at a different point at each frequency. It has a cost: an image that ignores the spectrum of the sources mistakes spectral change for structure.

### multi-scale
Describes a deconvolution that models the sky with shapes of several sizes, not with points alone. HMP and WSCMS are of this kind.

### maintainer
A community member who manages an application and assumes operational responsibility for executing jobs submitted by users in the service-access model of the SC26 work.

## N

### NaN
Not a Number, a special floating-point value that spreads through any calculation it enters.

### natural weighting
Imaging weights equal to the data weights. It gives the lowest noise when thermal noise dominates, and a broad point spread function, because the crowded short baselines dominate the sum.

### NCPU
The number of worker processes of a run: `--Parallel-NCPU` in DDFacet and `--NCPU` in killMS, where 0 means all that are available. ddf-pipeline has `NCPU_DDF` and `NCPU_killms`. See [Processes, threads and cores](foundations/computing-for-astronomers.md).

### NenuFAR
The New Extension in Nançay Upgrading LOFAR, a low-frequency radio telescope in France. DDFacet and killMS offer a beam model for it, with the value `NENUFAR`, through the Python module `nenupy`.

### NFS
Network File System, a way of reaching a disk over the network. Casacore's file locks can misbehave on it.

### NIterKF
An option of `kMS.py`, the number of repeats of the update of KAFCA in each solution interval. In ddf-pipeline, the option `NIterKF` of the section `solutions` is a list with one entry per solve, and only the entries of the KAFCA solves have an effect.

### NNLS
Non-negative least squares, a fit whose unknowns may not fall below zero. `--HMP-SolverMode=NNLS` uses it in place of the pseudo-inverse.

### node
On a cluster, one of the computers. In DDFacet's code and killMS's `--NodesFile`, a point on the sky around which a tessel is formed.

### norm
In DDFacet's images, the mean squared amplitude of the corrections at a pixel, held in `<name>.Norm.fits`; it equals the square of the beam power, and its square root is the factor between the intrinsic and apparent flux scales. In linear algebra it is a measure of the size of a matrix, and in ddf-pipeline the option `normalize` sets how solutions are normalised.

### norm image
An image that holds the [norm](#norm) of a run of DDFacet, `<name>.Norm.fits`.

### normalisation
Dividing solutions by a mean to remove a global amplitude (`--DDESolutions-GlobalNorm` in DDFacet, set by `normalize` in ddf-pipeline), or the Norm images whose square root says how much of the true flux an image shows. See [norm](#norm).

### NRAO
The National Radio Astronomy Observatory, in the United States. It operates the VLA.

### Numba
A library that compiles chosen Python functions to machine code while a program runs. DDFacet uses it in its WSCMS modes.

### NumPy
The Python package for numerical arrays, on which the three tools rest. See [Versions](foundations/versions.md).

### NVIDIA
A maker of GPUs, and the owner of the interface CUDA.

### named service account
A service account owned by a community maintainer and held operationally responsible for jobs submitted by users, proposed in the SC26 work to reconcile ZRR accountability with radio astronomy's shared workflow. See also [maintainer](#maintainer) and [ZRR](#zrr).

## O

### obsid
In ddf-pipeline, the part of the name of a Measurement Set before the first underscore, which identifies an observation. See [Bootstrap and astrometry](explanation/bootstrap-and-astrometry.md).

### OOM killer
Short for the [out-of-memory killer](#out-of-memory-killer) of Linux.

### Open MPI
A widely used library that implements MPI. See [MPI](foundations/computing-for-astronomers.md).

### OpenBLAS
A common BLAS library. By default it starts one thread per core in each process, so runs of these tools set `OPENBLAS_NUM_THREADS=1`.

### OpenCL
An open standard for running computations on GPUs and other devices, from many vendors.

### OpenMP
A standard for threads in compiled code, set by pragmas in the source, with `OMP_NUM_THREADS` as its usual setting. In the imager, the setting acts only on the rotation of coordinates and phases.

### out-of-memory killer
The part of Linux that picks a process and ends it with SIGKILL when memory runs out. A run that vanishes with no error message has often met it.

### oversampling
Tabulating a function at several positions per grid cell, so that a visibility can sit between cells. DDFacet's kernels are stored at 11 positions by default, `--CF-OverS`.

### oversubscription
Running far more threads than there are cores, which makes programs slower, because the time goes to switching between threads. The failure is silent: the run works, and it is only slower.

## P

### padding
Computing a facet on a grid larger than the facet, which moves the facet away from the edge of the taper, where the correction is poor. The ratio of the sizes is `--Facets-Padding`, 1.7 by default.

### parallactic angle
The angle between the north of the sky and the vertical of a station, at a point of the sky. The receivers of a station are fixed to the ground, and the sky turns, so this angle changes during an observation and mixes the linear polarisations.

### parallactic rotation
The rotation of a station's receivers against the sky, by the [parallactic angle](#parallactic-angle). See [Jones terms](#jones-terms).

### parallel hands
The correlations XX and YY, which pair the same polarisation.

### parent process
The process that started a given process. The processes of a machine form a tree in this way.

### parset
The parameter file of DDFacet, killMS and ddf-pipeline: a text file of settings in sections. Each `DDF.py` writes the settings that it really used in `<name>.parset`, a record of the run.

### PATH
An environment variable that lists the directories in which the shell looks for programs. Activating a virtual environment puts its `bin` directory at the front.

### PBS
Portable Batch System, a family of batch schedulers. Torque is one of them.

### peeling
Solving for the brightest source, subtracting it, and moving to the next, each source with its own gains. killMS solves for all directions together instead. See [Calibration](foundations/calibration.md).

### PEP
Python Enhancement Proposal. PEP 8 is the usual style guide of Python code.

### phase
The angle of a complex number, or where an oscillation stands in its cycle; this is the meaning on these pages. In computing the word also names a stage of a process.

### phase centre
The direction on the sky to which the delays of the data are referred, so that a source there has a phase of zero. An observation is centred on it, and DDFacet's image plane is tangent to the sky there.

### phase-only calibration
A calibration that applies the angle of the gains alone. In ddf-pipeline, the solve `DDS0` finds amplitudes and phases, and the image `image_phase1` then applies the phases only.

### phase rotation
Multiplying visibilities by a phase, which moves the origin of the image. DDFacet does this for each facet.

### phase screen
A thin sheet at a fixed height that models the ionosphere, giving a phase per direction and station.

### phased array
An array of fixed antennas whose signals are combined with chosen delays, so that its beam is steered electronically. See [aperture array](#aperture-array).

### pickle
Python's native format for saving objects. A DicoModel is one.

### pid
Process identifier, the number that identifies a process on a machine. DDFacet's directory `/dev/shm/ddf.<pid>` is named after it.

### pinning
Tying a process to one processor core, so that the operating system does not move it around. DDFacet pins each compute worker with `--Parallel-Affinity`.

### pip
The program that installs Python packages. See [Python environments](foundations/computing-for-astronomers.md).

### pipeline
A sequence of programs run automatically, each on the output of the one before. Here it usually means ddf-pipeline, whose main program is `pipeline.py`.

### PlotSols
`PlotSols.py`, the killMS program that draws solutions against time. See [Helper commands](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/reference/helper-commands.md).

### PNR
Peak-to-noise ratio, the value of a peak divided by the noise, printed in the log of DDFacet's minor cycle. See [Major and minor cycles](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/major-and-minor-cycles.md#the-ways-for-deconvolution-to-end).

### point source
A source too small for the array to resolve, which gives the point spread function in an image.

### point spread function
The image that a single point source gives, which is the inverse Fourier transform of the sampling of the uv plane. It is also called the *synthesised beam* or the *dirty beam*, and the acronym is PSF.

### pointing
One field of a survey, observed and reduced on its own. The word also names the direction in which a station beam points.

### polarisation
The behaviour of the direction of a wave's electric field. A station records it with two receivers at right angles, so a baseline gives four correlations.

### polarisation mode
The form of the polarisation that a run deals with. In killMS, `--PolMode` is `Scalar`, `IDiag` or `IFull`, and it says how many numbers describe a Jones matrix.

### POSIX
Portable Operating System Interface, a family of standards for compatibility between operating systems. *POSIX threads* are the standard threads of Linux and macOS.

### power-law spectrum
A spectrum in which flux density goes as a power of the frequency, a straight line on logarithmic axes: $`S = S_0 (\nu/\nu_0)^\alpha`$.

### pre-applied Jones matrix
A Jones matrix, such as a beam or an earlier solution, that killMS multiplies into the model before solving. The gains found are then relative to it.

### precession
The slow turning of the Earth's axis, which moves the coordinates of the sky over the years.

### precision
The size of the floating-point numbers of a run: single (4 bytes) or double (8 bytes).

### predict
To compute the visibilities that a sky model would produce. The step is called *prediction*.

### prefactor
The software that makes the first direction-independent calibration of LOFAR data; ddf-pipeline assumes that its data has been through this stage. See [How the tools fit together](foundations/how-the-tools-fit-together.md).

### primary beam
Another name for the [station beam](#station-beam).

### primary-beam correction
Dividing an image by the station beam, to recover true fluxes. A DDFacet image on the intrinsic flux scale carries this correction.

### prior covariance
In a Kalman filter, how uncertain the state is at the start. In KAFCA it is the matrix $`P`$, set by `--CovP`.

### process
A program while it runs: its code, its memory, the files it has open, and its number. It is the main unit of parallelism of DDFacet and killMS.

### process covariance
The matrix $`Q`$ of a Kalman filter, which says how much the state can change in one step. It has nothing to do with a process of the operating system.

### process pool
A group of worker processes that take jobs from a queue. DDFacet's is the AsyncProcessPool, and killMS uses it too.

### pseudo-inverse
A matrix that gives the least-squares solution of a linear system. HMP uses a stored pseudo-inverse with `--HMP-SolverMode=PI`, the default.

### PSF
Point spread function. See [point spread function](#point-spread-function).

### PyBDSF
The Python Blob Detector and Source Finder, a program that finds sources in radio images. Its Python package is `bdsf`, and `MakeCatalog.py` runs it.

### PyPI
The Python Package Index. See [Python Package Index](#python-package-index).

### pyproject
`pyproject.toml`, the file that declares a Python project: its name, version and dependencies. The limits in [Versions](foundations/versions.md) come from these files.

### python-casacore
The Python interface to Casacore, through which DDFacet, killMS and ddf-pipeline read Measurement Sets. See [Reading a Measurement Set with python-casacore](foundations/measurement-sets.md).

### Python Package Index
The public repository from which `pip` installs by default. See [Versions](foundations/versions.md).

### PPST
Protection of the Nation's scientific and technical potential: the French framework under which national supercomputing centres apply ZRR access and accountability restrictions.

## R

### radio-frequency interference
Signals from transmitters and electronics, which swamp the sky in some channels or at some moments. The acronym is RFI.

### radio interferometer measurement equation
The full name of the [measurement equation](#measurement-equation).

### rank
One process of an MPI program, and the number that identifies it. In linear algebra, the number of independent rows of a matrix.

### receiver
The electronics that digitise the voltage of an antenna, and add noise of their own. A station has two for its two polarisations, usually named X and Y.

### record array
A NumPy array whose elements have named fields, like the rows of a table. Cluster catalogues and the array `Sols` of a solution file are of this kind.

### reference frequency
The frequency at which the flux density of a source is given.

### reference phase
The one phase per direction, time slot and frequency block that no calibration can determine. Two runs can differ by it and be equally right, so compare phases between stations.

### region file
A text file in the format of the DS9 viewer, which marks places on the sky. DDFacet writes `<name>.tessel.reg`, with the borders of the facets.

### regularisation
Adding information to a problem that the data alone leaves ill-conditioned. In calibration it takes several forms: a prior, fewer parameters, smoothing, or longer intervals.

### rephasing
Moving the phase centre of a data set by a computation. See [phase rotation](#phase-rotation).

### residual
What remains of the data once the model, with its gains, is taken away. If the model explains the data, the residual is noise.

### residual image
What is left of an image once the sky model is subtracted. If deconvolution went well, it looks like noise.

### resolution
The smallest angle at which a telescope can tell two sources apart, about the wavelength divided by its size. For an array, the longest baseline plays the part of that size.

### restart
The option `restart`, on by default in ddf-pipeline, which skips a step when its output file exists; it looks at existence alone, not at content or options. It also names a second start of `pipeline.py` in the same directory, or a restart of a batch job by the scheduler.

### Restore
`Restore.py`, the DDFacet command that is meant to rebuild a restored image from a DicoModel and a residual image. In this version it does not start: at import it stops with an `ImportError`.

### restored image
The image that people look at: the sky model convolved with the restoring beam, plus the residual image. DDFacet writes `<name>.app.restored.fits`, and `<name>.int.restored.fits` when a correction exists.

### restoring beam
The Gaussian fitted to the main lobe of the point spread function, which gives a restored image its resolution. DDFacet writes its size in the header of the image, as `BMAJ`, `BMIN` and `BPA`.

### REW
The name of a kind of weighted imaging in the help of DDFacet's `--Weight-ColName`, which reads a dynamic spectrum from a FITS file. See [Weighting](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/weighting.md#where-the-data-weights-come-from).

### RFI
Radio-frequency interference. See [radio-frequency interference](#radio-frequency-interference).

### right ascension
The sky coordinate that corresponds to longitude on the Earth. Together with declination, it gives a position on the sky.

### RIME
Radio interferometer measurement equation. See [measurement equation](#measurement-equation).

### RMS
Root mean square: the square root of the mean of the squares. For noise with a zero average, it is the standard deviation.

### robust weighting
Another name for [Briggs weighting](#briggs-weighting).

### robustness
The parameter of Briggs weighting. In ddf-pipeline the option `robust` of the section `image` sets it, and `final_robust` sets it for the images of the full list.

### RSS
Resident set size, a column of the program `ps`: the memory of a process, in KiB. The pages of a shared array are counted once for each process that touched them, so these numbers do not add up.

## S

### sampling function
The description of which points of the uv plane were measured, written $`S(u, v)`$: 1 where a measurement exists, and 0 elsewhere. The point spread function is its inverse Fourier transform.

### scalar
A single number, in contrast with a matrix. A *scalar* Jones matrix is a number times the identity.

### scikit-build-core
The Python build tool through which DDFacet and killMS run CMake. See [Compiled extensions](foundations/computing-for-astronomers.md).

### scintillation
A rapid variation in amplitude caused by the ionosphere. See [The ionosphere](foundations/measurement-equation.md).

### SciPy
The Python package of scientific algorithms, a dependency of the three Python tools. See [Versions](foundations/versions.md).

### SEFD
System equivalent flux density: the flux density of a source that would double the power a receiver measures. In other words, it delivers as much power as the noise of the system.

### self-calibration
A loop that takes the sky model from an image of the same data, fits the gains against it, and images again. It works because the data holds far more measurements than there are gains. ddf-pipeline is a long loop of this kind, with a fixed number of rounds.

### semaphore
A shared counter that processes use to take turns, or as a lock. DDFacet creates named semaphores in `/dev/shm` to protect the visibilities while several facets subtract from them.

### shared dictionary
A Python dictionary whose contents live in shared memory. See [SharedDict](#shareddict).

### shared file system
A file system that all the nodes of a cluster see. NFS, BeeGFS, Lustre, GPFS and Ceph are examples, and `mpi_manager` of ddf-pipeline recognises them.

### shared library
A file of compiled code that programs load when they run, ending in `.so` on Linux. The system looks for such files in standard places and in `LD_LIBRARY_PATH`.

### shared memory
A region of memory that several processes map at once, so that what one writes the others read, with no copy. On Linux it appears as files in `/dev/shm`.

### SharedDict
A Python dictionary of DDFacet whose contents live in `/dev/shm`, as a directory of files, one per key. killMS uses it too. See [The process pool, shared memory and the cache](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/process-pool-and-shared-memory.md#shared-dictionaries).

### shear
Short for the [Kogan shear](#kogan-shear), a change of the coordinates of a visibility.

### SI
The International System of Units, the system of the metre, the kilogram and the second.

### sidelobes
The ripples of a point spread function or of a beam around its main lobe. Every source of a dirty image carries a copy of them, which can hide faint sources nearby.

### SIF
Singularity Image Format, the single-file image of Apptainer, with the extension `.sif`.

### SIGBUS
The signal that a process receives when it touches memory that cannot be provided, number 7 on Linux. For DDFacet and killMS it usually means a full `/dev/shm`, and the log says `killed by signal SIGBUS`.

### SIGINT
The signal sent by Ctrl+C at a terminal, number 2. A shell reports it as exit status 130.

### SIGKILL
The signal that ends a process at once, number 9, which the process cannot catch. The out-of-memory killer and batch schedulers use it.

### SIGTERM
The signal that asks a process to end. A batch scheduler normally sends it when a job reaches its time limit, and SIGKILL shortly after.

### SIGUSR1
A signal with no meaning of its own, also written USR1. `pipeline.py` takes it as a request to stop at the next step.

### sinc
Here the function $`\sin(x)/x`$, the unnormalised form, with the value 1 at $`x = 0`$. A linear change of phase across an average multiplies the amplitude by this factor.

### single precision
Floating-point numbers of 4 bytes, with about 7 significant decimal digits. See [precision](#precision).

### singular value
One of the numbers that measure how much a matrix stretches a vector along its main axes. The condition number is the ratio of the largest to the smallest of them.

### SKA
The Square Kilometre Array, an international radio telescope project, built in Australia and South Africa.

### SKA1
Phase 1 of the Square Kilometre Array, a name in the title of Braun et al. (2019). See [SKA](#ska) and [Bibliography](foundations/bibliography.md).

### SKA-Low
The low-frequency part of the Square Kilometre Array: 512 stations of 256 antennas, from 50 to 350 MHz.

### sky model
A description of the sky as components. It can be a catalogue, a DicoModel or a column of a Measurement Set.

### slice
killMS's code name for a solution interval in time, printed in its log. See [How a run is organised](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/how-a-run-is-organised.md#the-units-of-work).

### Slurm
A widely used batch scheduler, also written SLURM. `sbatch` submits a script, and `salloc` asks for an interactive allocation.

### small list
In ddf-pipeline, the list of the Measurement Sets that the early rounds use, given by the option `[data] mslist`, usually in `mslist.txt`. It holds one Measurement Set in four, because each early step is costly.

### smearing
The blurring of a source, and the loss of its amplitude, caused by averaging over a channel or an integration time. It grows with the distance from the phase centre and the length of the baseline. *Bandwidth smearing* comes from the width of a channel, and *time smearing* from the length of a time step.

### smooth beam
The mean station beam of an observation, interpolated from a coarse grid. `--Beam-Smooth` of DDFacet computes it, and it corrects the flux scale of the output.

### SmoothSols
`SmoothSols.py`, the killMS program that replaces the gains of a file by smoother ones, in the steps that `--InterpMode` lists. The step `TEC` fits the phases across frequency, with a total electron content and a constant phase, per direction, station and time slot.

### solid angle
The two-dimensional extent of a region of the sky, the analogue of an area on a sphere. Its unit is the steradian.

### SOLSDIR
The default directory of solution files in ddf-pipeline, with one sub-directory per Measurement Set. The option `[solutions] SolsDir` sets it.

### solset and soltab
In an H5parm file, a set of solutions, and one table of it. See [File formats](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/file-formats.md#h5parm).

### solution
One calibration result: a set of gains or Jones matrices. A solution file holds all the solutions of a run, in `killMS.<name>.sols.npz`, with one 2-by-2 matrix per time, frequency, station and direction.

### solution interval
The stretch of time and frequency over which one gain is assumed constant, and that one solution covers. A short interval follows fast changes and is noisier, and a long one averages more data.

### solution set
The output of one calibration of ddf-pipeline, with a name such as `DIS0` or `DDS0`. See [Output products](reference/output-products.md).

### solve
One run of calibration, as a noun. See [ddf-pipeline documentation](README.md).

### solver
The algorithm that finds the gains. killMS has two, chosen with `--SolverType`: CohJones and KAFCA. See [Calibration](foundations/calibration.md).

### source
On the sky, an object that emits radio waves. In computing, source code, as in *source tree*.

### source catalogue
A NumPy record array that lists single components of a sky model, the input of `kMS.py --SkyModel`. See [File formats](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/file-formats.md#source-catalogues).

### source suppression
The loss of the flux of a source that the sky model lacks, absorbed by calibration. The solver explains part of the source's signal with the gains, and the source fades in the corrected image.

### source tree
The folder that holds the source code of a tool. See [Versions](foundations/versions.md).

### sparsification
Dropping a random part of the averaging blocks in early major cycles, which only need to find the brightest sources. `--Comp-Sparsification` sets the factors.

### spatial frequency
A number of cycles per radian of a ripple across the sky. The coordinates $`(u, v)`$ are spatial frequencies.

### spectral index
The exponent of a power law that says how the flux density of a source changes with frequency. In $`S(\nu) = S_0 (\nu/\nu_0)^{\alpha}`$ it is $`\alpha`$.

### spectral leakage
In a Fourier transform, power that spreads into neighbouring frequencies. See [leakage](#leakage).

### spectral window
A set of channels described by one row of the table `SPECTRAL_WINDOW` of a Measurement Set. See [Measurement Sets](foundations/measurement-sets.md).

### SPIE
An international professional society for optics and photonics. Its proceedings appear in the bibliography.

### SQL
Structured Query Language, the query language of databases. TaQL looks like it.

### SSD
Sub-space deconvolution, or SubSpace Deconvolution in the paper on DDFacet: an algorithm that works on islands, and fits each one jointly with a genetic algorithm. It needs a mask. ddf-pipeline uses it by default.

### SSD2
A variant of SSD with a polynomial spectrum per pixel, and a chain of initial models. See [Deconvolution algorithms](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/deconvolution-algorithms.md#ssd2-and-ssd3).

### SSD3
A further variant of SSD, with more options on sizes of islands and initial models, and the only algorithm that runs its minor cycle on all MPI ranks. See [Deconvolution algorithms](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/deconvolution-algorithms.md#ssd2-and-ssd3).

### SSH
Secure Shell, the usual way to log in to another machine and run commands there. ddf-pipeline's MPI mode needs it, with no password, when the nodes share no file system. See [MPI mode](how-to/mpi-mode.md).

### STALL
A word in DDFacet's log, `STALL!`. It says that the peak at the start of a major cycle has not fallen enough from the previous one, so this minor cycle becomes the last.

### standard error
The output stream of a program that is meant for error messages, separate from its *standard output*, the stream of its normal output. Both reach the terminal unless they are redirected: `> run.out 2>&1` sends both to a file.

### standard output
The normal output stream of a program. See [standard error](#standard-error).

### state
In a Kalman filter, the vector of the unknowns being tracked: in KAFCA, the gains of one station. See [KAFCA and Kalman filtering](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/kafca.md#the-idea-of-a-kalman-filter).

### station
One element of an array, usually with one output signal. It is LOFAR's word, used here for any array element.

### station beam
The sensitivity of one station across the sky, also called the primary beam. A source away from its centre looks fainter.

### Stats
A field of a killMS solution file with four numbers per station and block: the standard deviation of the residuals, the largest residual, $`\kappa`$ of KAFCA, and the noise estimate. The first two are -1 for a station that was not solved.

### Stokes I
The total intensity of radiation, $`(XX + YY) / 2`$ here. Q, U and V are the other three [Stokes parameters](#stokes-parameters).

### Stokes parameters
The four numbers I, Q, U and V that describe polarised radiation. *Stokes I* is the total intensity, Q and U describe linear polarisation, and V describes circular polarisation. Most images are of Stokes I, which is $`(XX + YY) / 2`$ in the convention of these tools.

### stopping flux
The level at which a minor cycle of DDFacet ends and hands over to a major cycle. It is the largest of five candidates, each with an option.

### storage manager
The part of Casacore that lays a column out in a file. Dysco is one that compresses.

### sub-band
A slice of the observed band. LOFAR stores each sub-band, or each small group of sub-bands, in its own Measurement Set.

### sub-minor loop
The inner loop of WSCMS, on one scale. See [Deconvolution algorithms](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/deconvolution-algorithms.md#wscms).

### sub-space deconvolution
The full name of [SSD](#ssd), a deconvolution algorithm that works on islands.

### sub-table
A table inside a Measurement Set that the main table refers to, such as `ANTENNA` or `SPECTRAL_WINDOW`. It holds what does not change from row to row.

### sudo
The command that runs another command as the system's administrator.

### support
The size of a convolution kernel in grid cells. The two tools count it differently.

### swap
Disk space that the operating system may use when memory runs out. ddf-pipeline's manual asks for about 100 GB. See [Hardware and memory](how-to/hardware-and-memory.md).

### symbolic link
A small file that points at another file. ddf-pipeline uses them to give each Measurement Set access to its smoothed solutions. See [How the tools fit together](foundations/how-the-tools-fit-together.md).

### synthesised beam
Another name for the [point spread function](#point-spread-function). It is the response of the whole array, unlike the station beam, which is the response of one station.

### system temperature
The noise of a receiving system, expressed as a temperature, written $`T_\mathrm{sys}`$. With the effective area, it gives the SEFD.

### service-access model
A model that decouples the identity of the scientist requesting a computation from the identity of the executor, exposing a scientific application as a service. The SC26 paper proposes this model for radio astronomy under French ZRR/PPST rules.

### shared-account model
The traditional scientific-community practice of running jobs on infrastructure maintained by one or a few maintainers using a common account, which conflicts with the ZRR requirement of individual accountability.

## T

### table
Rows and named columns, in Casacore's format. A Measurement Set is a directory of tables.

### tangent plane
A flat plane that touches the sky at one point. DDFacet images all its facets on one tangent plane, at the centre of the image.

### taper
A smooth function that multiplies something. The word has several uses.

### TaQL
Table Query Language, Casacore's query language. It looks like SQL and knows about arrays.

### task log
A small file per process that DDFacet writes in `.ddf_task_logs`, recording the tasks of that process and the time of each. See [Log format](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/log-format.md#the-task-log).

### Taylor term
One term of a polynomial expansion in frequency around a reference frequency. Wideband CLEAN algorithms grid one image per term, and DDFacet grids a cube of bands instead.

### TEC
Total electron content. See [total electron content](#total-electron-content).

### TECU
The unit of total electron content: $`10^{16}`$ electrons per square metre.

### terminal
The window of text in which a person types commands and reads what programs print. A batch job has none.

### tessel
One region of a tessellation of the sky, the part assigned to one direction, in DDFacet and killMS. See [Facets and tessellation](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/facets.md#how-the-sky-is-cut).

### tessellation
A division of the sky into cells around a set of points. DDFacet cuts the image into facets this way, using the calibration directions as the points.

### TGSS
The TIFR GMRT Sky Survey, a survey of 90 % of the sky at 150 MHz made with the Giant Metrewave Radio Telescope. TIFR is the Tata Institute of Fundamental Research.

### thermal noise
The random noise of the receivers, which sets the deepest level that an image can reach. See [Weighting](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/weighting.md#what-the-choice-does-to-an-image).

### thread
One line of execution inside a process. All the threads of a process see the same memory.

### tier1
The LoTSS parsets of `examples/` in ddf-pipeline, whose names begin with `tier1`. See [Example parsets](reference/example-parsets.md).

### Tikhonov regularisation
Adding a term that pulls a least-squares solution towards a reference value. In killMS, `--LambdaTk` sets its weight in CohJones; zero disables it.

### time step
The time between two samples of a Measurement Set. The column `INTERVAL` holds the nominal length of a time step.

### tmpfs
A Linux file system held in memory, and `/dev/shm` is one. A file written there uses memory until someone deletes it.

### Torque
A batch scheduler of the PBS family. See [PBS](#pbs).

### total electron content
The number of free electrons in a column of one square metre along a line of sight. It sets the phase shift of the ionosphere, which falls as the inverse of the frequency.

## U

### uniform weighting
Imaging weights that divide each data weight by the local density of data in the uv plane, so that all regions of the plane count alike. It gives the sharpest point spread function and the highest noise.

### unitary matrix
A matrix whose conjugate transpose is its inverse. It keeps the length of a vector, as a rotation does.

### unpolarised
Describes radiation with Stokes Q, U and V equal to zero. An unpolarised source of 1 Jy gives XX = YY = 1 Jy.

### unsolved
Describes a station and time slot for which killMS found too little usable data, under 20 % of the station's visibilities. The gain then keeps the value of the slot before, or 1 if the station was never solved, so it looks like a good solution.

### UTC
Coordinated Universal Time, the primary time standard of clocks. DDFacet's time selections use it.

### uv
The name of a fast tool that installs Python packages, with its file `uv.lock` of exact versions in ddf-pipeline. The same letters name the coordinates of the [uv plane](#uv-plane).

### UV length
The length of a baseline projected on the plane across the line of sight, $`\sqrt{u^2 + v^2}`$.

### uv plane
The plane of spatial frequencies in which visibilities are samples. Each visibility is one value of the Fourier transform of the sky at a point $`(u, v)`$.

### UVW
The column of a Measurement Set that holds the baseline coordinates $`(u, v, w)`$ of a row, in metres. See [Measurement Sets](foundations/measurement-sets.md).

## V

### van Cittert-Zernike theorem
The result that the visibilities of an incoherent sky are the Fourier transform of its brightness. See [Radio interferometry](foundations/radio-interferometry.md).

### virtual environment
A directory that holds a link to a Python interpreter and its own set of installed packages. It changes nothing else on the machine, and it needs no administrator rights.

### visibility
The average, over a short time and one channel, of the voltage of one station multiplied by the complex conjugate of the voltage of another. It is one complex number per baseline, time, channel and correlation, and one sample of the Fourier transform of the sky.

### VLA
The Very Large Array, a radio telescope of dishes in New Mexico.

### vm max_map_count
The system limit `vm.max_map_count`, on how many memory mappings a process may have. DDFacet and killMS print a warning when it looks too low.

## W

### w-plane
One of the sampled values of $`w`$, with its kernel. DDFacet spaces its planes equally from 0 to `--CF-wmax`, with `--CF-Nw` planes, and a visibility beyond the last plane is dropped with no message.

### w-projection
An imaging method that treats the w-term as one more convolution in the uv plane: each visibility gets a kernel chosen by its $`w`$. See [W-projection and the convolution functions](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/w-projection.md).

### w-term
The phase term $`w(n-1)`$ that makes a wide field depart from a plain two-dimensional Fourier transform. It says that the sky is a sphere, and that a flat image cannot follow it.

### wavelength
The distance a wave travels during one cycle, the speed of light divided by the frequency. At 150 MHz it is 2 m.

### wavenumber
The number $`2\pi/\lambda`$, written $`k`$: the phase that a wave gains per metre.

### weight
A data weight: a property of a visibility, set by its noise. An imaging weight is a choice made when forming an image, and a beamforming weight is the factor applied to an antenna's signal in a station.

### WEIGHT and WEIGHT_SPECTRUM
The columns of a Measurement Set that hold data weights. `WEIGHT` has one number per correlation for a whole row, and `WEIGHT_SPECTRUM` also has one per channel.

### Wirtinger calculus
A way of differentiating functions of complex variables that treats a variable and its conjugate as independent. See [Wirtinger derivatives](#wirtinger-derivatives).

### Wirtinger derivatives
Derivatives with respect to a complex number and to its conjugate, taken as two independent variables. In calibration they give a Jacobian that falls apart into one small block per station, which is what makes killMS fast.

### wisdom
Short for [FFTW wisdom](#fftw-wisdom), stored knowledge of the fastest way to run a transform.

### Woodbury matrix identity
A formula that turns the inverse of a large matrix into the inverse of a small one. KAFCA relies on it to make its update affordable.

### worker process
A process of a pool that takes jobs from a queue. DDFacet names them `comp00`, `comp01` and so on, one per core.

### working directory
The directory in which a program starts. `pipeline.py` writes everything there, and its files are the only memory of a run, so a restart must use the same one.

### WSClean
A separate imaging program for radio astronomy, which uses w-stacking. The self-calibration of extracted targets in ddf-pipeline uses it.

### WSCMS
The multi-scale algorithm of the WSClean imager, implemented in DDFacet, with `--Deconv-Mode=WSCMS`. `WSCMS2` is a second version, in its own directory.

### WSCMS2
The second version of [WSCMS](#wscms) in DDFacet, in a directory of its own.

## X

### x86-64
The family of 64-bit processors of most servers and personal computers. See [Versions](foundations/versions.md).

### xarray
A Python package for labelled arrays. It is an optional dependency of DDFacet, which uses it for `.zarr` solutions, and `Npz2xarray.py` of killMS writes solutions through it.

### XX XY YX and YY
The four correlations of a visibility, with one receiver from each station. See [correlation](#correlation).

## Z

### Zarr
A storage format for chunked arrays, kept in a directory. DDFacet can read weights and solutions in it, and `Npz2xarray.py` of killMS writes it.

### zenith
The point of the sky straight above an observer.

### ZIP
An archive file format. A NumPy `.npz` file is a ZIP file that holds one array per field, and a killMS solution file is one of those.

### ZRR
Zone à Régime Restrictif, the French restrictive-access regime applied to national strategic computing centres; it enforces individual accountability for computing resources. See [Scientific applications as a service on French supercomputers](foundations/computing-for-astronomers.md#scientific-applications-as-a-service-on-french-supercomputers).

## _

### `apply_sols`
An option of ddf-pipeline, a list that says which part of the solutions each image applies: `P` for the phases, `AP` for amplitudes and phases. See [Options](reference/options.md).

### `ddf_image`
The function of `pipeline.py` that builds and starts one `DDF.py`. See [Options](reference/options.md).

### `exitafter`
An option of ddf-pipeline that stops a run at a chosen stage, such as `initial` or `phase`, with exit status 2. See [Options](reference/options.md).

### `killms_data`
The function of `pipeline.py` that calibrates a list of Measurement Sets. See [Options](reference/options.md).

### `LD_LIBRARY_PATH`
An environment variable that lists further directories in which the system looks for shared libraries at run time. See [Compiled extensions](foundations/computing-for-astronomers.md).

### `ndir`
An option of ddf-pipeline, `[solutions] ndir`, the number of directions that `ClusterCat.py` makes, 45 by default. See [Options](reference/options.md).

### `normalize`
An option of ddf-pipeline, a list that gives `--DDESolutions-GlobalNorm` of the images that apply solutions. It divides the solutions by a mean, to remove a global amplitude.
