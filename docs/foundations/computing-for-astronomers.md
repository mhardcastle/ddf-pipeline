# Computing for astronomers

*Explanation · [Foundations](README.md) · [ddf-pipeline](../README.md)*

These tools run in parallel on large arrays, and on Linux machines only. They
rely on a handful of computing ideas that a radio astronomer may meet first
through their failures: a run that dies with "bus error", a package that
imports on one machine and not another, a job that a cluster stops after
twelve hours, or a program that gets slower when given more cores.

The page explains each idea from plain words. Readers from computing will
know most of it and can read only the paragraphs about how the tools use each
idea. It gives no installation steps; see
[Install ddf-pipeline](../how-to/install.md).

## Processes, threads and cores

A *program* is a file of instructions, such as `DDF.py`. A *process* is a
program while it runs: its code, its memory, its open files, and its *process
id* or pid. One program can run as many processes at once.

Every process is started by another one, its *parent*, so the processes of a
machine form a tree. A run of ddf-pipeline is such a tree: a shell starts
`pipeline.py`, which starts `DDF.py` and `kMS.py`, and each of those starts
worker processes.

A *thread* is one line of execution inside a process. All threads of a
process share memory, so they exchange data at no cost, but they can corrupt
it if they write at the same moment. A *processor core* runs one thread at a
time. Many processors present two *hardware threads* per core,
*hyperthreading*; the operating system then reports twice as many processors.
The threads share the core's hardware. `nproc` prints what the operating
system offers. [Hardware and memory](../how-to/hardware-and-memory.md) notes
that hyperthreading gives no
significant advantage for these programs, so count physical cores.

Python imposes a constraint: the standard interpreter runs Python code in one
thread at a time, under the *global interpreter lock*. Threads therefore
cannot speed up Python code itself. To use many cores, DDFacet and killMS
start worker processes, each with its own interpreter. The number of workers
is `--Parallel-NCPU` in DDFacet and `--NCPU` in killMS, with 0 meaning all
that are available. DDFacet also pins each worker to one core by default
(`--Parallel-Affinity`).

The word *job* has several meanings: one work item for a worker process, one
program that ddf-pipeline starts, or a whole allocation on a cluster. *Channel*
also has two meanings: a frequency channel in the data and a link between
processes.

### Exit status and signals

When a process ends it leaves an *exit status*: zero means success, any other
value failure. The word "reports" matters: a program can exit with 0 after
producing a poor result.

A *signal* is a short message from the operating system to a process, and most
signals end it by default. A shell reports a process ended by a signal as 128
plus the signal's number. Four matter here:

| Signal | Number | Usual cause | Exit status in a shell |
|---|---|---|---|
| SIGINT | 2 | Ctrl+C at a terminal | 130 |
| SIGTERM | 15 | a batch scheduler ending a job | 143 |
| SIGKILL | 9 | memory ran out, or a forced end | 137 |
| SIGBUS | 7 | memory that could not be provided, in `/dev/shm` here | 135 |

When memory runs out, Linux picks a process and kills it with SIGKILL; the
process cannot react. A run that vanishes with no error message has often met
this *out-of-memory killer*. On a cluster, the scheduler does the same to a job
that exceeds its memory limit. ddf-pipeline treats `SIGUSR1` as a request to
stop at the next step.

### Environment variables

Every process carries *environment variables*: named strings inherited from
its parent and passed to its children. `PATH` lists the directories in which
the shell looks for programs; `HOME` is the user's home directory. A variable
set at the top of a process tree reaches every process of the tree, which is
how a setting exported before `pipeline.py` starts reaches all workers. The
command `env` prints them.

## Memory, shared memory and /dev/shm

Each process has its own private memory. That protects processes from each
other, but all workers of a DDFacet run need the same visibilities and grids,
which can reach tens of gigabytes. Copying them to each worker would multiply
the memory needed and the time.

*Shared memory* is a region of memory that several processes map at once, so
what one writes the others read with no copy. On Linux shared memory appears
as files in `/dev/shm`, a *tmpfs* held in the machine's memory. A file written
there uses memory until it is deleted.

DDFacet creates shared arrays and other entries under the prefix `ddf.<pid>`,
named after its main process, and removes them when it cleans up:

```text
rm -rf /dev/shm/ddf.<pid>
```

killMS uses the same machinery through DDFacet's code. Beside these entries,
`/dev/shm` holds semaphores such as `sem.ddf.<pid>...` and entries left by
OpenMP.

Three facts explain most failures:

**It has a size limit.** The size of `/dev/shm` is set when the machine starts,
usually half of its memory on Linux. If a run needs more, a worker touches
memory that does not exist, receives SIGBUS, and the run dies. DDFacet checks
the size when it starts and warns when it is less than 60 % of RAM,
recommending 90 %. Changing it needs administrator rights:

```text
sudo mount -o remount,size=90% /dev/shm
```

DDFacet also checks `vm.max_map_count` (warning below 500000, recommending
1000000) and memory-lock limits. Inside a Docker container, `/dev/shm` holds
64 MiB unless `--shm-size` raises it, which is far too little.

**It uses real memory.** A shared array is memory however it is reached, so a
memory limit must count private memory and `/dev/shm` together.

**Its files outlive the program.** If a process is killed before cleaning up,
its files remain and keep using memory until deleted. `CleanSHM.py` removes
DDFacet's leftovers for the user; it does not check that another run is dead,
so do not start it while a run of that user is working. `pipeline.py` calls
`CleanSHM.py` at the start of a run.

`/dev/shm` is also why `DDF.py` and `kMS.py` run on Linux only: the directory
is written into the code. `pipeline.py` runs both, so it needs Linux too. On
macOS use a Linux container or a Linux machine; see
[the Singularity recipe](../legacy/singularity.md).

## Python environments

Most of these tools is Python and depends on dozens of packages: NumPy for
arrays, python-casacore for Measurement Sets, Astropy for FITS files, and
others. Each package exists in many versions, and the tools often need
particular ones; see [Versions](versions.md) for the ranges in the current
`pyproject.toml` files.

A *virtual environment* is a directory holding a link to a Python interpreter
and its own set of installed packages. Installing into it changes nothing
else on the machine and needs no administrator rights. The ddf-pipeline
installers create one with `uv` (`uv venv -p 3.12` in `.venv`), and
`source .venv/bin/activate` (or `source init_dev_venv.sh`) puts it in front of
`PATH`. Activation applies to one shell and its children, so each new terminal
needs it again. A failing `DDF.py: command not found` usually means the
environment is not active; `command -v DDF.py` shows which file would run.

`pip` installs Python packages, and `uv` is a faster tool that does the same
and more. ddf-pipeline's `uv.lock` records exact versions for it. A package
name on the Python Package Index need not mean what it seems; [Versions](versions.md)
lists the traps.

## Compiled extensions

Python is too slow for the inner loops of imaging. Those loops are written in
a compiled language, and a *compiled extension* makes them available to
Python as a shared library (`.so` on Linux). Compilation turns source code into
machine code for one processor and one operating system.

Each tool has a compiled core:

| Tool | Compiled part | Language | Built with |
|---|---|---|---|
| DDFacet | gridder and degridder under `DDFacet/Gridder/` | C++ | CMake, through scikit-build-core |
| killMS | prediction and matrix operations under `killMS/Predict/` and `killMS/Array/` | C | CMake |
| python-casacore | wrapper around the C++ library Casacore | C++ | its own build |

DDFacet also uses Numba, which compiles chosen Python functions to machine
code while the program runs, in its WSCMS modes.

Compiled code brings four kinds of problem:

- **A compiler is needed at installation**, with headers and libraries.
- **The result depends on the platform.** An extension built for x86-64 does
  not run on 64-bit ARM, and code written for one may not compile on the other.
  killMS's `killMS/Array/Dot/dot0.c` includes the x86-only header
  `emmintrin.h`, so it does not compile on arm64 without adaptation. The
  installers target x86-64 clusters [Adastra](../machines/adastra.md) and
  [Jean Zay](../machines/jean-zay.md).
- **The result depends on the Python and NumPy it was built against.** After
  either changes, an extension may refuse to import and must be rebuilt.
- **Shared libraries must be found at run time.** The system looks in standard
  places and in `LD_LIBRARY_PATH`. An error such as `cannot open shared object
  file` means one was not found.

## Containers

A *container* runs a process or process tree with its own view of the file
system, on the same kernel as the machine. Everything a program needs lives
in an *image*, which does not change. Starting an image gives a container. It
is lighter than a virtual machine and gives the same software on every Linux
machine.

Two systems are common:

| System | Used on | Needs | Image |
|---|---|---|---|
| Docker | personal machines, servers | a service run by root and membership of a privileged group | layers kept by the service |
| Apptainer, also known as Singularity | clusters | no privileges at run time | one file, usually `.sif` |

Clusters prefer Apptainer because a user has no administrator rights there.
ddf-pipeline ships the recipe `ddf-py3.singularity`; see
[the Singularity recipe](../legacy/singularity.md).

A container sees only what is passed to it:

- **Data must be mounted.** Docker uses `-v`; Apptainer uses `--bind`.
- **`/dev/shm` needs attention.** Docker gives 64 MiB by default, so a run
  needs `--shm-size`; a memory limit must count it too.
- **A GPU must be passed through**, with `--nv` for NVIDIA GPUs, if one is
  used.

## Clusters and batch schedulers

A *cluster* is a set of computers, called *nodes*, joined by a fast network,
usually with a shared file system. A user logs in to a *login node* for
editing and submitting work; the work runs on *compute nodes*.

A *batch scheduler* decides who runs where and when. Slurm is common here, and
PBS and Torque are others. You describe what you need (nodes, cores, time),
and the scheduler queues a *job*. `sbatch` submits a script that runs later
with no terminal attached; `salloc` asks for an interactive allocation. The
launchers of this branch are described in
[Adastra](../machines/adastra.md) and [Jean Zay](../machines/jean-zay.md).

Cluster rules shape how these tools run:

- **A job has a time limit.** A LoTSS reduction takes days, so a run must stop
  and resume. ddf-pipeline's `restart` option, on by default, skips a step
  whose output file already exists; the `exitafter` option stops after a named
  step. When the limit arrives, the scheduler normally sends SIGTERM and then
  SIGKILL.
- **A job has a memory limit.** The scheduler enforces it, and shared memory
  usually counts; the size of `/dev/shm` on a compute node is set by its
  administrators and should be checked before a long run. The
  [Hardware and memory](../how-to/hardware-and-memory.md) asks for at least
  192 GB of memory for a full low-frequency reduction.
- **Software comes through modules.** A command such as `module load python`
  adjusts `PATH` and other variables. The machine notes list the modules used
  by the installers.
- **Fast storage is limited.** A full 8-hour dataset needs several terabytes
  of fast storage; a shared file system is slower, and all workers read
  through it. Casacore's file locks behave differently on network file
  systems. The [run reports](../runs.md) record sizes and timings for a
  realistic dataset.

## MPI

Shared memory stops at the edge of a node. To use several nodes, processes
must exchange messages over the network. *MPI*, the Message Passing
Interface, is a standard for this, implemented by libraries such as Open MPI
(Jean Zay) and Cray MPICH (Adastra). An MPI program runs as a fixed set of
processes called *ranks*, started together by a launcher such as `mpirun` or
`srun`. Each rank has a number and the processes send data by rank. In
Python, `mpi4py` gives access to MPI; it needs an installed MPI library and is
an optional dependency of the three tools through the extra `mpi-support`.

These tools combine two levels of parallelism:

- Inside a node, worker processes share memory through `/dev/shm`.
- Between nodes, MPI carries data and synchronises ranks.

ddf-pipeline distributes work per node or rank and keeps each Measurement Set
on the node that holds it. The number of ranks must not exceed the number of
Measurement Sets in both `mslist` and `full_mslist`: an extra idle rank would
wait forever in an MPI collective. The pipeline checks this at startup and
aborts with a configuration error; see `utils/startup_checks.py`. The
[Adastra](../machines/adastra.md) and [Jean Zay](../machines/jean-zay.md)
notes give the validated layouts: up to 12 nodes, with one or two ranks per
node (three on one 3-node test), and `NCPU_DDF` / `NCPU_killms` matching the
threads per rank.

When `mpi4py` is missing, or the program runs as one process, the tools work on
one node. The [run reports](../runs.md) record the multi-node and multi-rank
runs of this branch.

## Scientific applications as a service on French supercomputers

French national supercomputing centres are classified as **Zone à Régime
Restrictif (ZRR)** under the **PPST** framework for protecting the nation's
scientific and technical potential. The rules require **individual
accountability** and nominative access, which conflicts with the traditional
**shared-account model** in which a scientific community runs jobs on
infrastructure maintained by one or a few maintainers. Next-generation radio
telescopes such as SKA will produce **exascale data volumes**, so the radio
astronomy community needs access to these systems without weakening their
security model.

The SC26 Workshops paper *Enabling Radio Astronomy to Use French
Supercomputers* (Certenais, Bodin and De Zordo, 2026,
<https://doi.org/10.1109/SCW72768.2026.00093>) studies a **service-access
model** that decouples the identity of the user from the identity of the
executor. It builds on two components:

- **Ephemeral Buffers (EB)** for transient data logistics, moving input and
  output data through temporary storage; and
- **Application Microservices (AM)** for maintainer-mediated job execution.

The operational model is completed by a **named service account** owned by a
community **maintainer**, who assumes operational responsibility for executing
jobs submitted by users; this arrangement is under discussion with French HPC
security stakeholders. The framework was validated independently of that
proposal by deploying a parallel **DDF Pipeline** — a direction-dependent
self-calibration imaging pipeline for the LOFAR radio telescope (an SKA
pathfinder), co-developed with the ECLAT joint laboratory and NumPEx — as a
service on the Jean Zay supercomputer. The download/run/upload workflow reached
137.9 MB/s for download and 28.73 MB/s for upload with submission overhead under
one second, and the pipeline scaled from 68.8 hours on 1 node to 8.7 hours on
24 nodes (about 7.9× speed-up). Cross-center executions between Jean Zay and
Adastra were also validated, motivating future **cross-facility deployment**
within the EB/AM framework.

## GPUs

A *graphics processing unit* or GPU is a processor with thousands of simple
cores, suited to one small operation on a large array. It has its own memory,
so data must be copied to it and back, and that memory can be much smaller
than the machine's. Programs reach a GPU through an interface such as CUDA
(NVIDIA) or OpenCL.

DDFacet and killMS run on the CPU; their gridding and solvers have no GPU
code. DDFacet has one optional exception: prediction through the external
package Montblanc, which works with a TensorFlow server
(`--RIME-ForwardMode=Montblanc`). No run of this branch used a GPU.

## Thread settings of numerical libraries

NumPy hands heavy linear algebra to a *BLAS* library, the Basic Linear Algebra
Subprograms; OpenBLAS is a common one. It is free to use threads inside each
call and by default starts as many threads as the machine has cores. A DDFacet
run already has one worker per core. If each worker's BLAS also starts one
thread per core, a 32-core machine gets $`32 \times 32 = 1024`$ threads
competing for 32 cores. This *oversubscription* makes programs slower: the
threads spend their time waiting and switching.

The fix is a line that appears in the scripts of these tools:

```text
export OPENBLAS_NUM_THREADS=1
```

Three rules follow:

- **Set the variable before the program starts.** OpenBLAS reads it when the
  library loads, at NumPy import. Exporting it in the shell or at the top of a
  job script is reliable; the children inherit it. `slurm/env.sh`,
  `scripts/pipeline_mpi.sh`, `misc/DDF.sh` and `init_dev_venv.sh` all set it.
  The line of `kMS.py` that would set it is commented out, so killMS does not
  protect itself; a run started by hand needs the same export.
- **A wrong value gives no error.** The run works and is only slower. The
  signs are a load far above the number of cores and poor speed.
- **Other libraries have their own variables.** `MKL_NUM_THREADS` for Intel's
  Math Kernel Library, and `OMP_NUM_THREADS` for anything parallelised with
  OpenMP, a standard for threads in compiled code. DDFacet sets
  `OMP_NUM_THREADS` itself in a few stages; the BLAS variables are not set by
  the tools for you.

## What this means in practice

- A failure with SIGBUS points to `/dev/shm`. A silent death points to
  memory.
- Each new shell needs its environment activated.
- A build that worked on one machine may need rebuilding on another with a
  different processor, Python or NumPy. killMS's C code needs an x86-64
  adaptation to build on arm64.
- On a cluster, check the time limit, memory limit, `/dev/shm` size, the
  number of MS against the number of MPI ranks, and storage speed before a
  long run.
- Before a run, export `OPENBLAS_NUM_THREADS=1`.
- ddf-pipeline starts `MemMonitor.py` and `IOMonitor.py` itself. `[control]
  monitor_dir` decides where their CSV files go: unset means the home
  directory, `.` means the run directory (recommended, so two runs do not
  overwrite each other), or a path.

## Related

- [Versions](versions.md) lists the package limits and validated commits.
- [The process pool and shared memory](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/process-pool-and-shared-memory.md)
  describes DDFacet's machinery.
- [Memory and `/dev/shm`](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/how-to/memory-and-dev-shm.md)
  gives settings for large images.
- [Adastra](../machines/adastra.md), [Jean Zay](../machines/jean-zay.md) and
  [Run reports](../runs.md) give the current cluster setup and measurements.
