"""Start-up configuration checks for the ddf-pipeline scripts.

Pure Python (no DDFacet/casacore imports) so the checks can be unit-tested on a
laptop and run before any MPI collective or pipeline step starts.
"""


def _read_mslist(path):
    """Return ``(names, blank_line_numbers)`` for one MS list file."""
    names = []
    blank = []
    with open(path) as handle:
        for lineno, line in enumerate(handle, 1):
            stripped = line.strip()
            if not stripped:
                blank.append(lineno)
                continue
            name = stripped.split(":")[-1].strip()
            if not name:
                blank.append(lineno)
                continue
            names.append(name)
    return names, blank


def check_mslist_ranks(mslist, full_mslist, mpi_size):
    """Validate the configured MS lists before the pipeline starts.

    Returns a list of error strings. Every MPI rank must have at least one MS
    because the imaging and calibration collectives run on ``MPI.COMM_WORLD``:
    with fewer MS than ranks the extra ranks stay idle and the first barrier
    deadlocks. Blank MS entries are rejected as before.
    """
    errors = []
    for label, path in (("mslist", mslist), ("full_mslist", full_mslist)):
        if not path:
            continue
        try:
            names, blank = _read_mslist(path)
        except OSError:
            errors.append(f"{label} '{path}' not found")
            continue
        if blank:
            shown = ", ".join(str(n) for n in blank[:5])
            suffix = ", ..." if len(blank) > 5 else ""
            errors.append(f"{label} '{path}' has blank MS entries at line(s) {shown}{suffix}")
        if mpi_size and len(names) < mpi_size:
            errors.append(f"{label} '{path}' has {len(names)} MS for {mpi_size} MPI ranks")
    return errors


def mslist_config_message(errors):
    """Return the user-facing error message for ``check_mslist_ranks`` errors."""
    return (
        "Configuration error: " + "; ".join(errors) + ". "
        "Every MPI rank needs at least one Measurement Set because the imaging "
        "and calibration collectives run on MPI.COMM_WORLD; idle ranks otherwise "
        "deadlock. Reduce --nodes/--ntasks-per-node so that the number of ranks "
        "is <= the number of MS, or provide an MS list with at least as many MS "
        "as MPI ranks."
    )
