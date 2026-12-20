#!/usr/bin/env python3
"""SLURM performance report: time, CPU efficiency, memory (max and average), energy.

Reads the pipeline step (``<jobid>.0``) from ``sacct`` and prints one line per job:

    job  nodes  elapsed_s  cpu_s  cpu_eff  maxRSS  avgRSS  maxVMSize  avgVMSize  energy_J

With ``--json`` it prints the sanitised report row used by ``docs/runs.md`` instead
(no account, user, hostnames, working directory or raw sacct JSON).

Usage:
  perf_report.py -j 839738,841042
  perf_report.py -j 6300245 --cpus-per-node 192 --machine Adastra \
      --dataset "LoTSS big" --config examples/lotss_mpi-no_low.cfg \
      --launcher slurm/adastra.slurm --json
  perf_report.py --from-csv "$SCRATCH/ddf-sim-dataset/scaling/scaling.csv"
"""
import argparse
import json
import subprocess
import sys

BASE_FIELDS = ["JobID", "State", "Elapsed", "TotalCPU", "AveCPU", "AllocCPUS",
               "NNodes", "MaxRSS", "AveRSS", "MaxVMSize", "AveVMSize",
               "ConsumedEnergyRaw"]
EXTRA_FIELDS = ["ExitCode", "Partition", "Timelimit", "NTasks", "Exclusive", "Start"]
FIELDS = BASE_FIELDS + EXTRA_FIELDS


def hms_to_s(value):
    """'00:14:13' or '1-02:03:04' -> seconds; 0 for Unknown/empty."""
    value = (value or "").strip()
    if not value or value == "Unknown":
        return 0.0
    days = 0
    if "-" in value:
        d, value = value.split("-", 1)
        days = int(d)
    parts = [float(x) for x in value.split(":")]
    if len(parts) == 3:
        h, m, sec = parts
    elif len(parts) == 2:
        h, m, sec = 0.0, parts[0], parts[1]
    else:
        h, m, sec = 0.0, 0.0, parts[0]
    return days * 86400 + h * 3600 + m * 60 + sec


def size_to_bytes(value):
    """'14628K', '1.5G', '512M', '0' -> bytes."""
    value = (value or "").strip()
    if not value or value in ("0", "Unknown"):
        return 0
    units = {"K": 1024, "M": 1024 ** 2, "G": 1024 ** 3, "T": 1024 ** 4}
    if value[-1] in units:
        return int(float(value[:-1]) * units[value[-1]])
    return int(float(value))


def _available_fields():
    """Return the field names this Slurm version accepts, or None if unknown."""
    try:
        out = subprocess.check_output(["sacct", "--helpformat"], text=True)
    except Exception:
        return None
    fields = {token for token in out.split() if token and token[0].isalpha()}
    return fields or None


def sacct_rows(jobids):
    available = _available_fields()
    wanted = [f for f in FIELDS if available is None or f in available]
    cmd = ["sacct", "-P", "-n", "-j", str(jobids), "--format=" + ",".join(wanted)]
    out = subprocess.check_output(cmd, text=True)
    indices = [FIELDS.index(f) for f in wanted]
    rows = []
    for line in out.splitlines():
        if not line.strip():
            continue
        values = line.split("|")
        row = [""] * len(FIELDS)
        for index, value in zip(indices, values):
            row[index] = value
        rows.append(row)
    return rows


def metrics(row, cpus_per_node=40):
    (jid, state, elapsed, totalcpu, avecpu, cpus, nodes,
     maxrss, avgrss, maxvm, avgvm, energy) = row[:len(BASE_FIELDS)]
    elapsed_s = hms_to_s(elapsed)
    cpu_s = hms_to_s(totalcpu)
    alloc = int(cpus) if cpus.strip().isdigit() else 0
    nnodes = int(nodes) if nodes.strip().isdigit() else 0
    # Jean Zay's sacct reports 80 CPU/node but the node has 40; use the physical count.
    used = nnodes * cpus_per_node if cpus_per_node else alloc
    eff = cpu_s / (elapsed_s * used) if elapsed_s and used else 0.0
    return {
        "job": jid, "state": state, "nodes": nnodes, "used_cpus": used,
        "elapsed_s": elapsed_s, "cpu_s": cpu_s, "ave_cpu_s": hms_to_s(avecpu),
        "cpu_eff": eff,
        "maxrss_GiB": size_to_bytes(maxrss) / 1024 ** 3,
        "avgrss_GiB": size_to_bytes(avgrss) / 1024 ** 3,
        "maxvmsize_GiB": size_to_bytes(maxvm) / 1024 ** 3,
        "avgvmsize_GiB": size_to_bytes(avgvm) / 1024 ** 3,
        "energy_J": int(energy) if energy.strip().isdigit() else 0,
    }


def _extra(row):
    values = list(row[len(BASE_FIELDS):])
    values += [""] * (len(EXTRA_FIELDS) - len(values))
    return dict(zip(EXTRA_FIELDS, values[:len(EXTRA_FIELDS)]))


def build_report(job_row, step_row, cpus_per_node=40, threads_per_core=1,
                 machine="", dataset="", config="", launcher="", exclusive=None):
    """Return one sanitised report row from the job row and the pipeline step row.

    The job row supplies elapsed/state/exit code/partition/time limit/energy; the
    pipeline step ``.0`` supplies TotalCPU, MaxRSS/AveRSS and the task count.
    """
    jm = metrics(job_row, cpus_per_node)
    sm = metrics(step_row, cpus_per_node)
    je = _extra(job_row)
    se = _extra(step_row)
    nodes = jm["nodes"]
    ntasks = int(se["NTasks"]) if se.get("NTasks", "").strip().isdigit() else nodes
    ntasks_per_node = ntasks // nodes if nodes and ntasks % nodes == 0 else (ntasks / nodes if nodes else 0)
    cpus_per_task = (cpus_per_node // ntasks_per_node
                     if ntasks_per_node and cpus_per_node % ntasks_per_node == 0
                     else (cpus_per_node / ntasks_per_node if ntasks_per_node else 0))
    elapsed_s = jm["elapsed_s"]
    cpu_s = sm["cpu_s"]
    capacity = nodes * cpus_per_node
    cores_avg = cpu_s / elapsed_s if elapsed_s else 0.0
    eff = cores_avg / capacity if capacity else 0.0
    exclusive_raw = je.get("Exclusive", "").strip().upper()
    if exclusive is None:
        exclusive = bool(exclusive_raw and exclusive_raw != "NO")
    start = je.get("Start", "") or se.get("Start", "")
    jobid = job_row[0].split(".")[0]
    return {
        "dataset": dataset,
        "config": config,
        "machine": machine,
        "partition": je.get("Partition", "") or se.get("Partition", ""),
        "date": start[:10],
        "jobid": jobid,
        "launcher": launcher,
        "nodes": nodes,
        "ntasks_per_node": ntasks_per_node,
        "cpus_per_task": cpus_per_task,
        "threads_per_core": threads_per_core,
        "exclusive": bool(exclusive),
        "time_limit": je.get("Timelimit", "") or se.get("Timelimit", ""),
        "state": jm["state"],
        "exit_code": je.get("ExitCode", "") or se.get("ExitCode", ""),
        "elapsed": job_row[2],
        "elapsed_s": elapsed_s,
        "maxrss_gib": sm["maxrss_GiB"],
        "averss_gib": sm["avgrss_GiB"],
        "total_cpu_s": cpu_s,
        "cpu_capacity_threads": capacity,
        "cpu_cores_avg": cores_avg,
        "cpu_efficiency_pct": 100.0 * eff,
        "energy_j": jm["energy_J"],
    }


def jobids_from_csv(path):
    ids = []
    with open(path) as fh:
        next(fh, None)
        for line in fh:
            parts = line.strip().split(",")
            if len(parts) >= 3 and parts[2].isdigit():
                ids.append(parts[2])
    return ids


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-j", "--jobs", default=None, help="comma-separated job IDs")
    p.add_argument("--from-csv", default=None, help="read job IDs (column 3) from a scaling.csv")
    p.add_argument("--cpus-per-node", type=int, default=40,
                   help="physical CPUs per node (Jean Zay cpu_p1: 40; Adastra GENOA: 192)")
    p.add_argument("--threads-per-core", type=int, default=1,
                   help="threads per core for the report row (default 1)")
    p.add_argument("--machine", default="", help="machine label for --json")
    p.add_argument("--dataset", default="", help="dataset label for --json")
    p.add_argument("--config", default="", help="config label for --json")
    p.add_argument("--launcher", default="", help="launcher label for --json")
    p.add_argument("--json", action="store_true",
                   help="print sanitised JSON report rows instead of the table")
    p.add_argument("--exclusive", action="store_true",
                   help="mark the job exclusive when sacct does not expose the Exclusive field")
    args = p.parse_args(argv)

    ids = args.jobs
    if args.from_csv:
        ids = ",".join(jobids_from_csv(args.from_csv))
    if not ids:
        p.error("give -j or --from-csv")

    rows = sacct_rows(ids)
    if args.json:
        job_rows = {}
        for row in rows:
            jid = row[0]
            if "." not in jid:
                job_rows[jid] = row
        out = []
        for row in rows:
            if not row[0].endswith(".0"):
                continue
            base = row[0][:-2]
            out.append(build_report(job_rows.get(base, row), row,
                                    cpus_per_node=args.cpus_per_node,
                                    threads_per_core=args.threads_per_core,
                                    machine=args.machine, dataset=args.dataset,
                                    config=args.config, launcher=args.launcher,
                                    exclusive=True if args.exclusive else None))
        print(json.dumps(out, indent=2))
        return 0

    print("%-12s %-10s %5s %6s %9s %9s %9s %7s %9s %9s %10s %10s %10s"
          % ("job", "state", "nodes", "cpus", "elapsed_s", "cpu_s", "ave_cpu_s", "cpu_eff",
             "maxRSS", "avgRSS", "maxVMSize", "avgVMSize", "energy_J"))
    for row in rows:
        if not row[0].endswith(".0"):
            continue  # the pipeline step, not .batch/.extern
        m = metrics(row, args.cpus_per_node)
        print("%-12s %-10s %5d %6d %9.0f %9.0f %9.0f %6.1f%% %8.2fG %8.2fG %9.2fG %9.2fG %10d"
              % (m["job"], m["state"], m["nodes"], m["used_cpus"], m["elapsed_s"], m["cpu_s"],
                 m["ave_cpu_s"], 100 * m["cpu_eff"], m["maxrss_GiB"], m["avgrss_GiB"],
                 m["maxvmsize_GiB"], m["avgvmsize_GiB"], m["energy_J"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
