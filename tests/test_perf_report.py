"""Unit tests for the SLURM perf-report parsers (no sacct needed)."""
from scripts.perf_report import build_report, hms_to_s, metrics, size_to_bytes


def test_hms_to_s():
    assert hms_to_s("00:14:13") == 853
    assert hms_to_s("03:43:54") == 3 * 3600 + 43 * 60 + 54
    assert hms_to_s("1-02:03:04") == 86400 + 2 * 3600 + 3 * 60 + 4
    assert hms_to_s("") == 0
    assert hms_to_s("Unknown") == 0


def test_size_to_bytes():
    assert size_to_bytes("1024K") == 1024 * 1024
    assert size_to_bytes("512M") == 512 * 1024 ** 2
    assert size_to_bytes("1.5G") == int(1.5 * 1024 ** 3)
    assert size_to_bytes("0") == 0
    assert size_to_bytes("") == 0


def test_metrics_uses_physical_cpus():
    # sacct reports 960 AllocCPUS on Jean Zay (80/node bug); the node has 40.
    row = ["1.0", "COMPLETED", "00:10:00", "02:00:00", "01:00:00", "960", "12",
           "1G", "1G", "2G", "2G", "1000"]
    m = metrics(row, cpus_per_node=40)
    assert m["used_cpus"] == 480
    assert m["cpu_eff"] == 7200 / (600 * 480)


def _job_row():
    return ["6300245", "COMPLETED", "07:38:36", "", "", "2304", "6", "", "", "", "",
            "66902190", "0:0", "genoa", "17:00:00", "", "NODE", "2026-12-18T10:00:00"]


def _step_row():
    return ["6300245.0", "COMPLETED", "07:38:30", "78-01:14:39", "22:35:26", "2304", "6",
            "219310241K", "207862057642", "", "", "66891320", "0:0", "", "", "6", "",
            "2026-12-18T10:00:06"]


def test_build_report_matches_the_6node_lotss_run():
    r = build_report(_job_row(), _step_row(), cpus_per_node=192,
                     machine="Adastra", dataset="LoTSS big",
                     config="examples/lotss_mpi-no_low.cfg",
                     launcher="slurm/adastra.slurm")
    assert r["jobid"] == "6300245"
    assert r["state"] == "COMPLETED"
    assert r["exit_code"] == "0:0"
    assert r["partition"] == "genoa"
    assert r["date"] == "2026-12-18"
    assert r["nodes"] == 6
    assert r["ntasks_per_node"] == 1
    assert r["cpus_per_task"] == 192
    assert r["exclusive"] is True
    assert r["time_limit"] == "17:00:00"
    assert r["elapsed_s"] == 27516
    assert abs(r["maxrss_gib"] - 209.15) < 0.01
    assert abs(r["averss_gib"] - 193.59) < 0.01
    assert r["total_cpu_s"] == 6743679
    assert r["cpu_capacity_threads"] == 1152
    assert abs(r["cpu_cores_avg"] - 245.08) < 0.01
    assert abs(r["cpu_efficiency_pct"] - 21.27) < 0.01
    assert r["energy_j"] == 66902190


def test_build_report_exclusive_override_when_field_missing():
    job = list(_job_row())
    job[16] = ""
    r = build_report(job, _step_row(), cpus_per_node=40, exclusive=True)
    assert r["exclusive"] is True


def test_build_report_two_ranks_per_node():
    step = list(_step_row())
    step[0] = "6323454.0"
    step[15] = "12"
    job = list(_job_row())
    job[0] = "6323454"
    job[14] = "01:00:00"
    r = build_report(job, step, cpus_per_node=192)
    assert r["ntasks_per_node"] == 2
    assert r["cpus_per_task"] == 96
    assert r["cpu_capacity_threads"] == 1152
