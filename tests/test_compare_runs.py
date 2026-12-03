"""Unit tests for the run-directory manifest comparison."""
from scripts.compare_runs import compare, excluded, load, manifest


def _write(tmp_path, name, entries):
    """entries: list of (relative path, digest)."""
    p = tmp_path / name
    p.write_text("\n".join(f"{d}  {f}" for f, d in entries) + "\n")
    return str(p)


def test_only_lists_are_printed_before_the_changed_list(tmp_path, capsys):
    a = _write(tmp_path, "a", [("x", "1"), ("only_a", "1")])
    b = _write(tmp_path, "b", [("x", "2"), ("only_b", "1")])
    compare(a, b)
    out = capsys.readouterr().out
    assert out.index("ONLY_A:") < out.index("ONLY_B:") < out.index("CHANGED:")
    assert "  only_b" in out.split("ONLY_B:")[1].split("CHANGED:")[0]


def test_exclude_globs_match_relative_paths():
    patterns = ["DDF_monitor*", "logs/*", "*.log", "local_*mslist.txt"]
    assert excluded("DDF_monitor.c1_0_0.csv", patterns)
    assert excluded("logs/DDF-x.log", patterns)
    assert excluded("run.log", patterns)
    assert excluded("local_c1@0_mslist.txt", patterns)
    assert not excluded("image_full.fits", patterns)


def test_manifest_then_load_roundtrip(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    (run / "a.txt").write_text("one")
    (run / "b.txt").write_text("two")
    out = tmp_path / "m.txt"
    manifest(str(run), str(out), [])
    table = load(str(out))
    assert set(table) == {"a.txt", "b.txt"}
