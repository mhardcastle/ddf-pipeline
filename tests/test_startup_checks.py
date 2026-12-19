"""Unit tests for the startup MS-list validation."""
from utils.startup_checks import check_mslist_ranks, mslist_config_message


def _write(tmp_path, name, lines):
    path = tmp_path / name
    path.write_text("\n".join(lines) + ("\n" if lines else ""))
    return str(path)


def test_every_rank_has_an_ms(tmp_path):
    mslist = _write(tmp_path, "mslist.txt", ["a.ms", "b.ms"])
    full = _write(tmp_path, "full.txt", ["a.ms", "b.ms"])
    assert check_mslist_ranks(mslist, full, 2) == []


def test_fewer_ms_than_ranks_is_an_error(tmp_path):
    mslist = _write(tmp_path, "mslist.txt", ["a.ms"])
    full = _write(tmp_path, "full.txt", ["a.ms", "b.ms", "c.ms"])
    errors = check_mslist_ranks(mslist, full, 2)
    assert errors == ["mslist '{}' has 1 MS for 2 MPI ranks".format(mslist)]


def test_24_ranks_for_12_ms_is_rejected(tmp_path):
    mslist = _write(tmp_path, "mslist.txt", [f"{i}.ms" for i in range(12)])
    full = _write(tmp_path, "full.txt", [f"{i}.ms" for i in range(12)])
    errors = check_mslist_ranks(mslist, full, 24)
    assert len(errors) == 2
    assert all("12 MS for 24 MPI ranks" in error for error in errors)


def test_none_lists_are_ignored(tmp_path):
    mslist = _write(tmp_path, "mslist.txt", ["a.ms", "b.ms"])
    assert check_mslist_ranks(mslist, None, 2) == []


def test_blank_entries_are_rejected(tmp_path):
    mslist = _write(tmp_path, "mslist.txt", ["a.ms", "", "b.ms"])
    errors = check_mslist_ranks(mslist, None, 2)
    assert errors == [
        "mslist '{}' has blank MS entries at line(s) 2".format(mslist)
    ]


def test_missing_file_is_reported(tmp_path):
    missing = str(tmp_path / "missing.txt")
    errors = check_mslist_ranks(missing, None, 1)
    assert errors == ["mslist '{}' not found".format(missing)]


def test_colon_syntax_counts_one_ms_per_line(tmp_path):
    mslist = _write(tmp_path, "mslist.txt", ["nodeA@0:a.ms", "nodeB@0:b.ms"])
    assert check_mslist_ranks(mslist, None, 2) == []


def test_message_mentions_deadlock_and_remedies(tmp_path):
    mslist = _write(tmp_path, "mslist.txt", ["a.ms"])
    errors = check_mslist_ranks(mslist, mslist, 2)
    message = mslist_config_message(errors)
    assert message.startswith("Configuration error:")
    assert "deadlock" in message
    assert "--nodes/--ntasks-per-node" in message
