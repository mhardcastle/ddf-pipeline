"""Documentation consistency checks for the local ddf-pipeline docs."""
from pathlib import Path

from scripts.check_docs import check_forbidden, check_option_tables

ROOT = Path(__file__).resolve().parent.parent


def test_ddf_pipeline_docs_match_parser_and_have_no_oskar():
    assert check_option_tables(ROOT) == []
    assert check_forbidden(ROOT) == []
