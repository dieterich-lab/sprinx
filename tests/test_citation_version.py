"""test_citation_version.py - check CITATION.cff against sprinx.__version__

input:   CITATION.cff at the repository root
output:  pytest results
usage:   pixi run test tests/test_citation_version.py
env:     none
"""
import re
from pathlib import Path

import sprinx

CFF = Path(__file__).resolve().parent.parent / "CITATION.cff"


def test_citation_version_matches_package():
    # anchored at column 0: reference entries carry indented volume lines
    m = re.search(r"^version: (\S+)$", CFF.read_text(), re.MULTILINE)
    assert m and m[1] == sprinx.__version__
