"""Shared helpers for the test modules.

Not a test module itself: unittest discovery only collects files named
test*.py.
"""

from __future__ import annotations

import io
import json
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from remeta.cli import main

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"
EXAMPLES_DIR = DATA_DIR / "examples"
FIXTURES = REPO_ROOT / "tests" / "fixtures" / "reference_values.json"


def reference() -> dict:
    """Frozen values from scripts/make_reference_fixtures.py.

    Computed with numpy, scipy and statsmodels, so every comparison against
    them is against an independent implementation, never ReMeta itself.
    """
    return json.loads(FIXTURES.read_text(encoding="utf-8"))


def run_cli(*argv: str) -> tuple[int, str, str]:
    """Invoke the CLI in-process and capture its exit code and output."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = main(list(argv))
    return code, out.getvalue(), err.getvalue()
