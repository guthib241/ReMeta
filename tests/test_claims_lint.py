"""The claims lint must match whole numbers, not fragments of other numbers.

An earlier version matched substrings, so a README number such as 0.2 counted
as accounted for because CLAIMS.md happened to list 0.22.
"""

from __future__ import annotations

import importlib.util
import unittest

from tests.helpers import REPO_ROOT

_SPEC = importlib.util.spec_from_file_location("claims_lint", REPO_ROOT / "scripts" / "claims_lint.py")
claims_lint = importlib.util.module_from_spec(_SPEC)
assert _SPEC.loader is not None
_SPEC.loader.exec_module(claims_lint)


class TestAccounted(unittest.TestCase):
    def test_a_longer_number_does_not_account_for_a_shorter_one(self):
        self.assertFalse(claims_lint.accounted("0.2", "| 0.22 | a bound |"))
        self.assertFalse(claims_lint.accounted("2.2", "| 12.25 | something |"))
        self.assertFalse(claims_lint.accounted("16.0%", "| 116.0% | something |"))

    def test_the_number_itself_is_accounted_for(self):
        self.assertTrue(claims_lint.accounted("0.2", "| 0.2 | version |"))
        self.assertTrue(claims_lint.accounted("0.2", "from the version string `0.2.0`"))
        self.assertTrue(claims_lint.accounted("92.1%", "| 92.1% | I-squared |"))
        self.assertTrue(claims_lint.accounted("0.82", "| 0.82, 0.71 | estimates |"))

    def test_the_repository_passes(self):
        self.assertEqual(claims_lint.main([]), 0)


if __name__ == "__main__":
    unittest.main()
