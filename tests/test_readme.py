"""Every command output the README shows is checked against the real thing.

A ```text block preceded by an HTML comment of the form

    <!-- output: check data/examples/example-unverified.json -->

must appear, line for line and in order, in the live output of
`remeta <those arguments> --no-color` (`--no-color` is not added for
`template`, which prints no colour). Blocks may be excerpts, so a block can
leave out the version banner and stay valid across releases. The comment is
invisible on GitHub. (The headline block at the top of the README is checked
in full by TestCli.test_readme_headline_block_matches_real_output.)
"""

from __future__ import annotations

import re
import shlex
import unittest

from tests.helpers import REPO_ROOT, run_cli

MARKED_BLOCK = re.compile(r"<!-- output: (.+?) -->\n```text\n(.*?)```", re.S)


def contains_run(haystack: list[str], needle: list[str]) -> bool:
    """Whether `needle` occurs in `haystack` as one contiguous run of lines."""
    width = len(needle)
    return any(haystack[i:i + width] == needle for i in range(len(haystack) - width + 1))


class TestReadmeOutputBlocks(unittest.TestCase):
    def test_marked_blocks_match_live_output(self):
        readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
        blocks = MARKED_BLOCK.findall(readme)
        self.assertGreaterEqual(len(blocks), 2, "expected marked output blocks in the README")
        for args, block in blocks:
            with self.subTest(command=args):
                argv = shlex.split(args)
                if argv[0] != "template":  # the only command without colour
                    argv.append("--no-color")
                _, out, _ = run_cli(*argv)
                want = [line.rstrip() for line in block.strip("\n").splitlines()]
                got = [line.rstrip() for line in out.splitlines()]
                self.assertTrue(
                    contains_run(got, want),
                    f"README block for `remeta {args}` no longer matches its live "
                    f"output. Re-capture it.\n--- live output ---\n{out}",
                )


if __name__ == "__main__":
    unittest.main()
