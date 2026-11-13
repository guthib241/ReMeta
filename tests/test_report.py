"""The self-contained HTML report: `remeta check FILE --html report.html`.

One file, no network: inline styles, an inline SVG forest plot per analysis
(retracted studies marked in text as well as colour, a diamond before and
after removal), the gate, the verdict, and a table view of every number.
"""

from __future__ import annotations

import dataclasses
import re
import tempfile
import unittest
from pathlib import Path

from remeta import MetaAnalysis, Study, analyse, load
from remeta.report import AxisScale, render_html
from tests.helpers import DATA_DIR, EXAMPLES_DIR, run_cli

SIG_LOSS = EXAMPLES_DIR / "example-significance-loss.json"
UNVERIFIED = EXAMPLES_DIR / "example-unverified.json"
BCG = DATA_DIR / "bcg_colditz_1994.json"


def report_for(*paths: Path) -> str:
    pairs = []
    for path in paths:
        for ma in load(path):
            pairs.append((ma, analyse(ma)))
    return render_html(pairs)


class TestDocument(unittest.TestCase):
    def test_a_complete_self_contained_document(self):
        page = report_for(SIG_LOSS)
        self.assertTrue(page.lower().startswith("<!doctype html>"))
        self.assertIn("<title>", page)
        self.assertIn("<style>", page)
        self.assertIn('<meta name="viewport"', page)
        # Nothing is fetched: no external scripts, stylesheets, images or fonts.
        self.assertNotRegex(page, r"<script[^>]+src=")
        self.assertNotRegex(page, r"<link[^>]+href=")
        self.assertNotRegex(page, r"""(src|href)=["']https?://""")
        self.assertNotIn("@import", page)

    def test_light_and_dark_themes(self):
        page = report_for(SIG_LOSS)
        self.assertIn("prefers-color-scheme: dark", page)
        self.assertIn('data-theme="dark"', page)

    def test_rendering_is_deterministic(self):
        self.assertEqual(report_for(SIG_LOSS), report_for(SIG_LOSS))

    def test_several_analyses_in_one_report(self):
        page = report_for(SIG_LOSS, BCG)
        self.assertEqual(page.count('class="analysis"'), 2)
        self.assertIn("example-significance-loss", page)
        self.assertIn("bcg-colditz-1994", page)


class TestForestPlot(unittest.TestCase):
    def test_one_row_per_study_and_a_diamond_before_and_after(self):
        page = report_for(SIG_LOSS)
        self.assertEqual(page.count('class="study-row'), 4)
        self.assertEqual(page.count('class="pooled-row'), 2)
        self.assertIn("All studies, as analysed", page)
        self.assertIn("Without retracted studies", page)

    def test_retracted_studies_are_marked_in_words_not_only_colour(self):
        page = report_for(SIG_LOSS)
        rows = re.findall(r'<g class="study-row[^"]*"[^>]*aria-label="([^"]*)"', page)
        self.assertEqual(len(rows), 4)
        retracted = [label for label in rows if "retracted" in label]
        self.assertEqual(len(retracted), 1)
        self.assertIn("Fabricated 2015", retracted[0])

    def test_the_legend_names_every_mark(self):
        page = report_for(SIG_LOSS)
        for text in ("Retained study", "Retracted study", "Pooled, as analysed",
                     "Pooled, without retracted studies"):
            self.assertIn(text, page)

    def test_the_legend_names_only_marks_that_appear(self):
        page = report_for(BCG)
        legend = page[page.index('<ul class="legend">'):page.index("</ul>", page.index('<ul class="legend">'))]
        self.assertIn("Retained study", legend)
        self.assertNotIn("Retracted study", legend)
        self.assertNotIn("without retracted studies", legend)

    def test_rows_are_keyboard_focusable_for_the_tooltip(self):
        page = report_for(SIG_LOSS)
        self.assertEqual(len(re.findall(r'<g class="study-row[^"]*"[^>]*tabindex="0"', page)), 4)

    def test_an_interval_beyond_the_axis_is_clipped_with_an_arrow(self):
        studies = [Study(id="tiny", events_treat=1, total_treat=8, events_control=3, total_control=8),
                   Study(id="big-a", events_treat=40, total_treat=400, events_control=60, total_control=400),
                   Study(id="big-b", events_treat=45, total_treat=420, events_control=58, total_control=410)]
        ma = MetaAnalysis(id="clip", measure="OR", studies=studies)
        page = render_html([(ma, analyse(ma))])
        self.assertIn('class="clip-arrow', page)


class TestAxis(unittest.TestCase):
    def test_ratio_measures_use_a_log_scale_centred_on_one(self):
        scale = AxisScale.for_values([0.5, 2.0, 1.0], log=True, width=400)
        left = scale.x(1.0) - scale.x(0.5)
        right = scale.x(2.0) - scale.x(1.0)
        self.assertAlmostEqual(left, right, places=9)
        self.assertIn(1.0, scale.ticks)

    def test_difference_measures_use_a_linear_scale_with_zero(self):
        scale = AxisScale.for_values([-1.2, 0.4], log=False, width=400)
        self.assertAlmostEqual(scale.x(0.0) - scale.x(-1.0), scale.x(1.0) - scale.x(0.0), places=9)
        self.assertIn(0.0, scale.ticks)

    def test_a_moderate_log_axis_gets_five_ticks(self):
        """Up to about 2.4 either side of 1: 0.5, 0.8, 1, 1.25, 2."""
        scale = AxisScale.for_values([0.45, 2.2], log=True, width=400)
        self.assertEqual([round(t, 3) for t in scale.ticks], [0.5, 0.8, 1.0, 1.25, 2.0])

    def test_ticks_lie_inside_the_axis(self):
        for values, log in (([0.03, 40.0], True), ([0.8, 1.3], True), ([-250, 12], False),
                            ([0.001, 0.004], False)):
            with self.subTest(values=values):
                scale = AxisScale.for_values(values, log=log, width=400)
                self.assertGreaterEqual(len(scale.ticks), 3)
                for tick in scale.ticks:
                    self.assertGreaterEqual(scale.x(tick), -1e-9)
                    self.assertLessEqual(scale.x(tick), 400 + 1e-9)


class TestContent(unittest.TestCase):
    def test_the_verdict_gate_and_notes_are_stated(self):
        page = report_for(SIG_LOSS)
        self.assertIn("SIGNIFICANCE CHANGED", page)
        self.assertIn("REPRODUCED", page)
        self.assertIn("significance changed", page)  # VITALITY criteria
        self.assertIn("human review recommended", page)

    def test_the_table_view_carries_every_study_number(self):
        page = report_for(SIG_LOSS)
        table = page[page.index("<table"):]
        for text in ("Fabricated 2015", "Genuine A 2016", "Genuine B 2018", "Genuine C 2020",
                     "0.55", "0.82", "32.3%"):
            self.assertIn(text, table)

    def test_a_failed_gate_shows_no_verdict_and_both_results(self):
        page = report_for(UNVERIFIED)
        self.assertIn("No verdict", page)
        self.assertIn("As published", page)
        self.assertNotIn("Without retracted studies", page)

    def test_a_simulated_removal_is_bannered(self):
        ma = dataclasses.replace(load(SIG_LOSS)[0], simulated_removal=True)
        page = render_html([(ma, analyse(ma))])
        self.assertIn("SIMULATED REMOVAL", page)

    def test_untrusted_text_is_escaped(self):
        hostile = '<script>alert("x")</script>'
        studies = [Study(id=hostile, yi=-0.3, vi=0.04, retracted=True,
                         retraction_reason='"><img src=x onerror=alert(1)>'),
                   Study(id="b", yi=-0.1, vi=0.05), Study(id="c", yi=-0.2, vi=0.03)]
        ma = MetaAnalysis(id="x<y", measure="MD", studies=studies, title="A & B <i>")
        page = render_html([(ma, analyse(ma))])
        self.assertNotIn(hostile, page)
        self.assertNotIn("<img src=x", page)
        self.assertNotIn("<i>", page)
        self.assertIn("&lt;script&gt;", page)


class TestCommandLine(unittest.TestCase):
    def test_check_writes_the_report_and_keeps_its_exit_code(self):
        target = Path(tempfile.mkdtemp()) / "report.html"
        code, _, err = run_cli("check", str(SIG_LOSS), "--html", str(target), "--no-color")
        self.assertEqual(code, 1)
        self.assertIn("wrote", err)
        self.assertTrue(target.read_text(encoding="utf-8").startswith("<!doctype html>"))

    def test_the_report_must_be_an_html_file(self):
        target = Path(tempfile.mkdtemp()) / "report.json"
        code, _, err = run_cli("check", str(SIG_LOSS), "--html", str(target))
        self.assertEqual(code, 2)
        self.assertIn(".html", err)

    def test_the_report_never_overwrites_an_input(self):
        """Even an input that happens to be named .html."""
        source = Path(tempfile.mkdtemp()) / "analysis.html"
        original = SIG_LOSS.read_text(encoding="utf-8")
        source.write_text(original, encoding="utf-8")
        code, _, err = run_cli("check", str(source), "--html", str(source))
        self.assertEqual(code, 2)
        self.assertIn("input", err)
        self.assertEqual(source.read_text(encoding="utf-8"), original)


if __name__ == "__main__":
    unittest.main()
