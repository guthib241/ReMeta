"""CSV input and the starter template.

Extraction usually happens in a spreadsheet, so a meta-analysis can be a CSV
file: settings on lines of the form `# key: value`, then a header row of
study fields and one row per study. `##` starts a free-text comment.
"""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from remeta import load, pool_meta
from remeta.model import DataError
from tests.helpers import DATA_DIR, run_cli


def write(text: str, suffix: str = ".csv", encoding: str = "utf-8") -> Path:
    path = Path(tempfile.mkdtemp()) / f"input{suffix}"
    path.write_text(text, encoding=encoding)
    return path


def bcg_as_csv() -> str:
    data = json.loads((DATA_DIR / "bcg_colditz_1994.json").read_text(encoding="utf-8"))
    lines = [
        "## The BCG trials, as a spreadsheet would hold them.",
        f"# id: {data['id']}",
        f"# measure: {data['measure']}",
        f"# model: {data['model']}",
        f"# reported_estimate: {data['reported_estimate']}",
        f"# reported_ci_low: {data['reported_ci_low']}",
        f"# reported_ci_high: {data['reported_ci_high']}",
        "id,events_treat,total_treat,events_control,total_control,year",
    ]
    for s in data["studies"]:
        name = f'"{s["id"]}"' if "," in s["id"] else s["id"]
        lines.append(f"{name},{s['events_treat']},{s['total_treat']},"
                     f"{s['events_control']},{s['total_control']},{s['year']}")
    return "\n".join(lines) + "\n"


class TestLoadingCsv(unittest.TestCase):
    def test_a_csv_file_gives_the_same_analysis_as_its_json(self):
        from_csv = load(write(bcg_as_csv()))[0]
        from_json = load(DATA_DIR / "bcg_colditz_1994.json")[0]
        self.assertEqual(from_csv.id, from_json.id)
        self.assertEqual(len(from_csv.studies), len(from_json.studies))
        self.assertEqual(pool_meta(from_csv).estimate, pool_meta(from_json).estimate)
        self.assertEqual(from_csv.reported_ci_high, from_json.reported_ci_high)

    def test_settings_take_their_types(self):
        text = (
            "# id: typed\n# measure: OR\n# model: fixed\n# pooling: MH\n"
            "# include_double_zero: yes\n# simulated_removal: true\n"
            "# reported_estimate: 0.62\n"
            "id,events_treat,total_treat,events_control,total_control\n"
            "a,4,50,9,50\nb,6,60,12,60\n"
        )
        ma = load(write(text))[0]
        self.assertEqual((ma.model, ma.pooling), ("fixed", "MH"))
        self.assertIs(ma.include_double_zero, True)
        self.assertIs(ma.simulated_removal, True)
        self.assertEqual(ma.reported_estimate, 0.62)

    def test_empty_cells_are_left_out_so_rows_can_mix_input_kinds(self):
        text = (
            "# id: mixed\n# measure: RR\n"
            "id,events_treat,total_treat,events_control,total_control,estimate,ci_low,ci_high,retracted\n"
            "counts,10,100,20,100,,,,\n"
            "interval,,,,,0.74,0.56,0.96,yes\n"
        )
        ma = load(write(text))[0]
        self.assertTrue(ma.studies[0].has_table)
        self.assertTrue(ma.studies[1].has_interval)
        self.assertTrue(ma.studies[1].retracted)
        self.assertFalse(ma.studies[0].retracted)

    def test_true_and_false_in_the_spellings_spreadsheets_use(self):
        header = "# id: b\n# measure: MD\nid,yi,vi,retracted\n"
        for cell, expected in (("true", True), ("TRUE", True), ("Yes", True), ("1", True),
                               ("false", False), ("no", False), ("0", False), ("", False)):
            with self.subTest(cell=cell):
                ma = load(write(header + f"a,0.1,0.02,{cell}\nb,0.2,0.03,\n"))[0]
                self.assertIs(ma.studies[0].retracted, expected)

    def test_quoted_cells_with_commas(self):
        text = '# id: q\n# measure: MD\nid,yi,vi,retraction_reason,retracted\n' \
               '"Smith, 2011",0.1,0.02,"Data fabrication, misconduct",true\nb,0.2,0.03,,\n'
        ma = load(write(text))[0]
        self.assertEqual(ma.studies[0].id, "Smith, 2011")
        self.assertEqual(ma.studies[0].retraction_reason, "Data fabrication, misconduct")

    def test_a_byte_order_mark_from_excel_is_ignored(self):
        path = write(bcg_as_csv(), encoding="utf-8-sig")
        self.assertEqual(load(path)[0].id, "bcg-colditz-1994")

    def test_tab_separated_files(self):
        text = "# id: t\n# measure: MD\nid\tyi\tvi\na\t0.1\t0.02\nb\t0.2\t0.03\n"
        self.assertEqual(len(load(write(text, suffix=".tsv"))[0].studies), 2)

    def test_the_command_line_reads_csv(self):
        code, out, _ = run_cli("check", str(write(bcg_as_csv())), "--no-color")
        self.assertEqual(code, 0)
        self.assertIn("REPRODUCED", out)


class TestCsvErrors(unittest.TestCase):
    def test_an_unknown_column_is_refused(self):
        text = "# id: u\n# measure: MD\nid,yi,vi,retractd\na,0.1,0.02,true\nb,0.2,0.03,\n"
        with self.assertRaises(DataError) as ctx:
            load(write(text))
        self.assertIn("retractd", str(ctx.exception))

    def test_an_unknown_setting_is_refused_with_the_escape_hatch(self):
        text = "# id: s\n# measure: MD\n# reportd_estimate: 0.5\nid,yi,vi\na,0.1,0.02\nb,0.2,0.03\n"
        with self.assertRaises(DataError) as ctx:
            load(write(text))
        message = str(ctx.exception)
        self.assertIn("reportd_estimate", message)
        self.assertIn("##", message)

    def test_free_text_comments_are_ignored(self):
        text = ("## Extracted by A.B. from Figure 2: values as printed.\n"
                "# Extracted from the forest plot, not the text\n"
                "# id: c\n# measure: MD\nid,yi,vi\na,0.1,0.02\nb,0.2,0.03\n")
        self.assertEqual(load(write(text))[0].id, "c")

    def test_a_non_number_names_its_line_and_column(self):
        text = "# id: n\n# measure: MD\nid,yi,vi\na,0.1,0.02\nb,abc,0.03\n"
        with self.assertRaises(DataError) as ctx:
            load(write(text))
        message = str(ctx.exception)
        self.assertIn("line 5", message)
        self.assertIn("yi", message)

    def test_a_decimal_comma_gets_a_hint(self):
        text = "# id: d\n# measure: MD\nid;yi;vi\na;0,1;0,02\nb;0,2;0,03\n"
        with self.assertRaises(DataError) as ctx:
            load(write(text))
        self.assertIn("decimal point", str(ctx.exception))

    def test_a_row_with_the_wrong_number_of_cells(self):
        text = "# id: w\n# measure: MD\nid,yi,vi\na,0.1,0.02,extra\nb,0.2,0.03\n"
        with self.assertRaises(DataError) as ctx:
            load(write(text))
        self.assertIn("line 4", str(ctx.exception))

    def test_no_studies(self):
        with self.assertRaises(DataError):
            load(write("# id: e\n# measure: MD\n"))

    def test_missing_id_setting(self):
        with self.assertRaises(DataError) as ctx:
            load(write("# measure: MD\nid,yi,vi\na,0.1,0.02\nb,0.2,0.03\n"))
        self.assertIn("id", str(ctx.exception))


class TestTemplate(unittest.TestCase):
    def _saved(self, *args: str) -> Path:
        code, out, err = run_cli("template", *args)
        self.assertEqual(code, 0, err)
        suffix = ".csv" if "--csv" in args else ".json"
        return write(out, suffix=suffix)

    def test_every_template_loads_and_runs(self):
        """Every measure with every kind of input it can take, in both formats."""
        from remeta.model import MEASURES
        from remeta.template import INPUT_KINDS, make_template
        valid = 0
        for measure in sorted(MEASURES):
            for kind in INPUT_KINDS:
                try:
                    make_template(measure, kind)
                except DataError:
                    continue
                valid += 1
                for fmt in ((), ("--csv",)):
                    with self.subTest(measure=measure, kind=kind, format=fmt):
                        path = self._saved("--measure", measure, "--input", kind, *fmt)
                        ma = load(path)[0]
                        self.assertEqual(ma.measure, measure)
                        self.assertGreaterEqual(len(ma.studies), 2)
                        code, out, err = run_cli("check", str(path), "--json")
                        self.assertIn(code, (0, 1), err)
                        result = json.loads(out)["results"][0]
                        self.assertEqual(result["original"]["warnings"], {})
        # counts: RR, OR, RD, IRR; interval and effect: all seven; means: MD, SMD.
        self.assertEqual(valid, 4 + 7 + 7 + 2)

    def test_the_default_input_follows_the_measure(self):
        for measure, field in (("RR", "events_treat"), ("SMD", "mean_treat"),
                               ("HR", "estimate"), ("MD", "mean_treat")):
            with self.subTest(measure=measure):
                ma = load(self._saved("--measure", measure, "--csv"))[0]
                self.assertEqual(ma.measure, measure)
                self.assertIsNotNone(getattr(ma.studies[0], field))

    def test_writes_to_a_file_when_asked_and_will_not_overwrite(self):
        target = Path(tempfile.mkdtemp()) / "start.csv"
        code, _, _ = run_cli("template", "--csv", "--output", str(target))
        self.assertEqual(code, 0)
        self.assertTrue(load(target))
        code, _, err = run_cli("template", "--csv", "--output", str(target))
        self.assertEqual(code, 2)
        self.assertIn("exists", err)

    def test_a_measure_that_cannot_use_the_input_is_refused(self):
        code, _, err = run_cli("template", "--measure", "HR", "--input", "counts")
        self.assertEqual(code, 2)
        self.assertIn("HR", err)


if __name__ == "__main__":
    unittest.main()
