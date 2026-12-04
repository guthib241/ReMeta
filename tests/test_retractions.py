"""`remeta retractions`: find retracted studies from their DOIs, via Crossref.

Crossref's metadata records retraction notices against the retracted work as
`updated-by` entries, from publishers and from the Retraction Watch database.
These tests use trimmed real responses saved in tests/fixtures/crossref and
never touch the network.
"""

from __future__ import annotations

import io
import json
import tempfile
import unittest
import urllib.error
from pathlib import Path
from unittest import mock

from remeta import MetaAnalysis, Study, load
from remeta.retractions import (
    CrossrefClient,
    LookupStatus,
    RetractionLookupError,
    check_analysis,
    mark_retractions,
    normalize_doi,
)
from tests.helpers import REPO_ROOT, run_cli

FIXTURES = REPO_ROOT / "tests" / "fixtures" / "crossref"
WAKEFIELD = "10.1016/S0140-6736(97)11096-0"
SURGISPHERE = "10.1016/S0140-6736(20)31180-6"
VITALITY = "10.1136/bmj-2024-082068"
UNKNOWN = "10.9999/no-such-doi-remeta"

RESPONSES = {
    WAKEFIELD.lower(): "wakefield-1998.json",
    SURGISPHERE.lower(): "surgisphere-2020.json",
    VITALITY.lower(): "vitality-2025.json",
}


def fake_fetch(doi: str):
    """Stand-in for Crossref: the saved response, or None for an unknown DOI."""
    name = RESPONSES.get(doi.lower())
    if name is None:
        return None
    return json.loads((FIXTURES / name).read_text(encoding="utf-8"))


def failing_fetch(doi: str):
    raise RetractionLookupError("Crossref did not answer")


def analysis(**marks) -> MetaAnalysis:
    studies = [
        Study(id="Wakefield 1998", yi=-0.3, vi=0.04, doi=WAKEFIELD,
              retracted=marks.get("wakefield", False)),
        Study(id="Surgisphere 2020", yi=-0.2, vi=0.05, doi=f"https://doi.org/{SURGISPHERE}"),
        Study(id="VITALITY 2025", yi=-0.1, vi=0.03, doi=f"doi:{VITALITY}",
              retracted=marks.get("vitality", False)),
        Study(id="No DOI 2019", yi=0.1, vi=0.06),
    ]
    return MetaAnalysis(id="m", measure="RR", studies=studies)


class TestDoiNormalisation(unittest.TestCase):
    def test_common_forms(self):
        for text in (WAKEFIELD, f"doi:{WAKEFIELD}", f"https://doi.org/{WAKEFIELD}",
                     f" http://dx.doi.org/{WAKEFIELD} ", f"DOI: {WAKEFIELD}"):
            with self.subTest(text=text):
                self.assertEqual(normalize_doi(text), WAKEFIELD.lower())

    def test_something_that_is_not_a_doi(self):
        for text in ("", "   ", "PMID 12345", "not a doi"):
            with self.subTest(text=text):
                self.assertIsNone(normalize_doi(text))


class TestLookups(unittest.TestCase):
    def setUp(self):
        self.lookups = {r.study_id: r for r in check_analysis(analysis(), fetch=fake_fetch)}

    def test_a_retraction_is_found_with_its_notice(self):
        result = self.lookups["Wakefield 1998"]
        self.assertIs(result.status, LookupStatus.RETRACTED)
        retraction = [n for n in result.notices if n.type == "retraction"][0]
        self.assertEqual(retraction.doi, "10.1016/s0140-6736(10)60175-4")
        self.assertEqual(retraction.date, "2010-02-06")
        self.assertEqual(retraction.source, "retraction-watch")

    def test_a_correction_alone_is_not_a_retraction(self):
        self.assertIs(self.lookups["VITALITY 2025"].status, LookupStatus.CLEAR)
        result = self.lookups["Surgisphere 2020"]
        self.assertIs(result.status, LookupStatus.RETRACTED)
        types = {n.type for n in result.notices}
        self.assertIn("expression_of_concern", types)
        self.assertIn("correction", types)

    def test_doi_forms_are_normalised_before_lookup(self):
        self.assertEqual(self.lookups["Surgisphere 2020"].doi, SURGISPHERE.lower())
        self.assertEqual(self.lookups["VITALITY 2025"].doi, VITALITY.lower())

    def test_a_study_without_a_doi_cannot_be_checked(self):
        self.assertIs(self.lookups["No DOI 2019"].status, LookupStatus.NO_DOI)

    def test_an_unknown_doi(self):
        ma = MetaAnalysis(id="u", measure="MD", studies=[
            Study(id="a", yi=0.1, vi=0.02, doi=UNKNOWN), Study(id="b", yi=0.2, vi=0.03)])
        result = check_analysis(ma, fetch=fake_fetch)[0]
        self.assertIs(result.status, LookupStatus.NOT_FOUND)

    def test_a_failed_lookup_is_recorded_not_fatal(self):
        results = check_analysis(analysis(), fetch=failing_fetch)
        self.assertEqual({r.status for r in results}, {LookupStatus.FAILED, LookupStatus.NO_DOI})
        self.assertIn("did not answer", results[0].error)

    def test_an_expression_of_concern_alone_is_flagged_but_not_a_retraction(self):
        payload = {"status": "ok", "message": {"DOI": "10.1/x", "updated-by": [
            {"DOI": "10.1/eoc", "type": "expression_of_concern", "label": "Expression of concern",
             "source": "publisher", "updated": {"date-parts": [[2021, 4, 1]]}}]}}
        ma = MetaAnalysis(id="c", measure="MD", studies=[
            Study(id="a", yi=0.1, vi=0.02, doi="10.1/x"), Study(id="b", yi=0.2, vi=0.03)])
        result = check_analysis(ma, fetch=lambda doi: payload)[0]
        self.assertIs(result.status, LookupStatus.CONCERN)
        self.assertFalse(result.retracted)


class TestMarking(unittest.TestCase):
    def test_marks_what_crossref_reports_and_says_where_it_came_from(self):
        ma = analysis()
        marked = mark_retractions(ma, check_analysis(ma, fetch=fake_fetch))
        by_id = {s.id: s for s in marked.studies}
        self.assertTrue(by_id["Wakefield 1998"].retracted)
        self.assertIn("10.1016/s0140-6736(10)60175-4", by_id["Wakefield 1998"].retraction_reason)
        self.assertIn("2010-02-06", by_id["Wakefield 1998"].retraction_reason)
        self.assertTrue(by_id["Surgisphere 2020"].retracted)
        self.assertFalse(by_id["VITALITY 2025"].retracted)
        self.assertFalse(by_id["No DOI 2019"].retracted)
        self.assertFalse(ma.studies[0].retracted, "the original analysis is left untouched")

    def test_never_unmarks_a_study_the_file_marks(self):
        ma = analysis(vitality=True)
        marked = mark_retractions(ma, check_analysis(ma, fetch=fake_fetch))
        self.assertTrue({s.id: s for s in marked.studies}["VITALITY 2025"].retracted)


class TestCrossrefClient(unittest.TestCase):
    """The HTTP side, with the network replaced."""

    def _response(self, body: bytes):
        handle = mock.MagicMock()
        handle.read.return_value = body
        handle.__enter__.return_value = handle
        return handle

    def test_asks_politely_and_never_sends_contact_details_unasked(self):
        seen = []

        def opener(request, timeout):
            seen.append(request)
            return self._response((FIXTURES / "vitality-2025.json").read_bytes())

        CrossrefClient(opener=opener, sleep=lambda s: None)(VITALITY)
        request = seen[0]
        self.assertIn("api.crossref.org/works/10.1136/bmj-2024-082068", request.full_url)
        self.assertNotIn("mailto", request.full_url)
        self.assertIn("ReMeta/", request.get_header("User-agent"))
        self.assertNotIn("@", request.get_header("User-agent"))

    def test_contact_details_only_when_given(self):
        seen = []

        def opener(request, timeout):
            seen.append(request)
            return self._response((FIXTURES / "vitality-2025.json").read_bytes())

        CrossrefClient(mailto="someone@example.org", opener=opener, sleep=lambda s: None)(VITALITY)
        self.assertIn("mailto=someone%40example.org", seen[0].full_url)

    def test_a_404_means_crossref_has_no_record(self):
        def opener(request, timeout):
            raise urllib.error.HTTPError(request.full_url, 404, "Not Found", {}, io.BytesIO(b""))

        self.assertIsNone(CrossrefClient(opener=opener, sleep=lambda s: None)(UNKNOWN))

    def test_rate_limiting_is_waited_out_then_given_up_on(self):
        calls, waits = [], []

        def opener(request, timeout):
            calls.append(1)
            if len(calls) < 3:
                raise urllib.error.HTTPError(request.full_url, 429, "Too Many Requests",
                                             {"Retry-After": "2"}, io.BytesIO(b""))
            return self._response((FIXTURES / "vitality-2025.json").read_bytes())

        client = CrossrefClient(opener=opener, sleep=waits.append)
        self.assertEqual(client(VITALITY)["message"]["DOI"], "10.1136/bmj-2024-082068")
        self.assertIn(2.0, waits)

        def always_busy(request, timeout):
            raise urllib.error.HTTPError(request.full_url, 429, "Too Many Requests", {}, io.BytesIO(b""))

        with self.assertRaises(RetractionLookupError):
            CrossrefClient(opener=always_busy, sleep=lambda s: None)(VITALITY)

    def test_no_network_is_a_lookup_error(self):
        def opener(request, timeout):
            raise urllib.error.URLError("no route to host")

        with self.assertRaises(RetractionLookupError):
            CrossrefClient(opener=opener, sleep=lambda s: None)(VITALITY)


class TestCommandLine(unittest.TestCase):
    def _file(self, ma_payload: dict) -> Path:
        path = Path(tempfile.mkdtemp()) / "review.json"
        path.write_text(json.dumps(ma_payload), encoding="utf-8")
        return path

    def _payload(self, wakefield_marked: bool) -> dict:
        return {
            "id": "review", "measure": "RR",
            "studies": [
                {"id": "Wakefield 1998", "yi": -0.3, "vi": 0.04, "doi": WAKEFIELD,
                 "retracted": wakefield_marked},
                {"id": "VITALITY 2025", "yi": -0.1, "vi": 0.03, "doi": VITALITY},
                {"id": "No DOI", "yi": 0.1, "vi": 0.06},
            ],
        }

    def test_an_unmarked_retraction_is_reported_and_exits_one(self):
        path = self._file(self._payload(False))
        with mock.patch("remeta.retractions.default_fetch", return_value=fake_fetch):
            code, out, _ = run_cli("retractions", str(path), "--no-color")
        self.assertEqual(code, 1)
        self.assertIn("Wakefield 1998", out)
        self.assertIn("not marked", out)
        self.assertIn("10.1016/s0140-6736(10)60175-4", out)

    def test_a_file_that_agrees_exits_zero(self):
        path = self._file(self._payload(True))
        with mock.patch("remeta.retractions.default_fetch", return_value=fake_fetch):
            code, _, _ = run_cli("retractions", str(path), "--no-color")
        self.assertEqual(code, 0)

    def test_failed_lookups_exit_three(self):
        path = self._file(self._payload(True))
        with mock.patch("remeta.retractions.default_fetch", return_value=failing_fetch):
            code, out, _ = run_cli("retractions", str(path), "--no-color")
        self.assertEqual(code, 3)
        self.assertIn("could not", out)

    def test_json(self):
        path = self._file(self._payload(False))
        with mock.patch("remeta.retractions.default_fetch", return_value=fake_fetch):
            code, out, _ = run_cli("retractions", str(path), "--json")
        self.assertEqual(code, 1)
        result = json.loads(out)["results"][0]
        row = result["studies"][0]
        self.assertEqual((row["status"], row["marked_in_file"]), ("retracted", False))
        self.assertEqual(row["notices"][1]["type"], "retraction")

    def test_write_saves_a_marked_copy_that_check_can_read(self):
        path = self._file(self._payload(False))
        target = path.with_name("marked.json")
        with mock.patch("remeta.retractions.default_fetch", return_value=fake_fetch):
            code, _, err = run_cli("retractions", str(path), "--write", str(target), "--no-color")
        self.assertEqual(code, 1)
        self.assertIn("wrote", err)
        marked = load(target)[0]
        self.assertTrue({s.id: s for s in marked.studies}["Wakefield 1998"].retracted)
        code, _, _ = run_cli("check", str(target), "--no-color")
        self.assertIn(code, (0, 1))

    def test_write_never_overwrites(self):
        path = self._file(self._payload(False))
        with mock.patch("remeta.retractions.default_fetch", return_value=fake_fetch):
            code, _, err = run_cli("retractions", str(path), "--write", str(path))
        self.assertEqual(code, 2)
        self.assertIn("exists", err)


if __name__ == "__main__":
    unittest.main()
