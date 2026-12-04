"""Find retracted studies from their DOIs, using Crossref's metadata.

ReMeta otherwise trusts the `retracted` flags it is given. `remeta
retractions` checks them: for every study with a DOI it asks Crossref, whose
metadata records retraction notices against the retracted work as
`updated-by` entries, from publishers and from the Retraction Watch database.

This is the only part of ReMeta that uses the network, and only when asked.
Each request goes to api.crossref.org with a User-Agent naming ReMeta, and
carries contact details only if the user supplies them (`--mailto`), which
Crossref asks well-behaved clients to do.

What counts:

  retracted   a notice of type retraction, withdrawal or removal
  concern     an expression of concern or a partial retraction: flagged for
              a person to judge, never marked automatically
  clear       Crossref has the work and no such notice; corrections and
              errata are listed but do not change the status
"""

from __future__ import annotations

import dataclasses
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from enum import Enum
from typing import Any, Callable

from . import __version__
from .model import MetaAnalysis

#: Notice types that mean the work should not be relied on at all.
RETRACTION_TYPES = {"retraction", "withdrawal", "removal"}

#: Notice types a person should look at, but that are not a retraction.
CONCERN_TYPES = {"expression_of_concern", "partial_retraction"}

API = "https://api.crossref.org/works/"

Fetch = Callable[[str], "dict[str, Any] | None"]


class RetractionLookupError(Exception):
    """Crossref could not be asked, or did not answer usefully."""


class LookupStatus(str, Enum):
    RETRACTED = "retracted"
    CONCERN = "concern"
    CLEAR = "clear"
    NOT_FOUND = "not_found"
    NO_DOI = "no_doi"
    FAILED = "failed"


@dataclass(frozen=True)
class Notice:
    """One update Crossref records against a work."""

    type: str
    label: str
    doi: str | None
    date: str | None
    source: str | None


@dataclass(frozen=True)
class Lookup:
    """What Crossref says about one study."""

    study_id: str
    doi: str | None
    status: LookupStatus
    notices: tuple[Notice, ...] = ()
    error: str | None = None

    @property
    def retracted(self) -> bool:
        return self.status is LookupStatus.RETRACTED

    @property
    def retraction(self) -> Notice | None:
        return next((n for n in self.notices if n.type in RETRACTION_TYPES), None)


_DOI_PREFIX = re.compile(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", re.IGNORECASE)


def normalize_doi(text: str | None) -> str | None:
    """A bare, lower-case DOI from the forms people write, or None.

    DOIs are case-insensitive, so lower case makes them comparable.
    """
    if not text:
        return None
    doi = _DOI_PREFIX.sub("", text.strip()).strip()
    return doi.lower() if doi.startswith("10.") and "/" in doi else None


def _date(update: dict[str, Any]) -> str | None:
    parts = (update.get("updated") or {}).get("date-parts") or [[]]
    if not parts or not parts[0]:
        return None
    return "-".join(f"{p:02d}" if i else str(p) for i, p in enumerate(parts[0]))


def _notices(message: dict[str, Any]) -> tuple[Notice, ...]:
    return tuple(
        Notice(
            type=str(u.get("type", "")),
            label=str(u.get("label") or u.get("type", "")),
            doi=normalize_doi(u.get("DOI")),
            date=_date(u),
            source=u.get("source"),
        )
        for u in message.get("updated-by") or []
    )


def lookup_doi(study_id: str, raw_doi: str | None, fetch: Fetch) -> Lookup:
    """Ask Crossref about one DOI and classify the answer."""
    doi = normalize_doi(raw_doi)
    if doi is None:
        return Lookup(study_id, None, LookupStatus.NO_DOI)
    try:
        payload = fetch(doi)
    except RetractionLookupError as exc:
        return Lookup(study_id, doi, LookupStatus.FAILED, error=str(exc))
    if payload is None:
        return Lookup(study_id, doi, LookupStatus.NOT_FOUND)
    message = payload.get("message") if isinstance(payload, dict) else None
    if not isinstance(message, dict):
        return Lookup(study_id, doi, LookupStatus.FAILED,
                      error="Crossref's answer was not a work record")
    notices = _notices(message)
    types = {n.type for n in notices}
    if types & RETRACTION_TYPES:
        status = LookupStatus.RETRACTED
    elif types & CONCERN_TYPES:
        status = LookupStatus.CONCERN
    else:
        status = LookupStatus.CLEAR
    return Lookup(study_id, doi, status, notices)


def check_analysis(ma: MetaAnalysis, fetch: Fetch) -> list[Lookup]:
    """One lookup per study, in the analysis's order."""
    return [lookup_doi(s.id, s.doi, fetch) for s in ma.studies]


def retraction_reason(lookup: Lookup) -> str:
    notice = lookup.retraction
    assert notice is not None
    source = {"retraction-watch": "Retraction Watch", "publisher": "the publisher"}.get(
        notice.source or "", notice.source or "Crossref")
    parts = [notice.label or "Retraction"]
    if notice.doi:
        parts.append(f"notice doi:{notice.doi}")
    if notice.date:
        parts.append(notice.date)
    return f"{', '.join(parts)} (found in Crossref; source: {source})"


def mark_retractions(ma: MetaAnalysis, lookups: list[Lookup]) -> MetaAnalysis:
    """A copy of `ma` with every study Crossref reports as retracted marked so.

    Studies the file already marks stay marked, whatever Crossref says: a
    retraction can predate Crossref's record, or the removal can be a
    deliberate simulation. `ma` itself is not changed.
    """
    found = {lk.study_id: lk for lk in lookups if lk.retracted}
    studies = []
    for study in ma.studies:
        lookup = found.get(study.id)
        if lookup is not None and not study.retracted:
            study = dataclasses.replace(
                study, retracted=True,
                retraction_reason=study.retraction_reason or retraction_reason(lookup))
        studies.append(study)
    return dataclasses.replace(ma, studies=studies)


# --------------------------------------------------------------------------
# HTTP
# --------------------------------------------------------------------------

class CrossrefClient:
    """Fetch one work record at a time, politely.

    Requests are spaced out, a 429 or 503 is waited out (honouring
    Retry-After, up to a limit) before giving up, and a 404 means Crossref
    has no record of the DOI.
    """

    def __init__(
        self,
        mailto: str | None = None,
        *,
        timeout: float = 20.0,
        retries: int = 4,
        min_interval: float = 0.5,
        opener: Callable[..., Any] = urllib.request.urlopen,
        sleep: Callable[[float], None] = time.sleep,
    ) -> None:
        self.mailto = mailto
        self.timeout = timeout
        self.retries = retries
        self.min_interval = min_interval
        self.opener = opener
        self.sleep = sleep
        self._last = 0.0

    def _request(self, doi: str) -> urllib.request.Request:
        url = API + urllib.parse.quote(doi, safe="/")
        if self.mailto:
            url += "?" + urllib.parse.urlencode({"mailto": self.mailto})
        agent = f"ReMeta/{__version__} (+https://github.com/guthib241/ReMeta)"
        return urllib.request.Request(url, headers={"User-Agent": agent,
                                                    "Accept": "application/json"})

    def __call__(self, doi: str) -> dict[str, Any] | None:
        wait = self.min_interval - (time.monotonic() - self._last)
        if self._last and wait > 0:
            self.sleep(wait)
        request = self._request(doi)
        delay = 2.0
        for attempt in range(self.retries + 1):
            try:
                with self.opener(request, timeout=self.timeout) as response:
                    body = response.read()
                self._last = time.monotonic()
                try:
                    return json.loads(body)
                except ValueError:
                    raise RetractionLookupError(
                        f"Crossref sent something other than JSON for {doi}") from None
            except urllib.error.HTTPError as exc:
                self._last = time.monotonic()
                if exc.code == 404:
                    return None
                if exc.code in (429, 503) and attempt < self.retries:
                    retry_after = (exc.headers or {}).get("Retry-After")
                    try:
                        pause = min(30.0, float(retry_after)) if retry_after else delay
                    except ValueError:
                        pause = delay
                    self.sleep(pause)
                    delay *= 2
                    continue
                raise RetractionLookupError(
                    f"Crossref answered HTTP {exc.code} for {doi}") from None
            except (urllib.error.URLError, OSError) as exc:
                reason = getattr(exc, "reason", exc)
                raise RetractionLookupError(f"could not reach Crossref: {reason}") from None
        raise RetractionLookupError(f"Crossref kept asking ReMeta to slow down for {doi}")


def default_fetch(mailto: str | None = None) -> Fetch:
    """The fetcher the command line uses. Tests replace it."""
    return CrossrefClient(mailto)
