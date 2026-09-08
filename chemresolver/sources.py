"""
chemresolver.sources
====================

Name-resolution backends.

Each backend is a callable taking a compound name and returning a
:class:`SourceResponse`. All three stamp a ``source_version`` so the cache can
record *what answered*, not just what it said.

Three sources, deliberately different in kind:

``opsin``    Offline IUPAC name parser. Deterministic, no network, and it
             **preserves stereodescriptors** - (2R,3S), (E)/(Z), D-/L-. Unlike
             a database lookup it cannot quietly substitute a different
             record, so it is the highest-priority source when it fires.
``pubchem``  PUG-REST. Large synonym coverage, returns isomeric SMILES and a
             stable CID. Rate limited to 5 requests/second by NCBI policy -
             enforced here rather than left to the caller.
``cir``      NCI Chemical Identifier Resolver. Broadest synonym coverage but
             frequently returns structures without stereochemistry, and is the
             least available of the three.

Network calls are wrapped with bounded retry and explicit timeouts. Failures
are returned as ``status='error'`` responses rather than raised, so a single
dead source degrades a run instead of killing it.
"""

from __future__ import annotations

import threading
import time
from dataclasses import dataclass, field
from typing import Optional
from urllib.parse import quote

try:
    import requests
except ImportError:  # pragma: no cover
    requests = None

PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
CIR_BASE = "https://cactus.nci.nih.gov/chemical/structure"

DEFAULT_TIMEOUT = 15.0
DEFAULT_RETRIES = 3


@dataclass
class SourceResponse:
    """One backend's answer about one name."""

    source: str
    query: str
    status: str                       # 'OK' | 'Not found' | 'error'
    smiles: Optional[str] = None
    pubchem_cid: Optional[int] = None
    source_version: Optional[str] = None
    error: Optional[str] = None
    payload: dict = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        return self.status == "OK" and bool(self.smiles)


class RateLimiter:
    """Thread-safe minimum-interval limiter.

    PubChem's documented ceiling is 5 requests/second; exceeding it earns a
    temporary block, which matters because the CLI exposes ``--workers``.
    """

    def __init__(self, per_second: float = 5.0):
        self.min_interval = 1.0 / per_second if per_second > 0 else 0.0
        self._lock = threading.Lock()
        self._last = 0.0

    def wait(self) -> None:
        with self._lock:
            now = time.monotonic()
            sleep_for = self.min_interval - (now - self._last)
            if sleep_for > 0:
                time.sleep(sleep_for)
            self._last = time.monotonic()


def _get(url: str, limiter: Optional[RateLimiter] = None,
         timeout: float = DEFAULT_TIMEOUT, retries: int = DEFAULT_RETRIES):
    """GET with bounded exponential backoff. Returns a response or raises."""
    if requests is None:
        raise RuntimeError("the 'requests' package is required for network sources")
    last = None
    for attempt in range(retries):
        if limiter:
            limiter.wait()
        try:
            r = requests.get(url, timeout=timeout,
                             headers={"User-Agent": "chemresolver/2.0"})
            if r.status_code == 404:
                return r
            if r.status_code in (429, 500, 502, 503, 504):
                last = f"HTTP {r.status_code}"
                time.sleep(2 ** attempt)
                continue
            r.raise_for_status()
            return r
        except Exception as exc:  # network error, timeout, bad status
            last = str(exc)
            if attempt < retries - 1:
                time.sleep(2 ** attempt)
    raise RuntimeError(last or "request failed")


# ---------------------------------------------------------------- OPSIN

class OpsinSource:
    """Offline IUPAC name -> structure. Preserves stereodescriptors.

    Requires ``py2opsin``. If unavailable the source reports itself unusable
    rather than failing at call time.
    """

    name = "opsin"

    def __init__(self):
        self._lock = threading.Lock()
        # Record *why* the source is unavailable. A silently absent source is
        # worse than a loud one: every result still looks fine, just with one
        # fewer opinion behind it, so a missing dependency masquerades as
        # agreement between the sources that did answer.
        self.unavailable_reason = None
        try:
            from py2opsin import py2opsin  # noqa: F401
            self._fn = py2opsin
            self.available = True
            self.version = "py2opsin"
        except ImportError as exc:
            self._fn = None
            self.available = False
            self.version = None
            self.unavailable_reason = (
                f"py2opsin not installed ({exc}); "
                'install with: pip install "chemresolver[opsin]"')
        except Exception as exc:
            self._fn = None
            self.available = False
            self.version = None
            self.unavailable_reason = f"py2opsin failed to load: {exc!r}"

    def __call__(self, query: str) -> SourceResponse:
        if not self.available:
            return SourceResponse(
                self.name, query, "error",
                error=self.unavailable_reason or "py2opsin unavailable")
        try:
            # py2opsin writes its input to a FIXED filename
            # ('py2opsin_temp_input.txt') in the working directory, then reads
            # it back. Concurrent calls therefore overwrite each other's input
            # and OPSIN returns another compound's structure - silently, with
            # a perfectly valid SMILES. Observed in the wild at --workers 4:
            # 'Fumaric acid' came back with caffeine's skeleton.
            #
            # Two defences: give every call its own temp file, and serialise
            # anyway in case an older py2opsin ignores tmp_fpath.
            import os
            import tempfile
            import warnings

            with self._lock:
                fd, tmp = tempfile.mkstemp(prefix="py2opsin_", suffix=".txt")
                os.close(fd)
                try:
                    # OPSIN writes diagnostics to stderr and py2opsin re-raises
                    # them as RuntimeWarnings. Two very different things arrive
                    # by that channel:
                    #
                    #   'X is unparsable'   expected for trade names, noise.
                    #   'APPEARS_AMBIGUOUS' OPSIN telling you the name does not
                    #                       determine the structure it just
                    #                       returned.
                    #
                    # The second is the single most valuable thing OPSIN says
                    # about a labelled name, and it is emitted by default.
                    # Capture rather than suppress, then separate the two.
                    with warnings.catch_warnings(record=True) as caught:
                        warnings.simplefilter("always")
                        try:
                            out = self._fn(query, tmp_fpath=tmp)
                        except TypeError:
                            # older py2opsin without the tmp_fpath argument
                            out = self._fn(query)
                    messages = "\n".join(str(w.message) for w in caught)
                finally:
                    try:
                        os.unlink(tmp)
                    except OSError:
                        pass
        except Exception as exc:
            return SourceResponse(self.name, query, "error", error=str(exc))
        smiles = (out or "").strip() if isinstance(out, str) else ""
        if not smiles:
            return SourceResponse(self.name, query, "Not found",
                                  source_version=self.version)

        payload = {}
        ambiguity = self._ambiguity(messages)
        if ambiguity:
            payload["appears_ambiguous"] = True
            payload["ambiguity_reason"] = ambiguity
        ignored = self._stereo_ignored(messages)
        if ignored:
            payload["stereochemistry_ignored"] = True
            payload["stereo_ignored_reason"] = ignored

        return SourceResponse(self.name, query, "OK", smiles=smiles,
                              source_version=self.version, payload=payload)

    @staticmethod
    def _stereo_ignored(messages: str) -> Optional[str]:
        """Extract OPSIN's STEREOCHEMISTRY_IGNORED diagnostic.

        Optical rotation descriptors - (+) and (-) - describe how a compound
        rotates polarised light. The relationship to absolute configuration is
        not algorithmic, so OPSIN ignores the descriptor and says so.

        Two very different outcomes hide behind the one warning:

        ``(-)-menthol``       -> ``C1(CC(C(CC1)C(C)C)O)C``, three stereocentres
                                 dropped. The structure is not the compound.
        ``(+)-(R)-2-butanol`` -> ``C[C@H](CC)O``, correct: the (R) supplied what
                                 the (+) could not, so the ignored term was
                                 redundant.

        The warning cannot separate them; counting unassigned stereocentres in
        the result can, which is what the resolver does with this flag.
        """
        if not messages:
            return None
        for line in messages.splitlines():
            if "STEREOCHEMISTRY_IGNORED" in line:
                return line.split("STEREOCHEMISTRY_IGNORED:", 1)[-1].strip(" >").strip()
        return None

    @staticmethod
    def _ambiguity(messages: str) -> Optional[str]:
        """Extract OPSIN's APPEARS_AMBIGUOUS diagnostic, if it emitted one.

        OPSIN's own `nameAppearsToBeAmbiguous()` fires when a name does not
        determine the structure - most often for isotopic labels, where `d9`
        gives a count but no positions. The CLI prints it to stderr by default
        and py2opsin re-raises it as a warning, so the information is there for
        any caller willing to read it.
        """
        if not messages:
            return None
        for line in messages.splitlines():
            if "APPEARS_AMBIGUOUS" in line:
                return line.split("APPEARS_AMBIGUOUS:", 1)[-1].strip(" >").strip()
        return None


# ---------------------------------------------------------------- PubChem

class PubChemSource:
    """PUG-REST name lookup. Returns isomeric SMILES and CID."""

    name = "pubchem"

    def __init__(self, per_second: float = 5.0, timeout: float = DEFAULT_TIMEOUT):
        self.limiter = RateLimiter(per_second)
        self.timeout = timeout
        self.version = "PUG-REST"
        self.available = requests is not None

    # Property names PUG-REST returns, in descending order of stereochemical
    # fidelity. As of 2026 the server renamed its properties: 'SMILES' is now
    # the isomeric (stereo-bearing) form and 'ConnectivitySMILES' the flat one.
    # The legacy names 'IsomericSMILES' and 'CanonicalSMILES' are accepted in
    # the request URL but silently OMITTED from the response - a 200 with the
    # key simply absent - so a client asking for the old names gets no error,
    # just no structure. They are kept here for older/mirrored deployments.
    _STEREO_KEYS = ("SMILES", "IsomericSMILES")
    _FLAT_KEYS = ("ConnectivitySMILES", "CanonicalSMILES")

    def __call__(self, query: str) -> SourceResponse:
        enc = quote(query, safe="")
        url = (f"{PUBCHEM_BASE}/compound/name/{enc}/property/"
               "SMILES,ConnectivitySMILES,IsomericSMILES,InChIKey/JSON")
        try:
            r = _get(url, self.limiter, self.timeout)
        except Exception as exc:
            return SourceResponse(self.name, query, "error", error=str(exc),
                                  source_version=self.version)
        if r.status_code == 404:
            return SourceResponse(self.name, query, "Not found",
                                  source_version=self.version)
        try:
            props = r.json()["PropertyTable"]["Properties"][0]
        except Exception as exc:
            return SourceResponse(self.name, query, "error",
                                  error=f"unparseable response: {exc}",
                                  source_version=self.version)

        smiles = next((props[k] for k in self._STEREO_KEYS if props.get(k)), None)
        flat = next((props[k] for k in self._FLAT_KEYS if props.get(k)), None)

        payload = {"reported_inchikey": props.get("InChIKey"),
                   "properties_returned": sorted(props)}

        if not smiles:
            if not flat:
                return SourceResponse(self.name, query, "Not found",
                                      source_version=self.version)
            # Only a connectivity-only structure came back. Returning it as if
            # it were the answer would silently strip stereochemistry from
            # every result - the one failure this package must not have. Use it,
            # but mark it so the reconciler can see the structure is degraded.
            payload["stereo_degraded"] = True
            payload["reason"] = (
                "no isomeric SMILES in response; fell back to a "
                "connectivity-only structure")
            return SourceResponse(self.name, query, "OK", smiles=flat,
                                  pubchem_cid=props.get("CID"),
                                  source_version=self.version, payload=payload)

        if flat and flat == smiles:
            # isomeric and flat identical: the record genuinely has no
            # stereochemistry, which is information rather than a problem.
            payload["no_stereo_in_record"] = True

        return SourceResponse(
            self.name, query, "OK", smiles=smiles,
            pubchem_cid=props.get("CID"), source_version=self.version,
            payload=payload)


# ---------------------------------------------------------------- CIR

class CirSource:
    """NCI Chemical Identifier Resolver.

    Broad synonym coverage, but note it often returns structures stripped of
    stereochemistry - which is precisely why the resolver cross-checks it
    against OPSIN and PubChem rather than trusting it alone.
    """

    name = "cir"

    def __init__(self, per_second: float = 2.0, timeout: float = DEFAULT_TIMEOUT):
        self.limiter = RateLimiter(per_second)
        self.timeout = timeout
        self.version = "CIR"
        self.available = requests is not None

    def __call__(self, query: str) -> SourceResponse:
        enc = quote(query, safe="")
        try:
            r = _get(f"{CIR_BASE}/{enc}/smiles", self.limiter, self.timeout)
        except Exception as exc:
            return SourceResponse(self.name, query, "error", error=str(exc),
                                  source_version=self.version)
        if r.status_code == 404:
            return SourceResponse(self.name, query, "Not found",
                                  source_version=self.version)
        smiles = (r.text or "").strip().split("\n")[0]
        if not smiles or "<" in smiles:
            return SourceResponse(self.name, query, "Not found",
                                  source_version=self.version)
        return SourceResponse(self.name, query, "OK", smiles=smiles,
                              source_version=self.version)


def default_sources() -> list:
    """OPSIN first (deterministic), then PubChem, then CIR."""
    return [OpsinSource(), PubChemSource(), CirSource()]
