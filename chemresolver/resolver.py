"""
chemresolver.resolver
=====================

Orchestration: query several sources, reconcile their answers, audit the
result, and record provenance.

The reconciliation is the point. chemresolver 1.0 asked one source and
reported what it said. When sources disagree - and they disagree most often
about *stereochemistry*, which is exactly the thing that matters - a single
answer hides the disagreement behind ``Status: OK``.

2.0 instead reports a verdict drawn from the disagreement itself:

``exact``               sources agree on the full InChIKey.
``stereo_ambiguous``    sources agree on connectivity but not on stereochemistry,
                        or the structure has unassigned stereocentres. The
                        skeleton is trustworthy; the stereo block is not.
``conflicting``         sources disagree on connectivity. No structure is
                        reported - guessing here is how wrong compounds enter
                        datasets.
``label_failure``       the name claims an isotopic label the structure lacks.
``not_found``           no source resolved the name.

The reported structure is always the lossless-cleanup form (see
:mod:`chemresolver.standardize`), never a tautomer-canonical one.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field, asdict
from typing import Optional, Sequence

from .cache import ResolutionCache
from .isotopes import audit_label, describe
from .sources import SourceResponse, default_sources
from .standardize import standardize, CLEANUP, COMPARISON

VERDICTS = ("exact", "stereo_ambiguous", "isotope_ambiguous", "conflicting",
            "label_failure", "not_found", "error")

# lower is better; used to pick which source's structure to report.
SOURCE_PRIORITY = ("opsin", "pubchem", "cir")

# ...except when the name carries an isotopic label, where the order flips.
# OPSIN *derives* a structure from the name; given 'Caffeine-d9' it distributes
# nine deuteriums by its own rule and produces
# RYYVLZVUVIJVGH-CNEGHGOSSA-N - eight on sp3 carbons and one on the aromatic
# C8. The reagent sold as caffeine-d9 is the trimethyl-d9,
# RYYVLZVUVIJVGH-GQALSZNTSA-N, which is what PubChem returns. Same formula,
# same exact mass, different compound.
#
# A registry lookup beats a derivation here because the label position is a
# fact about a purchased reagent, not something recoverable from the name.
LABELLED_SOURCE_PRIORITY = ("pubchem", "cir", "opsin")


def _priority_for(name: str) -> tuple:
    """Source order, flipped when the query name claims an isotopic label."""
    from .isotopes import parse_label_from_name
    return LABELLED_SOURCE_PRIORITY if parse_label_from_name(name) else SOURCE_PRIORITY


def _rank(source: str, order: tuple) -> int:
    return order.index(source) if source in order else 99


@dataclass
class Resolution:
    """The full record for one compound name."""

    compound_name: str
    status: str = "not_found"          # a VERDICT
    smiles: Optional[str] = None
    inchikey: Optional[str] = None
    skeleton: Optional[str] = None
    stereo_block: Optional[str] = None
    pubchem_cid: Optional[int] = None
    formula: Optional[str] = None
    exact_mass: Optional[float] = None

    # stereochemistry
    n_stereo_elements: int = 0
    n_unassigned_stereo: int = 0

    # isotopes
    label_status: str = "unlabelled"
    label: Optional[str] = None
    mass_shift: float = 0.0
    parent_inchikey: Optional[str] = None

    # provenance
    reported_by: Optional[str] = None
    sources_queried: list[str] = field(default_factory=list)
    sources_agreed: list[str] = field(default_factory=list)
    sources_disagreed: list[str] = field(default_factory=list)
    retrieved_at: Optional[str] = None
    from_cache: bool = False

    confidence: str = "none"           # high | medium | low | none
    notes: list[str] = field(default_factory=list)

    def to_row(self) -> dict:
        d = asdict(self)
        for k in ("sources_queried", "sources_agreed", "sources_disagreed",
                  "notes"):
            d[k] = ";".join(d[k])
        return d


def _pick(responses: Sequence[SourceResponse]) -> Optional[SourceResponse]:
    """Highest-priority source that returned a usable structure."""
    ranked = sorted(
        (r for r in responses if r.ok),
        key=lambda r: SOURCE_PRIORITY.index(r.source)
        if r.source in SOURCE_PRIORITY else 99)
    return ranked[0] if ranked else None


def reconcile(name: str, responses: Sequence[SourceResponse]) -> Resolution:
    """Turn a set of source answers into one audited verdict.

    Pure function - no network, no cache. This is where the interesting
    behaviour lives and where the tests concentrate.
    """
    res = Resolution(compound_name=name)
    res.sources_queried = [r.source for r in responses]

    usable = [r for r in responses if r.ok]
    if not usable:
        errs = [r for r in responses if r.status == "error"]
        if errs and len(errs) == len(responses):
            res.status = "error"
            res.notes.append("; ".join(f"{e.source}: {e.error}" for e in errs))
        else:
            res.status = "not_found"
            res.notes.append("no source resolved this name")
        return res

    # standardize every candidate so comparison is apples to apples
    std = {}
    for r in usable:
        s = standardize(r.smiles, COMPARISON)
        if s.ok:
            std[r.source] = (r, s)

    if not std:
        res.status = "error"
        res.notes.append("all sources returned unparseable structures")
        return res

    keys = {src: s.inchikey for src, (_, s) in std.items()}
    skeletons = {src: s.skeleton for src, (_, s) in std.items()}
    distinct_keys = set(keys.values())
    distinct_skel = set(skeletons.values())

    # ---- connectivity conflict: refuse to pick ------------------------
    if len(distinct_skel) > 1:
        res.status = "conflicting"
        res.confidence = "none"
        res.sources_disagreed = sorted(std)
        res.notes.append(
            "sources disagree on connectivity: "
            + ", ".join(f"{s}={k}" for s, k in sorted(skeletons.items()))
            + " - no structure reported")
        return res

    order = _priority_for(name)

    # A source that has declared its own answer underdetermined should not be
    # the one reported when a registry alternative exists. Daniel Lowe's advice
    # on dan2097/opsin#332: "if you see this warning I would preferentially use
    # a structure from a database if available e.g. PubChem".
    self_declared = {r.source for r in usable
                     if r.payload.get("appears_ambiguous")
                     or (r.payload.get("stereochemistry_ignored")
                         and r.source in std
                         and std[r.source][1].n_unassigned_stereo)}
    if self_declared and len(set(std) - self_declared) > 0:
        order = tuple([s for s in order if s not in self_declared]
                      + [s for s in order if s in self_declared])

    chosen_resp, chosen_std = std[
        sorted(std, key=lambda s: _rank(s, order))[0]]

    res.reported_by = chosen_resp.source
    res.smiles = chosen_std.smiles
    res.inchikey = chosen_std.inchikey
    res.skeleton = chosen_std.skeleton
    res.stereo_block = chosen_std.stereo_block
    res.formula = chosen_std.formula
    res.exact_mass = chosen_std.exact_mass
    res.n_stereo_elements = chosen_std.n_stereo_elements
    res.n_unassigned_stereo = chosen_std.n_unassigned_stereo
    res.pubchem_cid = next(
        (r.pubchem_cid for r in usable if r.pubchem_cid), None)

    agreed = [s for s, k in keys.items() if k == res.inchikey]
    res.sources_agreed = sorted(agreed)
    res.sources_disagreed = sorted(set(keys) - set(agreed))

    # ---- isotope label audit ------------------------------------------
    audit = audit_label(name, res.smiles)
    res.label_status = audit.status
    res.mass_shift = audit.mass_shift
    res.parent_inchikey = audit.parent_inchikey
    rep = describe(res.smiles)
    res.label = rep.label_string

    if audit.status in ("label_lost", "label_mismatch"):
        res.status = "label_failure"
        res.confidence = "none"
        res.notes.append(audit.message)
        return res

    # ---- a source declaring its own answer underdetermined -------------
    # OPSIN's nameAppearsToBeAmbiguous() fires when a name does not determine
    # the structure it returned - `d9` gives a count, not positions. That is a
    # first-party admission, so it stands on its own: no second source has to
    # disagree before the result is flagged.
    declared = {r.source: r.payload.get("ambiguity_reason")
                for r in usable if r.payload.get("appears_ambiguous")}

    # STEREOCHEMISTRY_IGNORED is the same shape of signal for a different
    # cause: OPSIN drops (+)/(-) optical rotation descriptors because their
    # relationship to absolute configuration is not algorithmic. The warning
    # alone cannot say whether that mattered -
    #
    #   (-)-menthol        -> stereochemistry gone, three centres unassigned
    #   (+)-(R)-2-butanol  -> correct, the (R) supplied what the (+) could not
    #
    # - but the warning together with the unassigned-stereocentre count can.
    # Only flag when the descriptor was load-bearing.
    for r in usable:
        if not r.payload.get("stereochemistry_ignored"):
            continue
        src = r.source
        if src not in std:
            continue
        if std[src][1].n_unassigned_stereo:
            declared.setdefault(
                src,
                (r.payload.get("stereo_ignored_reason") or
                 "optical rotation descriptor ignored")
                + f"; {std[src][1].n_unassigned_stereo} stereocentre(s) left "
                  "unassigned as a result")

    if declared and len(distinct_keys) == 1:
        res.status = "isotope_ambiguous" if res.label else "stereo_ambiguous"
        res.confidence = "low"
        for src, reason in sorted(declared.items()):
            res.notes.append(
                f"{src} reports its own answer underdetermined by the name"
                + (f": {reason}" if reason else "")
                + " - the structure returned is one of several consistent with "
                  "this name")
        if audit.status == "label_confirmed":
            res.notes.append(
                f"isotope label {res.label} confirmed, +{res.mass_shift:.4f} Da")
        return res

    # ---- stereochemical verdict ---------------------------------------
    if len(distinct_keys) > 1:
        # same skeleton, different block 2. Work out whether the difference is
        # isotopic or stereochemical - they look identical in the InChIKey but
        # mean different things and need different fixes.
        iso_counts = {src: s.n_isotopes for src, (_, s) in std.items()}
        res.confidence = "low"

        # Same isotope count but different keys means the sources agree the
        # compound is labelled and disagree about *where*. That is an isotopic
        # disagreement, not a stereochemical one, and mislabelling it as stereo
        # sends the user looking in the wrong place.
        labelled = [s for s, n in iso_counts.items() if n]
        # NB: compare the *isotope* parent, not StandardizationResult's
        # parent_inchikey - that one is the salt/charge parent and still
        # carries the labels, so it can never distinguish two isotopomers.
        def _iso_parent(src):
            return describe(std[src][1].smiles).parent_inchikey

        placement_conflict = (
            len(labelled) > 1
            and len(set(iso_counts.values())) == 1
            and len({_iso_parent(s) for s in labelled}) == 1)

        if placement_conflict:
            res.status = "isotope_ambiguous"
            res.notes.append(
                "sources agree the compound is labelled and on the number of "
                "labelled atoms, but disagree on their positions: "
                + ", ".join(f"{s}={keys[s]}" for s in sorted(labelled))
                + " - same formula and exact mass, different compound")
        elif len(set(iso_counts.values())) > 1:
            res.status = "isotope_ambiguous"
            unlabelled = sorted(s for s, n in iso_counts.items() if n == 0)
            res.notes.append(
                "sources disagree on isotopic labelling; "
                + ", ".join(f"{s}={n} labelled atom(s)"
                            for s, n in sorted(iso_counts.items()))
                + (f" - {', '.join(unlabelled)} returned the unlabelled form"
                   if unlabelled else ""))
        else:
            res.status = "stereo_ambiguous"
            res.notes.append(
                "sources agree on connectivity but not stereochemistry: "
                + ", ".join(f"{s}={k}" for s, k in sorted(keys.items())))
    elif res.n_unassigned_stereo:
        res.status = "stereo_ambiguous"
        res.confidence = "low"
        res.notes.append(
            f"{res.n_unassigned_stereo} of {res.n_stereo_elements} stereo "
            "element(s) unassigned - the name underspecifies the structure")
    else:
        res.status = "exact"
        res.confidence = "high" if len(agreed) > 1 else "medium"
        if len(agreed) == 1:
            res.notes.append("single-source result, not corroborated")

    if chosen_std.is_salt:
        res.notes.append("salt or solvate; parent used for comparison")
    if audit.status == "label_confirmed":
        res.notes.append(
            f"isotope label {res.label} confirmed, +{res.mass_shift:.4f} Da")

    return res


class Resolver:
    """Cached, multi-source resolver."""

    def __init__(self, sources=None, cache: Optional[ResolutionCache] = None,
                 max_age_days: Optional[float] = None,
                 as_of: Optional[str] = None):
        self.sources = sources if sources is not None else default_sources()
        self.cache = cache
        self.max_age_days = max_age_days
        self.as_of = as_of

    def _query_one(self, source, name: str) -> SourceResponse:
        if self.cache is not None:
            hit = self.cache.get(name, source.name,
                                 max_age_days=self.max_age_days,
                                 as_of=self.as_of)
            if hit is not None:
                return SourceResponse(
                    source.name, name, hit.status, smiles=hit.smiles,
                    pubchem_cid=hit.pubchem_cid,
                    source_version=hit.source_version,
                    payload={"from_cache": True, "retrieved_at": hit.retrieved_at})

        resp = source(name)
        if self.cache is not None:
            # compute the key here so the cache - and therefore any lockfile
            # exported from it - carries a real identifier rather than just a
            # SMILES string.
            key = None
            if resp.smiles:
                s = standardize(resp.smiles, CLEANUP)
                key = s.inchikey if s.ok else None
            # record failures too - a dated 'Not found' is provenance
            self.cache.put(
                name, source.name, resp.status, smiles=resp.smiles,
                inchikey=key, pubchem_cid=resp.pubchem_cid,
                source_version=resp.source_version,
                payload={"error": resp.error} if resp.error else None)
        return resp

    def resolve(self, name: str) -> Resolution:
        responses = [self._query_one(s, name) for s in self.sources]
        res = reconcile(name, responses)
        res.from_cache = all(
            r.payload.get("from_cache") for r in responses) if responses else False
        return res

    def resolve_many(self, names, workers: int = 4) -> list[Resolution]:
        if workers <= 1:
            return [self.resolve(n) for n in names]
        with ThreadPoolExecutor(max_workers=workers) as ex:
            return list(ex.map(self.resolve, names))


def resolve(name: str, **kw) -> Resolution:
    """Convenience wrapper for a single name."""
    return Resolver(**kw).resolve(name)
