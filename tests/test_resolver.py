"""Tests for multi-source reconciliation, rate limiting and CSV IO.

Network is never touched: sources are stubbed, so these run offline and
deterministically in CI.
"""

import csv
import tempfile
import time
from pathlib import Path

import pytest

from chemresolver.io import (COLUMNS, read_names, write_results, summarize,
                             format_summary, resolve_file)
from chemresolver.resolver import Resolution, Resolver, reconcile
from chemresolver.sources import RateLimiter, SourceResponse
from chemresolver.cache import ResolutionCache

CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
CAFFEINE_D9 = "[2H]C([2H])([2H])n1cnc2c1c(=O)n(C([2H])([2H])[2H])c(=O)n2C([2H])([2H])[2H]"
L_ALA = "C[C@@H](N)C(=O)O"
DL_ALA = "CC(N)C(=O)O"
FUMARIC = "OC(=O)/C=C/C(=O)O"


def resp(source, smiles, status="OK", cid=None):
    return SourceResponse(source, "q", status, smiles=smiles, pubchem_cid=cid)


class StubSource:
    """A fake backend returning canned answers."""

    def __init__(self, name, table, status="OK"):
        self.name = name
        self.table = table
        self.status = status
        self.calls = 0

    def __call__(self, query):
        self.calls += 1
        smi = self.table.get(query)
        if smi is None:
            return SourceResponse(self.name, query, "Not found")
        return SourceResponse(self.name, query, self.status, smiles=smi)


# -------------------------------------------------------------- reconcile

class TestReconcile:

    def test_full_agreement_is_high_confidence(self):
        r = reconcile("Caffeine", [resp("opsin", CAFFEINE),
                                   resp("pubchem", CAFFEINE),
                                   resp("cir", CAFFEINE)])
        assert r.status == "exact"
        assert r.confidence == "high"
        assert len(r.sources_agreed) == 3

    def test_single_source_is_only_medium(self):
        r = reconcile("Caffeine", [resp("cir", CAFFEINE)])
        assert r.status == "exact"
        assert r.confidence == "medium"
        assert any("not corroborated" in n for n in r.notes)

    def test_stereo_disagreement_flagged_not_hidden(self):
        """CIR dropping stereo is the canonical real-world case."""
        r = reconcile("L-Alanine", [resp("opsin", L_ALA), resp("cir", DL_ALA)])
        assert r.status == "stereo_ambiguous"
        assert r.confidence == "low"
        assert "cir" in r.sources_disagreed

    def test_opsin_wins_priority_for_reported_structure(self):
        r = reconcile("L-Alanine", [resp("cir", DL_ALA), resp("opsin", L_ALA)])
        assert r.reported_by == "opsin"
        assert "@" in r.smiles

    def test_connectivity_conflict_reports_no_structure(self):
        """Refusing to guess is the correct behaviour here."""
        r = reconcile("X", [resp("pubchem", CAFFEINE), resp("cir", L_ALA)])
        assert r.status == "conflicting"
        assert r.smiles is None and r.inchikey is None
        assert r.confidence == "none"

    def test_unassigned_stereo_downgrades_agreeing_sources(self):
        r = reconcile("Alanine", [resp("pubchem", DL_ALA), resp("cir", DL_ALA)])
        assert r.status == "stereo_ambiguous"
        assert r.n_unassigned_stereo == 1

    def test_label_failure_overrides_otherwise_clean_result(self):
        r = reconcile("Caffeine-d9", [resp("pubchem", CAFFEINE),
                                      resp("cir", CAFFEINE)])
        assert r.status == "label_failure"
        assert r.confidence == "none"

    def test_confirmed_label_reports_mass_shift(self):
        r = reconcile("Caffeine-d9", [resp("opsin", CAFFEINE_D9)])
        assert r.status == "exact"
        assert r.label == "D9"
        assert r.mass_shift == pytest.approx(9.0565, abs=1e-3)

    def test_not_found(self):
        r = reconcile("Bogus", [resp("cir", None, "Not found")])
        assert r.status == "not_found"

    def test_all_sources_erroring_is_error_not_not_found(self):
        r = reconcile("X", [SourceResponse("cir", "X", "error", error="timeout")])
        assert r.status == "error"

    def test_unparseable_structure_is_error(self):
        r = reconcile("X", [resp("cir", "!!!not a molecule!!!")])
        assert r.status == "error"

    def test_pubchem_cid_carried_through(self):
        r = reconcile("Caffeine", [resp("opsin", CAFFEINE),
                                   resp("pubchem", CAFFEINE, cid=2519)])
        assert r.pubchem_cid == 2519


# ---------------------------------------------------------------- Resolver

class TestResolver:

    def test_resolve_uses_all_sources(self):
        a = StubSource("opsin", {"Caffeine": CAFFEINE})
        b = StubSource("pubchem", {"Caffeine": CAFFEINE})
        r = Resolver(sources=[a, b]).resolve("Caffeine")
        assert r.status == "exact"
        assert a.calls == 1 and b.calls == 1

    def test_cache_prevents_second_network_call(self):
        with tempfile.TemporaryDirectory() as d:
            cache = ResolutionCache(Path(d) / "c.sqlite")
            src = StubSource("cir", {"Caffeine": CAFFEINE})
            res = Resolver(sources=[src], cache=cache)
            res.resolve("Caffeine")
            res.resolve("Caffeine")
            assert src.calls == 1, "second call should have been served from cache"

    def test_failures_are_cached_as_provenance(self):
        with tempfile.TemporaryDirectory() as d:
            cache = ResolutionCache(Path(d) / "c.sqlite")
            src = StubSource("cir", {})
            Resolver(sources=[src], cache=cache).resolve("Bogus")
            assert cache.get("Bogus", "cir").status == "Not found"

    def test_resolve_many_parallel(self):
        src = StubSource("cir", {"Caffeine": CAFFEINE, "Fumaric acid": FUMARIC})
        out = Resolver(sources=[src]).resolve_many(
            ["Caffeine", "Fumaric acid"], workers=2)
        assert len(out) == 2
        assert all(r.status == "exact" for r in out)


class TestRateLimiter:

    def test_enforces_minimum_interval(self):
        lim = RateLimiter(per_second=20)   # 50 ms apart
        t0 = time.monotonic()
        for _ in range(3):
            lim.wait()
        assert time.monotonic() - t0 >= 0.09

    def test_zero_disables(self):
        lim = RateLimiter(per_second=0)
        t0 = time.monotonic()
        for _ in range(5):
            lim.wait()
        assert time.monotonic() - t0 < 0.05


# --------------------------------------------------------------------- IO

class TestIO:

    def test_read_names(self, tmp_path):
        p = tmp_path / "in.csv"
        p.write_text("Compound_Name\nAspirin\n\nCaffeine\n")
        assert read_names(p) == ["Aspirin", "Caffeine"]

    def test_missing_column_raises_clearly(self, tmp_path):
        p = tmp_path / "in.csv"
        p.write_text("Name\nAspirin\n")
        with pytest.raises(ValueError, match="Compound_Name"):
            read_names(p)

    def test_write_results_schema(self, tmp_path):
        r = reconcile("Caffeine", [resp("opsin", CAFFEINE)])
        out = tmp_path / "out.csv"
        write_results([r], out)
        rows = list(csv.DictReader(open(out)))
        assert list(rows[0]) == COLUMNS
        assert rows[0]["Skeleton"] == "RYYVLZVUVIJVGH"
        assert rows[0]["Status"] == "exact"

    def test_summary_flags_review_rows(self):
        rs = [reconcile("Caffeine", [resp("opsin", CAFFEINE)]),
              reconcile("Caffeine-d9", [resp("cir", CAFFEINE)]),
              reconcile("Alanine", [resp("cir", DL_ALA)])]
        s = summarize(rs)
        assert s["n"] == 3
        assert s["n_needs_review"] == 2
        assert "Caffeine-d9" in s["needs_review"]
        assert "exact" in format_summary(s)

    def test_resolve_file_end_to_end(self, tmp_path):
        inp = tmp_path / "in.csv"
        inp.write_text("Compound_Name\nCaffeine\nCaffeine-d9\n")
        src = StubSource("cir", {"Caffeine": CAFFEINE,
                                 "Caffeine-d9": CAFFEINE})
        out = tmp_path / "out.csv"
        results = resolve_file(inp, out, resolver=Resolver(sources=[src]),
                               workers=1, quiet=True)
        assert len(results) == 2
        rows = {r["Compound_Name"]: r for r in csv.DictReader(open(out))}
        assert rows["Caffeine"]["Status"] == "exact"
        assert rows["Caffeine-d9"]["Status"] == "label_failure"


class TestRegressions:
    """Bugs found by running examples/demo_pipeline.py."""

    def test_isotope_disagreement_is_not_reported_as_stereo(self):
        """One source returning the unlabelled analyte is an isotope problem.

        It looks like a stereo disagreement in the InChIKey (both differ only
        in block 2) but the diagnosis and the fix are different.
        """
        r = reconcile("Caffeine-d9", [resp("pubchem", CAFFEINE_D9),
                                      resp("cir", CAFFEINE)])
        assert r.status == "isotope_ambiguous"
        assert any("unlabelled form" in n for n in r.notes)
        # the labelled structure still wins, since pubchem outranks cir
        assert r.label == "D9"

    def test_stereo_disagreement_still_reads_as_stereo(self):
        r = reconcile("L-Alanine", [resp("opsin", L_ALA), resp("cir", DL_ALA)])
        assert r.status == "stereo_ambiguous"

    def test_cache_stores_inchikey_so_lockfiles_are_usable(self):
        """A cached row without an InChIKey makes every lockfile unverifiable."""
        with tempfile.TemporaryDirectory() as d:
            cache = ResolutionCache(Path(d) / "c.sqlite")
            src = StubSource("cir", {"Caffeine": CAFFEINE})
            Resolver(sources=[src], cache=cache).resolve("Caffeine")

            row = cache.get("Caffeine", "cir")
            assert row.inchikey == "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
            assert row.skeleton == "RYYVLZVUVIJVGH"

            lock = cache.export_lockfile()
            assert lock["entries"][0]["inchikey"] is not None
            rep = ResolutionCache.verify_lockfile(
                lock, lambda n: {"inchikey": "RYYVLZVUVIJVGH-UHFFFAOYSA-N"})
            assert rep["reproducible"] and rep["n_agree"] == 1


class TestMoleculeResolverAdapter:
    """The adapter degrades cleanly whether or not molecule-resolver is present."""

    def test_import_does_not_require_the_dependency(self):
        from chemresolver.sources_moleculeresolver import MoleculeResolverSource
        src = MoleculeResolverSource()
        assert src.name == "moleculeresolver"
        assert isinstance(src.available, bool)

    def test_missing_dependency_reports_error_not_crash(self, monkeypatch):
        from chemresolver.sources_moleculeresolver import MoleculeResolverSource
        src = MoleculeResolverSource()
        monkeypatch.setattr(src, "available", False)
        r = src("Aspirin")
        assert r.status == "error"
        assert "not installed" in r.error

    def test_differentiation_flags_are_forced_on(self):
        """Turning these off would merge stereoisomers and isotopologues."""
        from chemresolver.sources_moleculeresolver import MoleculeResolverSource
        kw = MoleculeResolverSource()._kwargs()
        assert kw["differentiate_isomers"] is True
        assert kw["differentiate_tautomers"] is True
        assert kw["differentiate_isotopes"] is True

    def test_label_audit_still_fires_on_a_moleculeresolver_result(self):
        """MR strips '-d9' from names by design, so the audit must catch it."""
        r = reconcile("Caffeine-d9", [resp("moleculeresolver", CAFFEINE)])
        assert r.status == "label_failure"


class TestPubChemPropertyNames:
    """PUG-REST renamed its SMILES properties; legacy names are silently omitted.

    Response bodies below are the real ones observed from PUG-REST in Aug 2026.
    """

    def _src(self, monkeypatch, body, status=200):
        from chemresolver import sources
        from chemresolver.sources import PubChemSource

        class FakeResp:
            status_code = status
            def json(self): return body
            def raise_for_status(self): pass

        monkeypatch.setattr(sources, "_get", lambda *a, **k: FakeResp())
        return PubChemSource()

    def test_current_schema_returns_isomeric_smiles(self, monkeypatch):
        body = {"PropertyTable": {"Properties": [{
            "CID": 5950,
            "SMILES": "C[C@@H](C(=O)O)N",
            "ConnectivitySMILES": "CC(C(=O)O)N",
            "InChIKey": "QNAYBMKLOCPYGJ-REOHCLBHSA-N"}]}}
        r = self._src(monkeypatch, body)("L-alanine")
        assert r.status == "OK"
        assert "@" in r.smiles, "must pick the stereo-bearing SMILES"
        assert r.pubchem_cid == 5950
        assert not r.payload.get("stereo_degraded")

    def test_legacy_schema_still_works(self, monkeypatch):
        """Older or mirrored deployments may still return IsomericSMILES."""
        body = {"PropertyTable": {"Properties": [{
            "CID": 5950, "IsomericSMILES": "C[C@@H](C(=O)O)N",
            "CanonicalSMILES": "CC(C(=O)O)N",
            "InChIKey": "QNAYBMKLOCPYGJ-REOHCLBHSA-N"}]}}
        r = self._src(monkeypatch, body)("L-alanine")
        assert r.status == "OK" and "@" in r.smiles

    def test_connectivity_only_response_is_flagged_not_hidden(self, monkeypatch):
        """Silently returning a flat structure would strip stereo everywhere."""
        body = {"PropertyTable": {"Properties": [{
            "CID": 5950, "ConnectivitySMILES": "CC(C(=O)O)N",
            "InChIKey": "QNAYBMKLOCPYGJ-REOHCLBHSA-N"}]}}
        r = self._src(monkeypatch, body)("L-alanine")
        assert r.status == "OK"
        assert r.payload["stereo_degraded"] is True

    def test_missing_all_smiles_keys_is_not_found(self, monkeypatch):
        """The 2026 failure: 200 OK, but the requested key simply absent."""
        body = {"PropertyTable": {"Properties": [{
            "CID": 2244, "InChIKey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"}]}}
        assert self._src(monkeypatch, body)("Aspirin").status == "Not found"

    def test_achiral_record_noted_not_flagged_as_degraded(self, monkeypatch):
        body = {"PropertyTable": {"Properties": [{
            "CID": 2244, "SMILES": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "ConnectivitySMILES": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "InChIKey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"}]}}
        r = self._src(monkeypatch, body)("Aspirin")
        assert r.payload.get("no_stereo_in_record") is True
        assert not r.payload.get("stereo_degraded")

    def test_request_url_asks_for_both_schemas(self, monkeypatch):
        from chemresolver import sources
        from chemresolver.sources import PubChemSource
        seen = {}

        class FakeResp:
            status_code = 200
            def json(self): return {"PropertyTable": {"Properties": [
                {"CID": 1, "SMILES": "C", "InChIKey": "X"}]}}

        def fake_get(url, *a, **k):
            seen["url"] = url
            return FakeResp()

        monkeypatch.setattr(sources, "_get", fake_get)
        PubChemSource()("methane")
        assert "SMILES" in seen["url"] and "ConnectivitySMILES" in seen["url"]


class TestOpsinConcurrency:
    """py2opsin writes to a fixed temp filename, so parallel calls collide.

    Observed live at --workers 4: 'Fumaric acid' came back carrying caffeine's
    InChIKey skeleton, because another thread had overwritten the shared input
    file between write and read. The corruption is silent - OPSIN returns a
    perfectly valid SMILES for the wrong compound.
    """

    def test_each_call_gets_a_unique_temp_file(self, monkeypatch):
        from chemresolver.sources import OpsinSource
        seen = []

        def fake_opsin(name, tmp_fpath=None, **kw):
            seen.append(tmp_fpath)
            return "CCO"

        src = OpsinSource()
        monkeypatch.setattr(src, "available", True)
        monkeypatch.setattr(src, "_fn", fake_opsin)

        for n in ("ethanol", "benzene", "propan-2-ol"):
            src(n)

        assert all(p is not None for p in seen), "must pass an explicit tmp_fpath"
        assert len(set(seen)) == len(seen), "temp files must not be shared"
        assert not any(p.endswith("py2opsin_temp_input.txt") for p in seen)

    def test_temp_files_are_cleaned_up(self, monkeypatch):
        import os
        from chemresolver.sources import OpsinSource
        seen = []

        def fake_opsin(name, tmp_fpath=None, **kw):
            seen.append(tmp_fpath)
            return "CCO"

        src = OpsinSource()
        monkeypatch.setattr(src, "available", True)
        monkeypatch.setattr(src, "_fn", fake_opsin)
        src("ethanol")
        assert not os.path.exists(seen[0])

    def test_concurrent_calls_do_not_cross_contaminate(self, monkeypatch):
        """Each query must get its own answer back, not another thread's."""
        from concurrent.futures import ThreadPoolExecutor
        from chemresolver.sources import OpsinSource

        TABLE = {"ethanol": "CCO", "benzene": "c1ccccc1",
                 "propan-2-ol": "CC(C)O"}

        def fake_opsin(name, tmp_fpath=None, **kw):
            # write-then-read through the temp file, as py2opsin does
            with open(tmp_fpath, "w") as fh:
                fh.write(TABLE[name])
            import time
            time.sleep(0.001)
            with open(tmp_fpath) as fh:
                return fh.read()

        src = OpsinSource()
        monkeypatch.setattr(src, "available", True)
        monkeypatch.setattr(src, "_fn", fake_opsin)

        names = list(TABLE) * 8
        with ThreadPoolExecutor(8) as ex:
            results = list(ex.map(src, names))

        for name, r in zip(names, results):
            assert r.smiles == TABLE[name], f"{name} got another query's answer"

    def test_older_py2opsin_without_tmp_fpath_still_works(self, monkeypatch):
        from chemresolver.sources import OpsinSource

        def old_opsin(name):          # no tmp_fpath parameter
            return "CCO"

        src = OpsinSource()
        monkeypatch.setattr(src, "available", True)
        monkeypatch.setattr(src, "_fn", old_opsin)
        assert src("ethanol").status == "OK"


class TestSourceAvailabilityIsExplained:
    """An unavailable source must say why, not vanish from the results.

    A silently absent source is worse than a loud one: the run still looks
    healthy, just with one fewer opinion behind every verdict, so a missing
    dependency masquerades as agreement between the sources that did answer.
    """

    def test_reason_is_recorded_and_actionable(self, monkeypatch):
        import builtins
        from chemresolver import sources as S

        real_import = builtins.__import__

        def no_py2opsin(name, *a, **k):
            if name == "py2opsin":
                raise ImportError("No module named 'py2opsin'")
            return real_import(name, *a, **k)

        monkeypatch.setattr(builtins, "__import__", no_py2opsin)
        src = S.OpsinSource()
        monkeypatch.undo()

        assert src.available is False
        assert src.unavailable_reason
        assert "pip install" in src.unavailable_reason
        r = src("ethanol")
        assert r.status == "error"
        assert "pip install" in r.error


CAFFEINE_D9_OPSIN = ("N1(C([2H])([2H])[2H])C(=O)N(C([2H])([2H])[2H])C=2N=C("
                     "N(C([2H])[2H])C2C1=O)[2H]")


class TestIsotopeLabelPlacement:
    """OPSIN derives a label position from the name; PubChem looks up a reagent.

    Given 'Caffeine-d9', OPSIN distributes nine deuteriums by its own rule
    (eight on sp3 carbons, one on the aromatic C8) giving
    RYYVLZVUVIJVGH-CNEGHGOSSA-N. The reagent actually sold as caffeine-d9 is
    the trimethyl-d9, RYYVLZVUVIJVGH-GQALSZNTSA-N. Same formula, same exact
    mass, different compound - so a registry lookup must outrank a derivation
    whenever the name carries a label.
    """

    def test_the_two_structures_really_do_differ(self):
        from chemresolver.standardize import standardize
        a = standardize(CAFFEINE_D9_OPSIN)
        b = standardize(CAFFEINE_D9)
        assert a.inchikey != b.inchikey
        assert a.skeleton == b.skeleton          # same connectivity
        assert a.formula == b.formula            # same formula
        assert abs(a.exact_mass - b.exact_mass) < 1e-6   # same mass

    def test_pubchem_outranks_opsin_for_labelled_names(self):
        r = reconcile("Caffeine-d9", [resp("opsin", CAFFEINE_D9_OPSIN),
                                      resp("pubchem", CAFFEINE_D9)])
        assert r.reported_by == "pubchem", "registry must beat derivation"
        assert r.inchikey == "RYYVLZVUVIJVGH-GQALSZNTSA-N"

    def test_opsin_still_outranks_pubchem_for_unlabelled_names(self):
        """The flip must apply only to labelled queries."""
        r = reconcile("L-Alanine", [resp("pubchem", DL_ALA),
                                    resp("opsin", L_ALA)])
        assert r.reported_by == "opsin"

    def test_placement_conflict_is_isotopic_not_stereochemical(self):
        r = reconcile("Caffeine-d9", [resp("opsin", CAFFEINE_D9_OPSIN),
                                      resp("pubchem", CAFFEINE_D9)])
        assert r.status == "isotope_ambiguous"
        assert any("positions" in n for n in r.notes)

    def test_count_conflict_still_reported_as_such(self):
        """One source dropping the label entirely is a different problem."""
        r = reconcile("Caffeine-d9", [resp("pubchem", CAFFEINE_D9),
                                      resp("cir", CAFFEINE)])
        assert r.status == "isotope_ambiguous"
        assert any("unlabelled form" in n for n in r.notes)


class TestSourceDeclaredAmbiguity:
    """OPSIN says when a name does not determine the structure it returned.

    `nameAppearsToBeAmbiguous()` fires for names like 'Caffeine-d9', where the
    label gives a count but no positions. The CLI emits APPEARS_AMBIGUOUS on
    stderr by default and py2opsin re-raises it as a warning - so the signal is
    freely available and was previously being discarded, both by this package
    (which suppressed the warning) and, as far as we can tell, by every other
    consumer. A first-party admission needs no corroboration, so one source is
    enough to flag the result.
    """

    def test_ambiguity_message_is_parsed(self):
        from chemresolver.sources import OpsinSource
        msg = ("OPSIN raised the following error(s) while parsing:\n"
               " > APPEARS_AMBIGUOUS: Position of hydrogen isotope on caffein")
        assert OpsinSource._ambiguity(msg) == "Position of hydrogen isotope on caffein"

    def test_unparsable_noise_is_not_mistaken_for_ambiguity(self):
        from chemresolver.sources import OpsinSource
        msg = (" > Aspirin is unparsable due to the following being "
               "uninterpretable: Aspirin")
        assert OpsinSource._ambiguity(msg) is None
        assert OpsinSource._ambiguity("") is None

    def test_single_source_ambiguity_flags_the_result(self):
        """No second source needs to disagree."""
        r = reconcile("Caffeine-d9", [
            SourceResponse("opsin", "Caffeine-d9", "OK", smiles=CAFFEINE_D9,
                           payload={"appears_ambiguous": True,
                                    "ambiguity_reason": "Position of hydrogen isotope"})])
        assert r.status == "isotope_ambiguous"
        assert r.confidence == "low"
        assert any("underdetermined" in n for n in r.notes)

    def test_unlabelled_ambiguity_reads_as_stereo(self):
        r = reconcile("some name", [
            SourceResponse("opsin", "some name", "OK", smiles=L_ALA,
                           payload={"appears_ambiguous": True})])
        assert r.status == "stereo_ambiguous"

    def test_no_ambiguity_flag_leaves_verdict_alone(self):
        r = reconcile("Caffeine-d9", [resp("opsin", CAFFEINE_D9)])
        assert r.status == "exact"

    def test_source_disagreement_still_takes_precedence(self):
        """A concrete conflict is more informative than a self-declaration."""
        r = reconcile("Caffeine-d9", [
            SourceResponse("opsin", "x", "OK", smiles=CAFFEINE_D9_OPSIN,
                           payload={"appears_ambiguous": True}),
            resp("pubchem", CAFFEINE_D9)])
        assert r.status == "isotope_ambiguous"
        assert any("positions" in n for n in r.notes)


MENTHOL_FLAT = "C1(CC(C(CC1)C(C)C)O)C"          # OPSIN, (-) ignored
MENTHOL_STEREO = "C[C@@H]1CC[C@H](C(C)C)[C@@H](O)C1"
BUTANOL_R = "C[C@H](CC)O"


class TestStereochemistryIgnored:
    """OPSIN drops (+)/(-) optical rotation descriptors and says so.

    The relationship between optical rotation and absolute configuration is not
    algorithmic, so OPSIN ignores the descriptor and emits
    STEREOCHEMISTRY_IGNORED. Whether that matters depends on the name:
    `(-)-menthol` loses three stereocentres, while `(+)-(R)-2-butanol` is fine
    because the (R) supplies what the (+) could not. The warning alone cannot
    tell them apart; the warning plus the unassigned-stereocentre count can.
    """

    def test_message_is_parsed(self):
        from chemresolver.sources import OpsinSource
        msg = ("STEREOCHEMISTRY_IGNORED: Optical rotation cannot be "
               "algorithmically used to assign stereochemistry. This term was "
               "ignored: (-)-")
        assert "Optical rotation" in OpsinSource._stereo_ignored(msg)
        assert OpsinSource._stereo_ignored("") is None

    def test_not_confused_with_the_ambiguity_warning(self):
        from chemresolver.sources import OpsinSource
        msg = "APPEARS_AMBIGUOUS: Position of hydrogen isotope on caffein"
        assert OpsinSource._stereo_ignored(msg) is None

    def test_load_bearing_descriptor_is_flagged(self):
        """(-)-menthol: the descriptor carried all the stereochemistry."""
        r = reconcile("(-)-menthol", [
            SourceResponse("opsin", "(-)-menthol", "OK", smiles=MENTHOL_FLAT,
                           payload={"stereochemistry_ignored": True,
                                    "stereo_ignored_reason": "Optical rotation ignored"})])
        assert r.status == "stereo_ambiguous"
        assert r.confidence == "low"
        assert any("unassigned" in n for n in r.notes)

    def test_redundant_descriptor_is_not_flagged(self):
        """(+)-(R)-2-butanol: the (R) already fixed the configuration."""
        r = reconcile("(+)-(R)-2-butanol", [
            SourceResponse("opsin", "x", "OK", smiles=BUTANOL_R,
                           payload={"stereochemistry_ignored": True})])
        assert r.status == "exact"

    def test_registry_preferred_when_opsin_declares_a_problem(self):
        """Lowe's advice on dan2097/opsin#332: prefer a database structure."""
        r = reconcile("(-)-menthol", [
            SourceResponse("opsin", "x", "OK", smiles=MENTHOL_FLAT,
                           payload={"stereochemistry_ignored": True}),
            resp("pubchem", MENTHOL_STEREO)])
        assert r.reported_by == "pubchem"
        assert "@" in r.smiles

    def test_opsin_still_wins_when_it_declares_nothing(self):
        r = reconcile("L-Alanine", [resp("cir", DL_ALA), resp("opsin", L_ALA)])
        assert r.reported_by == "opsin"
