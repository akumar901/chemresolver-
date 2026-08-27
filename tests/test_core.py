"""Tests for the chemresolver 2.0 provenance, standardization and isotope modules."""

import json
import tempfile
from pathlib import Path

import pytest

from chemresolver.standardize import standardize, compare, CLEANUP, PARENT, COMPARISON
from chemresolver.isotopes import describe, parse_label_from_name, audit_label
from chemresolver.cache import ResolutionCache

# real structures used throughout
FUMARIC = "OC(=O)/C=C/C(=O)O"
MALEIC = "OC(=O)/C=C\\C(=O)O"
L_ALA = "C[C@@H](N)C(=O)O"
D_ALA = "C[C@H](N)C(=O)O"
DL_ALA = "CC(N)C(=O)O"
CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
CAFFEINE_D9 = "[2H]C([2H])([2H])n1cnc2c1c(=O)n(C([2H])([2H])[2H])c(=O)n2C([2H])([2H])[2H]"
AMLODIPINE = "CCOC(=O)C1=C(COCCN)NC(C)=C(C1c1ccccc1Cl)C(=O)OC"
AMLODIPINE_BESYLATE = AMLODIPINE + ".OS(=O)(=O)c1ccccc1"


# ---------------------------------------------------------------- standardize

class TestStandardize:

    def test_rejects_garbage(self):
        assert standardize("not_a_molecule").error is not None
        assert standardize("").error is not None

    def test_cleanup_preserves_stereo(self):
        """The reported structure must never lose stereochemistry."""
        r = standardize(L_ALA, CLEANUP)
        assert "@" in r.smiles
        assert r.inchikey != standardize(D_ALA, CLEANUP).inchikey

    def test_reported_smiles_identical_across_levels(self):
        """Higher levels add fields; they must not alter the reported structure."""
        keys = {standardize(L_ALA, lvl).inchikey
                for lvl in (CLEANUP, PARENT, COMPARISON)}
        assert len(keys) == 1

    def test_inchikey_blocks_split_correctly(self):
        f, m = standardize(FUMARIC), standardize(MALEIC)
        assert f.skeleton == m.skeleton          # same connectivity
        assert f.stereo_block != m.stereo_block  # different geometry

    def test_unassigned_stereo_is_flagged(self):
        r = standardize(DL_ALA)
        assert r.n_unassigned_stereo == 1
        assert any("underspecified" in w for w in r.warnings)
        assert not r.stereo_fully_specified

    def test_salt_stripping(self):
        r = standardize(AMLODIPINE_BESYLATE, PARENT)
        assert r.is_salt
        assert r.parent_inchikey == standardize(AMLODIPINE, PARENT).parent_inchikey

    def test_tautomer_lossiness_is_detected_not_hidden(self):
        """Known RDKit behaviour: canonicalization racemizes alanine."""
        r = standardize(L_ALA, COMPARISON)
        assert r.comparison_is_lossy
        assert any("stereo-blind" in w for w in r.warnings)


class TestCompare:

    def test_geometric_isomers(self):
        c = compare(FUMARIC, MALEIC)
        assert c["relation"] == "stereoisomers"
        assert c["confident"]

    def test_enantiomers_survive_lossy_key(self):
        """Skeleton check must fire before the stereo-blind key is consulted."""
        c = compare(L_ALA, D_ALA)
        assert c["relation"] == "stereoisomers"
        assert c["confident"]

    def test_identical(self):
        assert compare(CAFFEINE, CAFFEINE)["relation"] == "identical"

    def test_salt_and_free_base_are_not_a_conflict(self):
        assert compare(AMLODIPINE_BESYLATE, AMLODIPINE)["relation"] == "same_salt_parent"

    def test_isotopologues_distinguished_from_stereoisomers(self):
        assert compare(CAFFEINE_D9, CAFFEINE)["relation"] == "isotopologues"

    def test_unrelated(self):
        assert compare(CAFFEINE, FUMARIC)["relation"] == "different"


# ------------------------------------------------------------------ isotopes

class TestIsotopes:

    @pytest.mark.parametrize("name,expected", [
        ("Caffeine-d9", ["D9"]),
        ("caffeine-D9", ["D9"]),
        ("d3-atropine", ["D3"]),
        ("[13C6]-glucose", ["13C6"]),
        ("Glucose-13C6", ["13C6"]),
        ("L-Leucine-15N", ["15N1"]),
        ("Aspirin", []),
    ])
    def test_name_label_parsing(self, name, expected):
        assert [str(l) for l in parse_label_from_name(name)] == expected

    def test_describe_counts_and_parent(self):
        r = describe(CAFFEINE_D9)
        assert r.labelled and r.n_labelled_atoms == 9
        assert r.label_string == "D9"
        # isotope parent must equal the unlabelled compound exactly
        from rdkit import Chem
        assert r.parent_inchikey == Chem.MolToInchiKey(Chem.MolFromSmiles(CAFFEINE))

    def test_mass_shift_is_quantitative(self):
        r = describe(CAFFEINE_D9)
        assert r.mass_shift == pytest.approx(9.0565, abs=1e-3)
        assert r.exact_mass - r.parent_exact_mass == pytest.approx(9.0565, abs=1e-3)

    def test_label_confirmed(self):
        a = audit_label("Caffeine-d9", CAFFEINE_D9)
        assert a.status == "label_confirmed" and a.ok

    def test_label_lost_is_caught(self):
        """The core failure mode: resolver returns the unlabelled analyte."""
        a = audit_label("Caffeine-d9", CAFFEINE)
        assert a.status == "label_lost"
        assert not a.ok

    def test_label_mismatch(self):
        a = audit_label("Caffeine-d9", "[13CH4]")
        assert a.status == "label_mismatch"

    def test_unlabelled_passes(self):
        assert audit_label("Caffeine", CAFFEINE).ok


# --------------------------------------------------------------------- cache

@pytest.fixture
def cache():
    with tempfile.TemporaryDirectory() as d:
        yield ResolutionCache(Path(d) / "c.sqlite")


class TestCache:

    def test_roundtrip(self, cache):
        cache.put("Aspirin", "pubchem", "OK", smiles="CC(=O)Oc1ccccc1C(=O)O",
                  inchikey="BSYNRYMUTXBXSQ-UHFFFAOYSA-N", pubchem_cid=2244)
        got = cache.get("Aspirin", "pubchem")
        assert got.inchikey == "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
        assert got.skeleton == "BSYNRYMUTXBXSQ"
        assert got.pubchem_cid == 2244

    def test_miss_returns_none(self, cache):
        assert cache.get("Nonexistent", "cir") is None

    def test_append_only_keeps_history(self, cache):
        cache.put("X", "cir", "OK", inchikey="AAAAAAAAAAAAAA-UHFFFAOYSA-N",
                  retrieved_at="2024-01-01T00:00:00+00:00")
        cache.put("X", "cir", "OK", inchikey="BBBBBBBBBBBBBB-UHFFFAOYSA-N",
                  retrieved_at="2026-01-01T00:00:00+00:00")
        assert len(cache.history("X")) == 2

    def test_as_of_replays_the_past(self, cache):
        cache.put("X", "cir", "OK", inchikey="AAAAAAAAAAAAAA-UHFFFAOYSA-N",
                  retrieved_at="2024-01-01T00:00:00+00:00")
        cache.put("X", "cir", "OK", inchikey="BBBBBBBBBBBBBB-UHFFFAOYSA-N",
                  retrieved_at="2026-01-01T00:00:00+00:00")
        assert cache.get("X", "cir", as_of="2025-01-01").inchikey.startswith("AAAA")
        assert cache.get("X", "cir").inchikey.startswith("BBBB")

    def test_max_age_rejects_stale(self, cache):
        cache.put("X", "cir", "OK", inchikey="AAAAAAAAAAAAAA-UHFFFAOYSA-N",
                  retrieved_at="2020-01-01T00:00:00+00:00")
        assert cache.get("X", "cir", max_age_days=30) is None
        assert cache.get("X", "cir") is not None

    def test_drift_detection(self, cache):
        cache.put("X", "cir", "OK", inchikey="AAAAAAAAAAAAAA-UHFFFAOYSA-N",
                  retrieved_at="2024-01-01T00:00:00+00:00")
        cache.put("X", "cir", "OK", inchikey="BBBBBBBBBBBBBB-UHFFFAOYSA-N",
                  retrieved_at="2026-01-01T00:00:00+00:00")
        d = cache.drifted()
        assert len(d) == 1 and d[0]["n_distinct"] == 2

    def test_lockfile_is_hash_stamped_and_deterministic(self, cache):
        cache.put("Aspirin", "pubchem", "OK", inchikey="BSYNRYMUTXBXSQ-UHFFFAOYSA-N")
        a = cache.export_lockfile()
        b = cache.export_lockfile()
        assert a["lockfile_hash"] == b["lockfile_hash"]
        assert a["n_entries"] == 1

    def test_lockfile_source_priority(self, cache):
        cache.put("X", "cir", "OK", inchikey="CCCCCCCCCCCCCC-UHFFFAOYSA-N")
        cache.put("X", "opsin", "OK", inchikey="OOOOOOOOOOOOOO-UHFFFAOYSA-N")
        lock = cache.export_lockfile(source_priority=["opsin", "pubchem", "cir"])
        assert lock["entries"][0]["source"] == "opsin"

    def test_verify_clean(self, cache):
        cache.put("Aspirin", "pubchem", "OK", inchikey="BSYNRYMUTXBXSQ-UHFFFAOYSA-N")
        lock = cache.export_lockfile()
        rep = cache.verify_lockfile(
            lock, lambda q: {"inchikey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"})
        assert rep["reproducible"] and rep["n_agree"] == 1

    def test_verify_classifies_stereo_drift_separately(self, cache):
        """Same skeleton, new stereo block = a record gaining stereochemistry."""
        cache.put("X", "cir", "OK", inchikey="VZCYOOQTPOCHFL-UHFFFAOYSA-N")
        lock = cache.export_lockfile()
        rep = cache.verify_lockfile(
            lock, lambda q: {"inchikey": "VZCYOOQTPOCHFL-OWOJBTEDSA-N"})
        assert not rep["reproducible"]
        assert rep["drift"][0]["kind"] == "stereo_or_isotope_change"

    def test_verify_detects_full_structure_change(self, cache):
        cache.put("X", "cir", "OK", inchikey="AAAAAAAAAAAAAA-UHFFFAOYSA-N")
        lock = cache.export_lockfile()
        rep = cache.verify_lockfile(
            lock, lambda q: {"inchikey": "ZZZZZZZZZZZZZZ-UHFFFAOYSA-N"})
        assert rep["drift"][0]["kind"] == "structure_change"

    def test_verify_reports_lost_entries(self, cache):
        cache.put("X", "cir", "OK", inchikey="AAAAAAAAAAAAAA-UHFFFAOYSA-N")
        lock = cache.export_lockfile()
        rep = cache.verify_lockfile(lock, lambda q: {})
        assert rep["n_lost"] == 1

    def test_lockfile_written_to_disk(self, cache, tmp_path):
        cache.put("Aspirin", "pubchem", "OK", inchikey="BSYNRYMUTXBXSQ-UHFFFAOYSA-N")
        p = cache.write_lockfile(cache.export_lockfile(), tmp_path / "l.json")
        assert json.loads(p.read_text())["n_entries"] == 1
