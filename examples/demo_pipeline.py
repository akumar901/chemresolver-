"""
End-to-end demo: an audited resolution run on a simulated LC-MS target list.

Runs entirely offline with stubbed sources, so it is deterministic and safe in
CI. Replace ``STUB_SOURCES`` with ``chemresolver.default_sources()`` to hit the
real CIR / PubChem / OPSIN backends.

The list is built to trigger every verdict:

  Caffeine              all sources agree                -> exact, high
  Caffeine-d9           CIR returns the UNLABELLED form  -> label_failure
  Atropine-d3           label intact, stereo incomplete  -> stereo_ambiguous
  Fumaric / Maleic      geometric isomers                -> exact, kept apart
  L-Alanine             OPSIN keeps stereo, CIR does not -> stereo_ambiguous
  Amlodipine besylate   salt form                        -> exact + salt note
  Bogus compound        nothing resolves                 -> not_found

Run:  python examples/demo_pipeline.py
"""

import tempfile
from pathlib import Path

from chemresolver import (Resolver, ResolutionCache, compare, standardize,
                          summarize, format_summary, write_results)
from chemresolver.sources import SourceResponse

CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
CAFFEINE_D9 = ("[2H]C([2H])([2H])n1cnc2c1c(=O)n(C([2H])([2H])[2H])"
               "c(=O)n2C([2H])([2H])[2H]")
ATROPINE_D3 = "[2H]C([2H])([2H])N1C2CCC1CC(C2)OC(=O)C(CO)c1ccccc1"
FUMARIC = "OC(=O)/C=C/C(=O)O"
MALEIC = r"OC(=O)/C=C\C(=O)O"
L_ALA = "C[C@@H](N)C(=O)O"
DL_ALA = "CC(N)C(=O)O"
AMLODIPINE = "CCOC(=O)C1=C(COCCN)NC(C)=C(C1c1ccccc1Cl)C(=O)OC"
AMLODIPINE_BESYLATE = AMLODIPINE + ".OS(=O)(=O)c1ccccc1"

TARGETS = ["Caffeine", "Caffeine-d9", "Atropine-d3", "Fumaric acid",
           "Maleic acid", "L-Alanine", "Amlodipine besylate", "Bogus compound"]

# OPSIN: offline parser, preserves stereodescriptors, limited synonym coverage
OPSIN_DB = {
    "L-Alanine": L_ALA,
    "Fumaric acid": FUMARIC,
    "Maleic acid": MALEIC,
}

# PubChem: broad coverage, isomeric SMILES
PUBCHEM_DB = {
    "Caffeine": CAFFEINE,
    "Caffeine-d9": CAFFEINE_D9,
    "Atropine-d3": ATROPINE_D3,
    "Fumaric acid": FUMARIC,
    "Maleic acid": MALEIC,
    "L-Alanine": L_ALA,
    "Amlodipine besylate": AMLODIPINE_BESYLATE,
}

# CIR: broadest coverage, but note it drops stereo on alanine and drops the
# isotope label on caffeine-d9 - both real, observed failure modes
CIR_DB = {
    "Caffeine": CAFFEINE,
    "Caffeine-d9": CAFFEINE,        # <-- label silently lost
    "Atropine-d3": ATROPINE_D3,
    "Fumaric acid": FUMARIC,
    "Maleic acid": MALEIC,
    "L-Alanine": DL_ALA,            # <-- stereochemistry silently lost
    "Amlodipine besylate": AMLODIPINE_BESYLATE,
}


class StubSource:
    def __init__(self, name, table, version):
        self.name, self.table, self.version = name, table, version

    def __call__(self, query):
        smi = self.table.get(query)
        if smi is None:
            return SourceResponse(self.name, query, "Not found",
                                  source_version=self.version)
        return SourceResponse(self.name, query, "OK", smiles=smi,
                              source_version=self.version)


STUB_SOURCES = [
    StubSource("opsin", OPSIN_DB, "py2opsin-stub"),
    StubSource("pubchem", PUBCHEM_DB, "PUG-REST-stub"),
    StubSource("cir", CIR_DB, "CIR-stub-2026-08"),
]


def rule(title):
    print("\n" + "=" * 82)
    print(title)
    print("=" * 82)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        cache = ResolutionCache(tmp / "runs.sqlite")
        resolver = Resolver(sources=STUB_SOURCES, cache=cache)

        rule("1. RESOLUTION PASS")
        results = resolver.resolve_many(TARGETS, workers=1)
        w = max(len(t) for t in TARGETS)
        for r in results:
            key = r.inchikey or "-"
            print(f"{r.compound_name:<{w}}  {r.status:<17} {r.confidence:<7} {key}")
            for n in r.notes:
                print(f"{'':<{w}}    - {n}")

        rule("2. SUMMARY")
        print(format_summary(summarize(results)))

        rule("3. RELATIONSHIPS  (what a naive resolver would call conflicts)")
        for a, b, la, lb in [
            (FUMARIC, MALEIC, "fumaric acid", "maleic acid"),
            (AMLODIPINE_BESYLATE, AMLODIPINE, "amlodipine besylate", "amlodipine"),
            (CAFFEINE_D9, CAFFEINE, "caffeine-d9", "caffeine"),
            (L_ALA, DL_ALA, "L-alanine", "alanine (no stereo)"),
        ]:
            c = compare(a, b)
            note = c["notes"][0] if c["notes"] else ""
            print(f"{la:<20} vs {lb:<20} -> {c['relation']:<18} {note}")

        rule("4. PROVENANCE ARTIFACT")
        lock = cache.export_lockfile()
        path = cache.write_lockfile(lock, tmp / "resolutions.lock.json")
        print(f"entries={lock['n_entries']}  hash={lock['lockfile_hash']}")
        print(f"generated_at={lock['generated_at']}")
        print(f"written to {path.name}")

        rule("5. REPRODUCIBILITY CHECK, TWO YEARS LATER")
        print("simulating upstream corrections: alanine gains stereochemistry,")
        print("caffeine-d9 gets its label restored\n")

        future_cir = dict(CIR_DB)
        future_cir["L-Alanine"] = L_ALA
        future_cir["Caffeine-d9"] = CAFFEINE_D9
        future = Resolver(sources=[
            StubSource("opsin", OPSIN_DB, "py2opsin-stub"),
            StubSource("pubchem", PUBCHEM_DB, "PUG-REST-stub"),
            StubSource("cir", future_cir, "CIR-stub-2028-01"),
        ])

        rep = ResolutionCache.verify_lockfile(
            lock, lambda n: {"inchikey": future.resolve(n).inchikey})
        print(f"checked={rep['n_checked']}  agree={rep['n_agree']}  "
              f"drift={rep['n_drift']}  lost={rep['n_lost']}  "
              f"gained={rep['n_gained']}")
        for d in rep["drift"]:
            print(f"  DRIFT {d['query']}: {d['was']} -> {d['now']} [{d['kind']}]")
        for g in rep["gained"]:
            print(f"  GAINED {g['query']}: now {g['now']}")
        print(f"\nreproducible: {rep['reproducible']}")

        rule("6. OUTPUT CSV")
        out = tmp / "results.csv"
        write_results(results, out)
        head = out.read_text().splitlines()
        print(head[0][:150] + " ...")
        for line in head[1:4]:
            print(line[:150] + " ...")
        print(f"\ncache stats: {cache.stats()}")


if __name__ == "__main__":
    main()
