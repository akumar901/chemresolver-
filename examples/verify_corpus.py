"""
Verify the corpus against supplier catalogue CAS numbers.

Why CAS and not the name
------------------------
A CAS number identifies a *specific isotopomer*. Caffeine-d9 sold as the
trimethyl-d9 has its own CAS, distinct from any other nonadeuterated caffeine.
So a CAS pins down exactly which reagent a catalogue entry refers to - which
is the one thing the name `Caffeine-d9` does not do.

That makes CAS the ground truth for two separate checks:

1. **Does the name refer to a real product?** If a supplier lists a CAS for it,
   yes. A name with no catalogue entry is a bad test case, not a resolver
   failure.
2. **Is the label in the right place?** Resolve the CAS through PubChem, then
   compare that structure against whatever each source derived from the *name*.
   Where they differ, the CAS-derived structure is the reagent and the other
   is a guess.

Check (2) is what turns "OPSIN puts the deuteriums somewhere else" from an
observation into a verified result.

Filling in the CAS column
-------------------------
Add a ``CAS`` column to ``labelled_standards.csv``. Sources, roughly in order
of how easy they are to search:

- Cambridge Isotope Laboratories - isotope.com
- CDN Isotopes - cdnisotopes.com
- Toronto Research Chemicals - trc-canada.com
- Sigma-Aldrich / Merck - sigmaaldrich.com

Search the compound name, open the product page, and copy the CAS. Record the
supplier and catalogue number too - that is what makes the corpus citable.
Where a supplier lists several isotopomers under one name, take the one your
lab actually buys and note it; that ambiguity is itself the finding.

Leave ``CAS`` blank for anything you cannot find. Blank rows are skipped and
reported separately, so a partly filled corpus still works.

Usage
-----
    python examples/verify_corpus.py
    python examples/verify_corpus.py --input labelled_standards.csv --limit 10
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from collections import Counter
from pathlib import Path
from urllib.parse import quote


def resolve_cas(cas, timeout=15):
    """CAS -> (smiles, cid) via PubChem. Returns (None, None) on any failure."""
    import requests
    url = (f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
           f"{quote(cas, safe='')}/property/SMILES,InChIKey/JSON")
    try:
        r = requests.get(url, timeout=timeout,
                         headers={"User-Agent": "chemresolver/2.0"})
        if r.status_code != 200:
            return None, None
        p = r.json()["PropertyTable"]["Properties"][0]
        return p.get("SMILES"), p.get("CID")
    except Exception:
        return None, None


def main():
    ap = argparse.ArgumentParser(
        description="Verify corpus names and label positions against CAS numbers.")
    default = Path(__file__).parent / "labelled_standards.csv"
    ap.add_argument("--input", default=str(default))
    ap.add_argument("--output", default="corpus_verification.csv")
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()

    from chemresolver import Resolver, ResolutionCache, describe, standardize

    with open(args.input, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if args.limit:
        rows = rows[:args.limit]

    if not rows or "CAS" not in rows[0]:
        sys.exit(
            f"{args.input} has no CAS column.\n\n"
            "Add one and fill it in from a supplier catalogue - see this "
            "script's docstring for where to look. Rows with a blank CAS are "
            "skipped, so you can start with a handful.")

    have_cas = [r for r in rows if (r.get("CAS") or "").strip()]
    no_cas = [r for r in rows if not (r.get("CAS") or "").strip()]
    print(f"{len(have_cas)} row(s) with a CAS, {len(no_cas)} without\n")

    resolver = Resolver(cache=ResolutionCache("verify_cache.sqlite"))
    out = []

    w = min(max((len(r["Compound_Name"]) for r in have_cas), default=10), 24)
    print(f"{'name':<{w}} {'CAS':<14} {'from CAS':<12} {'from name':<12} verdict")
    print("-" * (w + 54))

    for row in have_cas:
        name, cas = row["Compound_Name"], row["CAS"].strip()

        cas_smiles, cid = resolve_cas(cas)
        time.sleep(0.25)

        if not cas_smiles:
            verdict, cas_label, name_label, cas_key, name_key = (
                "CAS not found", "", "", "", "")
        else:
            cas_std = standardize(cas_smiles)
            cas_key = cas_std.inchikey or ""
            cas_label = describe(cas_smiles).label_string or ""

            res = resolver.resolve(name)
            name_key = res.inchikey or ""
            name_label = res.label or ""

            if not name_key:
                verdict = "name unresolved"
            elif cas_key == name_key:
                verdict = "match"
            elif cas_key[:14] == name_key[:14]:
                verdict = ("POSITION DIFFERS" if cas_label == name_label
                           else "label differs")
            else:
                verdict = "different compound"

        print(f"{name[:w]:<{w}} {cas:<14} {cas_label or '-':<12} "
              f"{name_label or '-':<12} {verdict}")

        out.append({
            "Compound_Name": name, "CAS": cas, "PubChem_CID": cid or "",
            "CAS_InChIKey": cas_key, "Name_InChIKey": name_key,
            "CAS_Label": cas_label, "Name_Label": name_label,
            "Verdict": verdict,
            "Supplier": row.get("Supplier", ""),
            "Catalog_No": row.get("Catalog_No", ""),
        })

    if out:
        with open(args.output, "w", newline="", encoding="utf-8") as fh:
            wtr = csv.DictWriter(fh, fieldnames=list(out[0]))
            wtr.writeheader()
            wtr.writerows(out)

    print("\n" + "=" * 66)
    for v, n in Counter(r["Verdict"] for r in out).most_common():
        print(f"  {v:<22} {n}")
    print("=" * 66)

    pos = [r for r in out if r["Verdict"] == "POSITION DIFFERS"]
    if pos:
        print(f"\n{len(pos)} name(s) where the catalogue reagent and the "
              "name-derived structure share\nconnectivity and label count but "
              "differ in label position:\n")
        for r in pos:
            print(f"  {r['Compound_Name']}")
            print(f"    CAS {r['CAS']:<12} -> {r['CAS_InChIKey']}")
            print(f"    name          -> {r['Name_InChIKey']}")
        print("\nThese are the verified cases. The CAS structure is the reagent; "
              "the\nname-derived one is a guess that happens to have the right "
              "formula.")

    if no_cas:
        print(f"\n{len(no_cas)} row(s) still need a CAS:")
        print("  " + ", ".join(r["Compound_Name"] for r in no_cas[:12])
              + (" ..." if len(no_cas) > 12 else ""))

    print(f"\nwrote {args.output}")


if __name__ == "__main__":
    main()
