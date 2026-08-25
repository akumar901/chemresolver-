"""
Benchmark isotope-label handling: chemresolver vs MoleculeResolver.

Reads a corpus of labelled compound names, resolves each through both
packages, and reports where the label survives, where it is dropped, and where
the two disagree - broken down by notation family, so the result is a claim you
can put in a README rather than an anecdote.

Usage
-----
    # bundled 50-name corpus
    python examples/compare_mr.py

    # your own list (needs a Compound_Name column; Notation and
    # Expected_Label columns are used if present)
    python examples/compare_mr.py --input my_standards.csv

    # options
    python examples/compare_mr.py --output results.csv --limit 10 --skip-mr

Requires network access, a Java runtime, and ``pip install molecule-resolver``.
Roughly 5-15 seconds per name, so the full corpus takes several minutes.
Results are cached, so re-running is fast and interrupting is safe.

Reading the output
------------------
The headline number is the **label-dropped rate**: how often a package returns
a structure with no isotopic substitution for a name that plainly claims one.
That failure is silent in both packages - a valid InChIKey for the wrong
reagent - which is why it is worth measuring rather than assuming.

The per-notation table matters more than the total. A package may handle
``Atropine-d3`` perfectly and fail on ``d3-atropine``; one aggregate number
would hide that, and the notation your supplier uses is the one that decides
whether the tool works for you.
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path


def load_corpus(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or "Compound_Name" not in rows[0]:
        sys.exit(f"{path} needs a Compound_Name column")
    return rows


def label_of(smiles, describe):
    if not smiles:
        return None
    try:
        return describe(smiles).label_string
    except Exception:
        return None


def main():
    ap = argparse.ArgumentParser(
        description="Benchmark isotope-label handling across resolvers.")
    default_corpus = Path(__file__).parent / "labelled_standards.csv"
    ap.add_argument("--input", default=str(default_corpus))
    ap.add_argument("--output", default="label_benchmark.csv")
    ap.add_argument("--limit", type=int, help="only the first N names")
    ap.add_argument("--skip-mr", action="store_true",
                    help="chemresolver only (no MoleculeResolver)")
    args = ap.parse_args()

    from chemresolver import describe, ResolutionCache, Resolver

    MR = None
    if not args.skip_mr:
        try:
            from moleculeresolver import MoleculeResolver as MR
        except ImportError:
            print("molecule-resolver not installed; running chemresolver only\n")

    rows = load_corpus(args.input)
    if args.limit:
        rows = rows[:args.limit]

    cache = ResolutionCache("benchmark_cache.sqlite")
    resolver = Resolver(cache=cache)

    results = []
    w = min(max(len(r["Compound_Name"]) for r in rows), 28)
    print(f"{'name':<{w}} {'notation':<14} {'MR':<9} {'CR':<9} "
          f"{'CR status':<18} verdict")
    print("-" * (w + 64))

    mr_ctx = MR() if MR else None
    if mr_ctx is not None:
        mr_ctx.__enter__()

    try:
        for row in rows:
            name = row["Compound_Name"]
            notation = (row.get("Notation") or "unknown").strip()
            expected = (row.get("Expected_Label") or "").strip()

            # --- MoleculeResolver ---
            mr_label, mr_err = None, ""
            if mr_ctx is not None:
                try:
                    m = mr_ctx.find_single_molecule([name], ["name"])
                    mr_label = label_of(
                        getattr(m, "SMILES", None) if m else None, describe)
                except Exception as exc:
                    mr_err = str(exc)[:60]

            # --- chemresolver ---
            cr_key = ""
            try:
                cr = resolver.resolve(name)
                cr_label, cr_status, cr_key = cr.label, cr.status, cr.inchikey or ""
            except Exception as exc:
                cr_label, cr_status = None, f"error: {str(exc)[:24]}"

            claims_label = bool(expected)
            if claims_label:
                mr_dropped = mr_ctx is not None and not mr_label
                cr_dropped = not cr_label
                if mr_dropped and cr_dropped:
                    verdict = "both dropped"
                elif mr_dropped:
                    verdict = "MR dropped"
                elif cr_dropped:
                    verdict = "CR dropped"
                elif mr_ctx is not None and mr_label != cr_label:
                    verdict = "differ"
                else:
                    verdict = "ok"
            else:
                verdict = "phantom label" if (mr_label or cr_label) else "ok"

            print(f"{name[:w]:<{w}} {notation:<14} {str(mr_label):<9} "
                  f"{str(cr_label):<9} {cr_status:<18} {verdict}")

            results.append({
                "Compound_Name": name, "Notation": notation,
                "Expected_Label": expected, "MR_Label": mr_label or "",
                "CR_Label": cr_label or "", "CR_Status": cr_status,
                "CR_InChIKey": cr_key, "Verdict": verdict, "MR_Error": mr_err,
            })
            time.sleep(0.2)
    except KeyboardInterrupt:
        print("\ninterrupted - writing partial results")
    finally:
        if mr_ctx is not None:
            try:
                mr_ctx.__exit__(None, None, None)
            except Exception:
                pass

    if not results:
        sys.exit("no results")

    with open(args.output, "w", newline="", encoding="utf-8") as fh:
        wtr = csv.DictWriter(fh, fieldnames=list(results[0]))
        wtr.writeheader()
        wtr.writerows(results)

    labelled = [r for r in results if r["Expected_Label"]]
    controls = [r for r in results if not r["Expected_Label"]]

    print("\n" + "=" * 72)
    print(f"LABELLED NAMES: {len(labelled)}    CONTROLS: {len(controls)}")
    print("=" * 72)

    def dropped(rs, key):
        n = sum(1 for r in rs if not r[key])
        return n, (100.0 * n / len(rs) if rs else 0.0)

    if mr_ctx is not None:
        n, pct = dropped(labelled, "MR_Label")
        print(f"MoleculeResolver dropped the label: {n}/{len(labelled)} ({pct:.0f}%)")
    n, pct = dropped(labelled, "CR_Label")
    print(f"chemresolver dropped the label:     {n}/{len(labelled)} ({pct:.0f}%)")

    phantom = [r["Compound_Name"] for r in controls
               if r["Verdict"] == "phantom label"]
    if phantom:
        print(f"\nphantom labels on unlabelled controls: {', '.join(phantom)}")

    print("\nBY NOTATION")
    print(f"{'notation':<16} {'n':>3}   {'MR kept':>9}   {'CR kept':>9}")
    by = defaultdict(list)
    for r in labelled:
        by[r["Notation"]].append(r)
    for notation, rs in sorted(by.items()):
        mrk = sum(1 for r in rs if r["MR_Label"])
        crk = sum(1 for r in rs if r["CR_Label"])
        print(f"{notation:<16} {len(rs):>3}   {mrk:>4}/{len(rs):<4}   {crk:>4}/{len(rs):<4}")

    print("\nVERDICTS")
    for v, n in Counter(r["Verdict"] for r in results).most_common():
        print(f"  {v:<16} {n}")

    print(f"\nwrote {args.output}")
    print("\nQuote the per-notation table rather than the headline percentage: "
          "the\nnotation your supplier uses decides whether the tool works for you.")


if __name__ == "__main__":
    main()
