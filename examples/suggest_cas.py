"""
Propose candidate CAS numbers for each corpus name, for a human to confirm.

**This does not fill in the CAS column for you, and must not.** The corpus is
ground truth only because a person checked a real supplier catalogue. If the
CAS were resolved automatically from the name, it would be the same name
resolution that is under test, and the verification would be circular.

What this does instead is narrow the search. It pulls PubChem's synonym list
for each name and extracts anything shaped like a CAS registry number, so
instead of searching a catalogue blind you start with two or three candidates
to confirm or reject.

Three outcomes worth reading carefully:

*One candidate*      likely, but still confirm it on a supplier page - PubChem
                     synonyms include registry numbers for related isotopomers.
*Several candidates* the interesting case. Multiple CAS numbers under one name
                     usually means several isotopomers are sold under it, which
                     is a stronger version of the position finding: the name is
                     underdetermined in the catalogue itself, not merely in the
                     parsers. Record all of them.
*None*               search the supplier directly.

Usage
-----
    python examples/suggest_cas.py                 # whole corpus
    python examples/suggest_cas.py --priority      # only the 9 names the
                                                   # position claim rests on
    python examples/suggest_cas.py --output cas_candidates.csv
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import time
from pathlib import Path
from urllib.parse import quote

# CAS: 2-7 digits, hyphen, 2 digits, hyphen, 1 check digit
CAS_RE = re.compile(r"\b(\d{2,7}-\d{2}-\d)\b")

# the names carrying the position-disagreement claim
PRIORITY = [
    "Caffeine-d9", "Testosterone-d3", "Testosterone-D3", "Ibuprofen-d3",
    "Morphine-d3", "Codeine-d3", "Oxycodone-d6", "Nicotine-d4",
    "Caffeine-13C3",
]

SUPPLIERS = [
    ("Cambridge Isotope Laboratories", "https://www.isotope.com"),
    ("CDN Isotopes", "https://www.cdnisotopes.com"),
    ("Toronto Research Chemicals", "https://www.trc-canada.com"),
    ("Sigma-Aldrich / Merck", "https://www.sigmaaldrich.com"),
]


def cas_check_digit_ok(cas: str) -> bool:
    """CAS numbers carry a checksum; use it to discard malformed matches."""
    digits = cas.replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    total = sum(int(d) * i for i, d in enumerate(reversed(body), start=1))
    return total % 10 == check


def synonyms(name: str, timeout=15):
    import requests
    url = (f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
           f"{quote(name, safe='')}/synonyms/JSON")
    try:
        r = requests.get(url, timeout=timeout,
                         headers={"User-Agent": "chemresolver/2.0"})
        if r.status_code != 200:
            return []
        return r.json()["InformationList"]["Information"][0].get("Synonym", [])
    except Exception:
        return []


def main():
    ap = argparse.ArgumentParser(
        description="Propose candidate CAS numbers for manual confirmation.")
    default = Path(__file__).parent / "labelled_standards.csv"
    ap.add_argument("--input", default=str(default))
    ap.add_argument("--output", default="cas_candidates.csv")
    ap.add_argument("--priority", action="store_true",
                    help="only the names the position claim rests on")
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()

    with open(args.input, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))

    if args.priority:
        rows = [r for r in rows if r["Compound_Name"] in PRIORITY]
    rows = [r for r in rows if not (r.get("CAS") or "").strip()]
    if args.limit:
        rows = rows[:args.limit]

    if not rows:
        sys.exit("nothing to do - every selected row already has a CAS")

    print(f"looking up {len(rows)} name(s)\n")
    out = []
    w = min(max(len(r["Compound_Name"]) for r in rows), 24)

    for row in rows:
        name = row["Compound_Name"]
        syns = synonyms(name)
        time.sleep(0.25)

        found, seen = [], set()
        for s in syns:
            for m in CAS_RE.findall(s):
                if m not in seen and cas_check_digit_ok(m):
                    seen.add(m)
                    found.append(m)

        note = ("CONFIRM - several isotopomers may share this name"
                if len(found) > 1 else
                "confirm on a supplier page" if found else
                "search the supplier directly")
        print(f"{name[:w]:<{w}} {', '.join(found[:4]) or '(none found)':<40} {note}")

        out.append({"Compound_Name": name,
                    "Candidate_CAS": "; ".join(found[:6]),
                    "N_Candidates": len(found),
                    "Action": note})

    with open(args.output, "w", newline="", encoding="utf-8") as fh:
        wtr = csv.DictWriter(fh, fieldnames=list(out[0]))
        wtr.writeheader()
        wtr.writerows(out)

    multi = [r for r in out if r["N_Candidates"] > 1]
    print(f"\nwrote {args.output}")
    if multi:
        print(f"\n{len(multi)} name(s) returned MORE THAN ONE CAS. Check these "
              "first - if a\nsupplier really does sell several isotopomers "
              "under one name, that is a\nstronger result than the parser "
              "disagreement:")
        for r in multi:
            print(f"  {r['Compound_Name']:24} {r['Candidate_CAS']}")

    print("\nConfirm each candidate on a supplier page before using it:")
    for label, url in SUPPLIERS:
        print(f"  {label:32} {url}")
    print("\nThen copy the confirmed CAS, supplier and catalogue number into")
    print(f"{args.input} and run examples/verify_corpus.py")


if __name__ == "__main__":
    main()
