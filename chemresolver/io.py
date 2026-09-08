"""
chemresolver.io
===============

CSV input and output.

The output schema is the visible difference between 1.0 and 2.0. Where 1.0
emitted five columns ending in a binary ``OK`` / ``Not found``, 2.0 emits the
evidence behind the verdict: which sources agreed, how much stereochemistry was
left unassigned, whether an isotopic label survived, and when the answer was
retrieved. A row you cannot trust now says so in machine-readable form instead
of looking identical to one you can.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Iterable, Optional

COLUMNS = [
    "Compound_Name",
    "Status",             # exact | stereo_ambiguous | isotope_ambiguous | conflicting | label_failure | not_found | error
    "Confidence",         # high | medium | low | none
    "SMILES",
    "InChIKey",
    "Skeleton",           # InChIKey block 1 - connectivity
    "StereoBlock",        # InChIKey block 2 - stereo + isotopes
    "PubChemID",
    "Formula",
    "ExactMass",
    "StereoElements",
    "UnassignedStereo",
    "LabelStatus",
    "Label",
    "MassShift",
    "ParentInChIKey",
    "ReportedBy",
    "SourcesAgreed",
    "SourcesDisagreed",
    "Notes",
]

_FIELD_MAP = {
    "Compound_Name": "compound_name", "Status": "status",
    "Confidence": "confidence", "SMILES": "smiles", "InChIKey": "inchikey",
    "Skeleton": "skeleton", "StereoBlock": "stereo_block",
    "PubChemID": "pubchem_cid", "Formula": "formula",
    "ExactMass": "exact_mass", "StereoElements": "n_stereo_elements",
    "UnassignedStereo": "n_unassigned_stereo", "LabelStatus": "label_status",
    "Label": "label", "MassShift": "mass_shift",
    "ParentInChIKey": "parent_inchikey", "ReportedBy": "reported_by",
    "SourcesAgreed": "sources_agreed", "SourcesDisagreed": "sources_disagreed",
    "Notes": "notes",
}


def read_names(path: str | Path, column: str = "Compound_Name") -> list[str]:
    """Read compound names from a CSV. Blank rows are skipped."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None or column not in reader.fieldnames:
            raise ValueError(
                f"input must have a '{column}' column; found "
                f"{reader.fieldnames}")
        return [row[column].strip() for row in reader
                if row.get(column) and row[column].strip()]


def _row(res) -> dict:
    out = {}
    for col, attr in _FIELD_MAP.items():
        v = getattr(res, attr, None)
        out[col] = ";".join(v) if isinstance(v, list) else ("" if v is None else v)
    return out


def write_results(results: Iterable, path: str | Path) -> Path:
    """Write resolutions to CSV using the 2.0 schema."""
    p = Path(path)
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in results:
            w.writerow(_row(r))
    return p


def summarize(results) -> dict:
    """Counts by verdict, plus the rows a human should look at."""
    results = list(results)
    counts: dict[str, int] = {}
    for r in results:
        counts[r.status] = counts.get(r.status, 0) + 1

    needs_review = [r.compound_name for r in results
                    if r.status in ("stereo_ambiguous", "isotope_ambiguous",
                                    "conflicting", "label_failure")]
    return {
        "n": len(results),
        "by_status": counts,
        "n_needs_review": len(needs_review),
        "needs_review": needs_review,
        "n_labelled": sum(1 for r in results
                          if r.label_status == "label_confirmed"),
    }


def format_summary(summary: dict) -> str:
    lines = [f"resolved {summary['n']} compound(s)"]
    for status, n in sorted(summary["by_status"].items(),
                            key=lambda kv: -kv[1]):
        lines.append(f"  {status:<18} {n}")
    if summary["n_labelled"]:
        lines.append(f"  {'labels confirmed':<18} {summary['n_labelled']}")
    if summary["n_needs_review"]:
        lines.append(f"\n{summary['n_needs_review']} row(s) need review: "
                     + ", ".join(summary["needs_review"][:10])
                     + (" ..." if summary["n_needs_review"] > 10 else ""))
    return "\n".join(lines)


def resolve_file(input_path: str | Path, output_path: str | Path = "results.csv",
                 *, resolver=None, workers: int = 4,
                 cache_path: Optional[str] = None,
                 quiet: bool = False) -> list:
    """Resolve every name in a CSV and write the results.

    Returns the list of :class:`~chemresolver.resolver.Resolution` objects.
    """
    from .cache import ResolutionCache
    from .resolver import Resolver

    names = read_names(input_path)
    if resolver is None:
        cache = ResolutionCache(cache_path) if cache_path else None
        resolver = Resolver(cache=cache)

    results = resolver.resolve_many(names, workers=workers)
    write_results(results, output_path)

    if not quiet:
        print(format_summary(summarize(results)))
        print(f"\nwrote {output_path}")
    return results
