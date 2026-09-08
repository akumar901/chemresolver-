"""
chemresolver.isotopes
=====================

Isotope-label handling for stable-isotope-labelled internal standards.

Why this belongs in a name resolver
-----------------------------------
Isotopic substitution lives in InChIKey block 2, alongside stereochemistry::

    RYYVLZVUVIJVGH-UHFFFAOYSA-N   caffeine
    RYYVLZVUVIJVGH-GQALSZNTSA-N   caffeine-d9

Same skeleton, different second block. So an unlabelled hit for a labelled
query is *not* an obvious failure - it looks like a perfectly good result, and
the InChIKey looks perfectly well-formed. It just describes a different
molecule with a different m/z.

That is the failure mode this module exists to catch: name resolution services
frequently drop the label. Asking for "Caffeine-d9" and getting plain caffeine
back with ``Status: OK`` is silent, common, and quietly wrong for anyone doing
quantitative MS.

:func:`audit_label` compares the label *claimed by the name* against the label
*present in the resolved structure* and fails loudly when they disagree.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Optional

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize as _std

RDLogger.DisableLog("rdApp.*")

# mass of the isotope minus mass of the dominant natural isotope, in Da
_MONOISOTOPIC = {
    ("H", 2): 2.014102, ("H", 3): 3.016049,
    ("C", 13): 13.003355, ("C", 14): 14.003242,
    ("N", 15): 15.000109,
    ("O", 17): 16.999132, ("O", 18): 17.999160,
    ("S", 33): 32.971459, ("S", 34): 33.967867,
    ("Cl", 37): 36.965903,
    ("Br", 81): 80.916291,
}
_NATURAL = {
    "H": 1.007825, "C": 12.0, "N": 14.003074, "O": 15.994915,
    "S": 31.972071, "Cl": 34.968853, "Br": 78.918338,
}

# nuclide notations seen in vendor catalogues and supplementary tables
_NUCLIDE_RE = re.compile(
    r"(?:\[)?(?P<mass>\d{1,3})\s*(?P<elem>[A-Z][a-z]?)(?:\])?"
    r"[\s\-_]?(?P<count>\d{1,2})?",
)
_DEUTERIUM_RE = re.compile(r"(?<![A-Za-z0-9])[dD](?P<count>\d{1,2})(?![A-Za-z])")


@dataclass
class IsotopeLabel:
    """A parsed or observed isotopic substitution."""

    element: str
    mass_number: int
    count: int

    def __str__(self) -> str:
        if self.element == "H" and self.mass_number == 2:
            return f"D{self.count}"
        return f"{self.mass_number}{self.element}{self.count}"

    @property
    def mass_shift(self) -> float:
        """Mass added by this substitution relative to natural abundance."""
        heavy = _MONOISOTOPIC.get((self.element, self.mass_number))
        light = _NATURAL.get(self.element)
        if heavy is None or light is None:
            return 0.0
        return (heavy - light) * self.count


@dataclass
class IsotopeReport:
    labelled: bool = False
    labels: list[IsotopeLabel] = field(default_factory=list)
    label_string: Optional[str] = None
    n_labelled_atoms: int = 0
    mass_shift: float = 0.0
    exact_mass: Optional[float] = None
    parent_smiles: Optional[str] = None
    parent_inchikey: Optional[str] = None
    parent_exact_mass: Optional[float] = None
    unknown_nuclides: list[str] = field(default_factory=list)


def describe(mol_or_smiles) -> IsotopeReport:
    """Enumerate the isotopic substitutions present in a structure."""
    mol = (Chem.MolFromSmiles(mol_or_smiles)
           if isinstance(mol_or_smiles, str) else mol_or_smiles)
    rep = IsotopeReport()
    if mol is None:
        return rep

    rep.exact_mass = round(Descriptors.ExactMolWt(mol), 6)

    counts: dict[tuple[str, int], int] = {}
    for atom in mol.GetAtoms():
        iso = atom.GetIsotope()
        if iso:
            counts[(atom.GetSymbol(), iso)] = (
                counts.get((atom.GetSymbol(), iso), 0) + 1
            )

    for (elem, mass), n in sorted(counts.items()):
        if (elem, mass) not in _MONOISOTOPIC:
            rep.unknown_nuclides.append(f"{mass}{elem}")
        rep.labels.append(IsotopeLabel(elem, mass, n))

    rep.labelled = bool(rep.labels)
    rep.n_labelled_atoms = sum(l.count for l in rep.labels)
    rep.mass_shift = round(sum(l.mass_shift for l in rep.labels), 6)
    rep.label_string = ",".join(str(l) for l in rep.labels) or None

    try:
        parent = _std.IsotopeParent(mol)
        rep.parent_smiles = Chem.MolToSmiles(parent)
        rep.parent_inchikey = Chem.MolToInchiKey(parent) or None
        rep.parent_exact_mass = round(Descriptors.ExactMolWt(parent), 6)
    except Exception:
        pass

    return rep


def parse_label_from_name(name: str) -> list[IsotopeLabel]:
    """Extract the isotopic label a compound *name* claims to carry.

    Handles the common notations: ``Caffeine-d9``, ``caffeine-D9``,
    ``[13C6]-glucose``, ``Glucose-13C6``, ``L-Leucine-15N``, ``d3-atropine``.
    """
    if not name:
        return []

    labels: dict[tuple[str, int], int] = {}

    for m in _DEUTERIUM_RE.finditer(name):
        labels[("H", 2)] = labels.get(("H", 2), 0) + int(m.group("count"))

    for m in _NUCLIDE_RE.finditer(name):
        elem = m.group("elem")
        mass = int(m.group("mass"))
        if (elem, mass) not in _MONOISOTOPIC:
            continue
        count = int(m.group("count")) if m.group("count") else 1
        labels[(elem, mass)] = labels.get((elem, mass), 0) + count

    return [IsotopeLabel(e, m, c) for (e, m), c in sorted(labels.items())]


@dataclass
class LabelAudit:
    """Verdict on whether a resolved structure matches the label its name claims."""

    name: str
    status: str                     # see STATUSES below
    claimed: list[IsotopeLabel] = field(default_factory=list)
    observed: list[IsotopeLabel] = field(default_factory=list)
    message: str = ""
    parent_inchikey: Optional[str] = None
    mass_shift: float = 0.0

    @property
    def ok(self) -> bool:
        return self.status in ("unlabelled", "label_confirmed")


STATUSES = (
    "unlabelled",          # no label claimed, none found - fine
    "label_confirmed",     # claimed and found, and they agree
    "label_lost",          # name claims a label, structure has none  <- the bug
    "label_mismatch",      # both present, counts or nuclides disagree
    "label_unclaimed",     # structure is labelled but name did not say so
)


def audit_label(name: str, smiles: str) -> LabelAudit:
    """Check a resolved structure against the label its query name claimed.

    This is the guard against a resolver silently returning the unlabelled
    analyte for a labelled internal-standard query.
    """
    claimed = parse_label_from_name(name)
    rep = describe(smiles)
    observed = rep.labels

    audit = LabelAudit(
        name=name, status="unlabelled", claimed=claimed, observed=observed,
        parent_inchikey=rep.parent_inchikey, mass_shift=rep.mass_shift,
    )

    def sig(labels):
        return {(l.element, l.mass_number): l.count for l in labels}

    cs, os_ = sig(claimed), sig(observed)

    if not claimed and not observed:
        audit.message = "no isotopic label claimed or found"
    elif claimed and not observed:
        audit.status = "label_lost"
        audit.message = (
            f"name claims {','.join(str(l) for l in claimed)} but the resolved "
            "structure has no isotopic substitution - the resolver returned the "
            "unlabelled compound. Do not use this structure for a labelled "
            "internal standard."
        )
    elif observed and not claimed:
        audit.status = "label_unclaimed"
        audit.message = (
            f"structure carries {rep.label_string} but the name does not "
            "declare a label"
        )
    elif cs == os_:
        audit.status = "label_confirmed"
        audit.message = (
            f"label {rep.label_string} confirmed; "
            f"mass shift +{rep.mass_shift:.4f} Da over unlabelled parent"
        )
    else:
        audit.status = "label_mismatch"
        audit.message = (
            f"name claims {','.join(str(l) for l in claimed)} but structure "
            f"carries {rep.label_string}"
        )

    return audit
