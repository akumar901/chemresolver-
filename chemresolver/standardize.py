"""
chemresolver.standardize
========================

Structure standardization for comparison, with explicit separation between
lossless and lossy operations.

The central design constraint
-----------------------------
Tautomer canonicalization **destroys stereochemistry**. RDKit will turn
L-alanine (``C[C@@H](N)C(=O)O``) into racemic ``CC(N)C(=O)O`` without warning.
Since chemresolver 2.0 exists to *preserve* stereochemical distinctions, a
tautomer-canonical structure must never be reported to the user as "the
structure". It is computed only as a derived key for equality testing.

Three levels, in increasing order of information loss:

``CLEANUP``     sanitize, normalize functional groups, reionize.
                Lossless. Stereo and isotopes preserved. -> this is REPORTED.

``PARENT``      + strip salts/solvates, neutralize charges.
                Loses counterions and protonation state. Stereo and isotopes
                preserved. Used to decide "same compound, different salt form".

``COMPARISON``  + canonical tautomer.
                LOSSY: may discard stereocentres. Never reported, never
                written to the SMILES column. Used only to decide "are these
                two records the same substance".
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Optional

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize as _std

RDLogger.DisableLog("rdApp.*")

CLEANUP = "cleanup"
PARENT = "parent"
COMPARISON = "comparison"

_LARGEST = _std.LargestFragmentChooser()
_UNCHARGER = _std.Uncharger()
_TAUTOMER = _std.TautomerEnumerator()


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

def _key(mol: Chem.Mol) -> Optional[str]:
    if mol is None:
        return None
    try:
        k = Chem.MolToInchiKey(mol)
        return k or None
    except Exception:
        return None


def _smi(mol: Chem.Mol) -> Optional[str]:
    return Chem.MolToSmiles(mol) if mol is not None else None


def _stereo_centres(mol: Chem.Mol) -> tuple[int, int]:
    """Return (n_stereo_elements, n_unassigned)."""
    if mol is None:
        return (0, 0)
    try:
        si = Chem.FindPotentialStereo(mol)
    except Exception:
        return (0, 0)
    unassigned = sum(
        1 for e in si if e.specified == Chem.StereoSpecified.Unspecified
    )
    return (len(si), unassigned)


def _isotope_count(mol: Chem.Mol) -> int:
    if mol is None:
        return 0
    return sum(1 for a in mol.GetAtoms() if a.GetIsotope() != 0)


def _n_fragments(mol: Chem.Mol) -> int:
    if mol is None:
        return 0
    return len(Chem.GetMolFrags(mol))


def _net_charge(mol: Chem.Mol) -> int:
    if mol is None:
        return 0
    return sum(a.GetFormalCharge() for a in mol.GetAtoms())


# --------------------------------------------------------------------------
# result record
# --------------------------------------------------------------------------

@dataclass
class StandardizationResult:
    """Everything downstream code needs, plus an audit trail of what changed."""

    input_smiles: Optional[str] = None
    ok: bool = False
    error: Optional[str] = None

    # REPORTED structure: lossless cleanup only.
    smiles: Optional[str] = None
    inchikey: Optional[str] = None
    skeleton: Optional[str] = None       # InChIKey block 1 - connectivity
    stereo_block: Optional[str] = None   # InChIKey block 2 - stereo + isotope

    # PARENT: salt-stripped and neutral. Same-compound-different-salt tests.
    parent_smiles: Optional[str] = None
    parent_inchikey: Optional[str] = None

    # COMPARISON: tautomer-canonical. Equality tests ONLY. May lack stereo.
    comparison_key: Optional[str] = None
    comparison_is_lossy: bool = False

    # descriptive
    formula: Optional[str] = None
    exact_mass: Optional[float] = None
    n_fragments: int = 0
    net_charge: int = 0
    n_stereo_elements: int = 0
    n_unassigned_stereo: int = 0
    n_isotopes: int = 0

    changes: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def stereo_fully_specified(self) -> bool:
        return self.n_stereo_elements > 0 and self.n_unassigned_stereo == 0

    @property
    def is_salt(self) -> bool:
        return "salt_stripped" in self.changes

    def to_dict(self) -> dict:
        d = asdict(self)
        d["changes"] = ";".join(self.changes)
        d["warnings"] = ";".join(self.warnings)
        return d


# --------------------------------------------------------------------------
# main entry point
# --------------------------------------------------------------------------

def standardize(smiles: str, level: str = COMPARISON) -> StandardizationResult:
    """Standardize a SMILES string and report exactly what was altered.

    Parameters
    ----------
    smiles
        Input structure.
    level
        ``CLEANUP``, ``PARENT`` or ``COMPARISON`` (default). Higher levels
        populate more fields; the reported ``smiles`` is identical at every
        level because it always comes from the lossless stage.
    """
    res = StandardizationResult(input_smiles=smiles)

    if smiles is None or not str(smiles).strip():
        res.error = "empty input"
        return res

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        res.error = "unparseable SMILES"
        return res

    n_frag_in = _n_fragments(mol)
    charge_in = _net_charge(mol)

    # ---- level 1: lossless cleanup -------------------------------------
    try:
        clean = _std.Cleanup(mol)
    except Exception as exc:
        res.error = f"cleanup failed: {exc}"
        return res

    if _smi(clean) != _smi(mol):
        res.changes.append("normalized")

    res.ok = True
    res.smiles = _smi(clean)
    res.inchikey = _key(clean)
    if res.inchikey and len(res.inchikey) >= 25:
        res.skeleton = res.inchikey[:14]
        res.stereo_block = res.inchikey[15:23]

    res.formula = Chem.rdMolDescriptors.CalcMolFormula(clean)
    res.exact_mass = round(Descriptors.ExactMolWt(clean), 6)
    res.n_fragments = n_frag_in
    res.net_charge = charge_in
    res.n_isotopes = _isotope_count(clean)
    res.n_stereo_elements, res.n_unassigned_stereo = _stereo_centres(clean)

    if res.n_unassigned_stereo:
        res.warnings.append(
            f"{res.n_unassigned_stereo} of {res.n_stereo_elements} stereo "
            "element(s) unassigned - structure is underspecified"
        )

    if level == CLEANUP:
        return res

    # ---- level 2: parent (salt strip + uncharge) ------------------------
    parent = clean
    if n_frag_in > 1:
        parent = _LARGEST.choose(parent)
        res.changes.append("salt_stripped")
    try:
        uncharged = _UNCHARGER.uncharge(parent)
        if _smi(uncharged) != _smi(parent):
            res.changes.append("charge_neutralized")
        parent = uncharged
    except Exception as exc:
        res.warnings.append(f"uncharge failed: {exc}")

    res.parent_smiles = _smi(parent)
    res.parent_inchikey = _key(parent)

    if level == PARENT:
        return res

    # ---- level 3: comparison key (LOSSY - tautomer canonical) -----------
    stereo_before = _stereo_centres(parent)[0] - _stereo_centres(parent)[1]
    iso_before = _isotope_count(parent)

    try:
        canon = _TAUTOMER.Canonicalize(parent)
    except Exception as exc:
        res.warnings.append(f"tautomer canonicalization failed: {exc}")
        res.comparison_key = res.parent_inchikey
        return res

    if _smi(canon) != _smi(parent):
        res.changes.append("tautomer_canonicalized")

    stereo_after = _stereo_centres(canon)[0] - _stereo_centres(canon)[1]
    iso_after = _isotope_count(canon)

    if stereo_after < stereo_before:
        res.comparison_is_lossy = True
        res.warnings.append(
            f"tautomer canonicalization discarded {stereo_before - stereo_after} "
            "assigned stereocentre(s); comparison_key is stereo-blind for this "
            "compound - do not use it to distinguish stereoisomers"
        )
    if iso_after < iso_before:
        res.comparison_is_lossy = True
        res.warnings.append("tautomer canonicalization discarded isotope labels")

    res.comparison_key = _key(canon)
    return res


# --------------------------------------------------------------------------
# comparison
# --------------------------------------------------------------------------

# ordered from strongest to weakest agreement
RELATIONS = [
    "identical",             # same full InChIKey
    "same_salt_parent",      # differ only in counterion / charge state
    "tautomers",             # same substance, different tautomer drawn
    "stereoisomers",         # same skeleton, different stereo/isotope block
    "isotopologues",         # stereoisomer relation caused by isotope labels
    "constitutional_isomers",  # same formula, different connectivity
    "different",
]


def compare(a: str, b: str) -> dict:
    """Classify the relationship between two structures.

    Returns a dict with ``relation`` (one of :data:`RELATIONS`), the two
    standardization results, and ``confident`` - which is ``False`` when a
    lossy comparison key was needed to reach the verdict.
    """
    ra = standardize(a, COMPARISON)
    rb = standardize(b, COMPARISON)

    out = {"a": ra, "b": rb, "relation": "different", "confident": True,
           "notes": []}

    if not (ra.ok and rb.ok):
        out["relation"] = "error"
        out["confident"] = False
        return out

    if ra.inchikey == rb.inchikey:
        out["relation"] = "identical"
        return out

    if ra.parent_inchikey == rb.parent_inchikey:
        out["relation"] = "same_salt_parent"
        out["notes"].append("differ only in counterion or protonation state")
        return out

    # skeleton = connectivity. same skeleton + different block 2 means the
    # difference is stereochemical and/or isotopic.
    if ra.skeleton and ra.skeleton == rb.skeleton:
        if ra.n_isotopes != rb.n_isotopes:
            out["relation"] = "isotopologues"
            out["notes"].append("same skeleton, differing isotope labels")
        else:
            out["relation"] = "stereoisomers"
            out["notes"].append(
                "same connectivity, different stereochemistry - these are NOT "
                "interchangeable"
            )
        return out

    if ra.comparison_key and ra.comparison_key == rb.comparison_key:
        out["relation"] = "tautomers"
        out["confident"] = not (ra.comparison_is_lossy or rb.comparison_is_lossy)
        if not out["confident"]:
            out["notes"].append(
                "verdict rests on a stereo-blind comparison key; these may be "
                "tautomers OR different stereoisomers"
            )
        return out

    if ra.formula == rb.formula:
        out["relation"] = "constitutional_isomers"
        out["notes"].append("same molecular formula, different connectivity")
        return out

    return out
