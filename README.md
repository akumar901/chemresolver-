# chemresolver

[![tests](https://github.com/akumar901/chemresolver/actions/workflows/ci.yml/badge.svg)](https://github.com/akumar901/chemresolver/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)

Resolve chemical compound names to **InChIKey**, **SMILES** and **PubChem CID** —
and report how much the answer is worth trusting.

Version 1.x answered *"what is this compound?"*. Version 2.0 answers
*"...and how confident should you be?"* — because for a name resolver the
interesting failures are silent ones. A name that resolves to the wrong
stereoisomer, or to the unlabelled form of a deuterated standard, comes back
looking exactly like a correct answer: valid structure, well-formed InChIKey,
`Status: OK`.

> **Companion package:** [ionresolver](https://github.com/akumar901/ionresolver)
> resolves observed *ions* to identities in mass spectrometry imaging data.
> chemresolver is the same idea one step upstream — both report confidence
> rather than a bare answer.

---

## Relationship to MoleculeResolver

If you need general-purpose structure resolution across many services, use
[**MoleculeResolver**](https://github.com/MoleculeResolver/molecule-resolver)
(Müller, *J. Cheminformatics* 17:117, 2025). It queries ten services, supports
CAS/InChI/InChIKey/formula lookups and batch retrieval, cross-checks sources
against each other, and is well maintained. chemresolver does not try to
replace it and cannot match its coverage.

chemresolver solves a narrower problem: **verifying isotopic labels, and
recording reproducible provenance.**

### Measured behaviour on labelled names

A 50-name corpus (46 labelled internal standards, 4 unlabelled controls,
ten notation families) ships as `examples/labelled_standards.csv`:

```bash
python examples/compare_mr.py          # writes label_benchmark.csv
```

Results (2026-08, `molecule-resolver` 0.5.4, eight of its ten services -
`cas_registry` and `chemeo` need API tokens):

| Notation | n | MoleculeResolver kept | chemresolver kept |
|---|---|---|---|
| `Atropine-d3` (suffix-d) | 27 | 24 | **27** |
| `Caffeine-D9` (capitalised) | 2 | 0 | **2** |
| `d3-atropine` (prefix) | 3 | 0 | 0 |
| `[2H9]-caffeine` (bracket) | 1 | 0 | **1** |
| `(2H3)atropine` (paren) | 1 | 0 | 0 |
| `Glucose-13C6` (suffix-13C) | 5 | 4 | **5** |
| `[13C6]-glucose` (bracket-13C) | 1 | 1 | 1 |
| `Glycine-15N` (suffix-15N) | 4 | 4 | 4 |
| `L-Lysine-13C6,15N2` (dual) | 2 | 0 | 0 |
| **total** | **46** | **33 (72%)** | **40 (87%)** |

Neither package produced a phantom label on the four unlabelled controls, and
where both returned a label they always agreed on it.

**The failure *mode* matters more than the rate.** All six chemresolver misses
are `not_found` with no InChIKey - it resolved nothing and said so. All seven
MoleculeResolver-only misses returned a **valid structure with a valid
InChIKey and no label**: `Caffeine-d9`, `Testosterone-d3`, `Tryptophan-d5`,
`Urea-13C` and `[2H9]-caffeine` all came back as the unlabelled analyte,
silently. A gap you can see is a different problem from a wrong number you
ship.

The bracket result (`[2H9]-caffeine`) matches MoleculeResolver's source: its
name normalisation lists `(2H\d+)` and `[2H\d+]` among `prefixes_to_delete`.
Suffix notation is not in that list, which is consistent with it scoring 24/27
there.

**Both packages fail on prefix (`d3-atropine`), parenthesised nuclide
(`(2H3)atropine`) and dual-label (`L-Lysine-13C6,15N2`) notations** - six
names neither could resolve. That is a shared gap, not a differentiator.

**Position disagreement is common, and systematic.** 10 of 46 labelled names
came back `isotope_ambiguous`. Nine of those are *position* disagreements -
the sources agree the compound is labelled and agree on how many atoms are
labelled, but disagree on which ones - and OPSIN is on one side of every one:

| Name | OPSIN | Registry (PubChem/CIR) |
|---|---|---|
| Caffeine-d9 | `RYYVLZVUVIJVGH-CNEGHGOSSA-N` | `RYYVLZVUVIJVGH-GQALSZNTSA-N` |
| Ibuprofen-d3, Morphine-d3, Codeine-d3, Oxycodone-d6, Nicotine-d4, Caffeine-13C3, Testosterone-d3/-D3 | derived placement | registered reagent |

The remaining one (`Urea-13C`) is a count disagreement: CIR returned the
unlabelled compound.

Anchoring those nine against CAS registry numbers sharpens the picture
considerably. Resolving the catalogue CAS for each standard and comparing it
with what OPSIN derives from the *name*:

| Name | CAS | Catalogue reagent | OPSIN's derivation |
|---|---|---|---|
| Caffeine-d9 | 72238-85-8 | `RYYVLZVUVIJVGH-GQALSZNTSA-N` | `-CNEGHGOSSA-N` |
| Ibuprofen-d3 | 121662-14-4 | `HEFNNWSXXWATRW-HPRDVNIFSA-N` | `-NBLLPIBDSA-N` |
| Nicotine-d4 | 350818-69-8 | `SNICXCGAKADSCV-MNYIHESISA-N` | `-ZEDMZQOXSA-N` |
| Morphine-d3 | 67293-88-3 | `BQJCRHHNABKAKU-LLQNGXJRSA-N` | `-NDMJYIPFSA-N` |
| Codeine-d3 | 70420-71-2 | `OROGSEYTTFOCAN-SBGSAQJDSA-N` | `-KCTMSDRGSA-N` |
| Oxycodone-d6 | 152477-91-3 | `BRUQQQPBMZOVGD-UKHJWGAOSA-N` | `-KFJPZYCOSA-N` |
| Caffeine-13C3 | 78072-66-9 | `RYYVLZVUVIJVGH-VMIGTVKRSA-N` | `-OVOVHDMTSA-N` |

**Seven of seven.** Every name OPSIN could parse produced a label placement
differing from the registered reagent - same connectivity, same label count,
same exact mass, different molecule. The 20% figure above is diluted by names
OPSIN cannot parse at all; among names it *can* parse, disagreement was total.

(Testosterone-d3 and -D3 are excluded: OPSIN returns nothing for them. Their
`isotope_ambiguous` verdict came from PubChem and CIR disagreeing with each
other, so placement disagreement is not solely a parser phenomenon.)

#### Supplier confirmation for caffeine-d9

CAS 72238-85-8 is confirmed against supplier catalogues, and those catalogues
state the label positions explicitly rather than leaving them implied:

- Sigma-Aldrich gives the systematic name
  **1,3,7-tris(trideuteriomethyl)purine-2,6-dione** (product 725625)
- CDN Isotopes lists it as **caffeine-d9 (1,3,7-trimethyl-d9)**, catalogue
  CDN-D-5972
- Cambridge Isotope Laboratories follows the same convention on its parallel
  caffeine-(trimethyl-13C3) line, CLM-514

Three trideuteriomethyl groups at N1, N3 and N7. Nine deuteriums, all on the
methyls, **none on C8**. That is `RYYVLZVUVIJVGH-GQALSZNTSA-N`.

OPSIN, given the string `Caffeine-d9`, derives
`RYYVLZVUVIJVGH-CNEGHGOSSA-N`: eight deuteriums on sp3 carbons and one on the
aromatic C8. A chemically valid nonadeuterated caffeine, and not the reagent
anyone sells.

The evidence chain for this compound therefore runs supplier product page ->
systematic name -> structure -> InChIKey, independent of any name-resolution
service. The remaining six rows in the table above are anchored to CAS numbers
taken from PubChem synonym lists; confirming each against a supplier page in
the same way would put them on the same footing.

Reproduce with `python examples/verify_corpus.py` after filling the `CAS`
column.

This is not a bug in OPSIN. Asked for `Caffeine-d9` it produces a chemically
valid nonadeuterated caffeine - eight deuteriums on sp3 carbons and one on the
aromatic C8. It simply is not the reagent sold under that name, which is the
trimethyl-d9. Label position is a fact about a purchased material, not
something recoverable from the string `d9`, so a name parser cannot get it
right except by luck.

OPSIN's author confirms this
([dan2097/opsin#332](https://github.com/dan2097/opsin/issues/332)): the
positioning is *"deterministic but ultimately arbitrary as the name is
underspecified."*

#### OPSIN already warns about this, and the warning is thrown away

The more useful half of that answer: OPSIN **detects** the ambiguity and says
so. `nameAppearsToBeAmbiguous()` returns true for `Caffeine-d9`, and the CLI
emits it on stderr by default:

```
$ java -jar opsin-cli-2.9.0.jar names.txt
APPEARS_AMBIGUOUS: Position of hydrogen isotope on caffein
N1(C([2H])([2H])[2H])C(=O)N(C([2H])([2H])[2H])C=2N=C(N(C([2H])[2H])C2C1=O)[2H]
```

So the information needed to prevent the error exists at the point of parsing.
It is discarded by the layers in between: `py2opsin` re-raises it as a
`RuntimeWarning` and returns a bare SMILES string, and callers - including
**this package, until v2.0.1** - suppress that warning as parse noise. The
failure is not that a parser guesses silently. It is that the parser says so
and nothing listens.

OPSIN emits a second warning of the same kind. `STEREOCHEMISTRY_IGNORED` fires
when a name carries a (+) or (-) optical rotation descriptor, which OPSIN drops
because its relationship to absolute configuration is not algorithmic. Whether
that matters depends on the name — `(-)-menthol` comes back with all three
stereocentres unassigned, while `(+)-(R)-2-butanol` is correct because the (R)
supplies what the (+) cannot — so chemresolver combines the warning with the
unassigned-stereocentre count and flags only the load-bearing case.

chemresolver now reads both. Because a source declaring its own answer
underdetermined is a first-party admission, no second source has to disagree
before the result is flagged, and that source is demoted below any registry
that has not declared a problem:

```python
>>> resolve("Caffeine-d9").status
'isotope_ambiguous'
# opsin reports its own answer underdetermined by the name:
#   Position of hydrogen isotope on caffein
```

The consequence for anyone building internal-standard lists automatically:
**presence of a label is not correctness of a label**. chemresolver reports
the disagreement, prefers the registry record, and propagates any ambiguity a
source declares.

### What chemresolver adds

**It checks rather than assumes.** Both packages can return the unlabelled
form; only chemresolver compares the label claimed by the *name* against the
label present in the *structure* and reports a mismatch. The failure mode this
guards against is silent - a valid InChIKey for the wrong reagent.

**It checks label *position*, not just presence.** Presence is not
correctness. Given `Caffeine-d9`, OPSIN returns
`RYYVLZVUVIJVGH-CNEGHGOSSA-N` - eight deuteriums on sp3 carbons and one on the
aromatic C8 - while the reagent sold under that name is the trimethyl-d9,
`RYYVLZVUVIJVGH-GQALSZNTSA-N`. Same formula, same exact mass, different
compound. chemresolver detects that disagreement and prefers the registry
record over the derived one.

**Provenance.** Both packages cache, for different reasons.
MoleculeResolver's cache stores `datetime_added` and uses it to *expire and
delete* old rows - a performance cache. chemresolver's is append-only and
never deletes, because the history of what a source said over time is what
makes a resolution citable. Point-in-time replay, hash-stamped lockfiles and
drift verification follow from that.

| | MoleculeResolver | chemresolver 2.0 |
|---|---|---|
| Services | 10 | 3 (+ MoleculeResolver as a backend) |
| Identifier types | name, CAS, SMILES, InChI, InChIKey, formula | name |
| Batch / parallel retrieval | yes | basic |
| Isotope label preserved | usually | usually |
| Label *verified* against the name | — | yes |
| Label *position* cross-checked | — | yes |
| Cache | expiring, performance-oriented | append-only, provenance-oriented |
| Point-in-time replay, lockfiles, drift | — | yes |
| MS outputs (mass shift, unlabelled parent) | — | yes |
| Peer-reviewed | yes | not yet |

**They compose.** MoleculeResolver can be used as a chemresolver source, so you
get its coverage with this package's auditing on top:

```python
from chemresolver import Resolver, ResolutionCache
from chemresolver.sources_moleculeresolver import sources_with_moleculeresolver

r = Resolver(sources=sources_with_moleculeresolver(),
             cache=ResolutionCache("runs.sqlite"))
r.resolve("Caffeine-d9")
```

Requires `pip install molecule-resolver` and a Java runtime.

---

## What's new in 2.0

| | 1.x | 2.0 |
|---|---|---|
| Sources | CIR, PubChem | **+ OPSIN**, cross-checked for agreement |
| Status | `OK` / `Not found` | 7 verdicts incl. `stereo_ambiguous`, `isotope_ambiguous`, `conflicting` |
| Stereochemistry | not considered | unassigned centres counted and flagged |
| Isotope labels | not considered | label parsed from the name and **verified against the structure** |
| Salts / tautomers | spurious conflicts | normalized before comparison |
| Reproducibility | none | SQLite provenance, point-in-time replay, citable lockfiles |
| Output | 5 columns | 20 columns of evidence |

---

## Install

Not yet on PyPI. Install from source:

```bash
git clone https://github.com/akumar901/chemresolver.git
cd chemresolver
python -m venv .venv && source .venv/bin/activate
pip install -e ".[all]"
pytest tests/ -v
```

Requires Python 3.10+. The `[all]` extra pulls in `py2opsin` (which needs a
Java runtime) and `molecule-resolver`. `pip install -e .` alone gives you
PubChem and CIR only — usable, but OPSIN is what makes the ambiguity warnings
described below available at all.

---

## Quick start

```python
from chemresolver import resolve

r = resolve("Caffeine-d9")
r.status            # 'isotope_ambiguous'
r.inchikey          # RYYVLZVUVIJVGH-GQALSZNTSA-N   (the catalogue reagent)
r.reported_by       # 'pubchem'
r.label             # 'D9'
r.mass_shift        # 9.0565  Da over the unlabelled parent
r.parent_inchikey   # RYYVLZVUVIJVGH-UHFFFAOYSA-N
r.notes
# ['sources agree the compound is labelled and on the number of labelled
#   atoms, but disagree on their positions: opsin=RYYVLZVUVIJVGH-CNEGHGOSSA-N,
#   pubchem=RYYVLZVUVIJVGH-GQALSZNTSA-N - same formula and exact mass,
#   different compound',
#  'isotope label D9 confirmed, +9.0565 Da']
```

`isotope_ambiguous` rather than `exact` is the point: the structure returned is
the right one, and the result still says a choice was made. Without OPSIN
installed the same query returns `exact`, because nothing is left to disagree.

If a source returns the unlabelled analyte instead:

```python
r.status        # 'label_failure'
r.confidence    # 'none'
r.notes         # ['name claims D9 but the resolved structure has no isotopic
                #   substitution - the resolver returned the unlabelled compound...']
```

Batch:

```python
from chemresolver import resolve_file
results = resolve_file("compounds.csv", "results.csv", cache_path="runs.sqlite")
```

---

## The three problems 2.0 solves

### 1. Stereochemistry — sources disagree, quietly

The InChIKey is layered: the first 14 characters hash **connectivity**, the
next 8 encode **stereochemistry and isotopes**.

```
VZCYOOQTPOCHFL-OWOJBTEDSA-N   fumaric acid  (E)
VZCYOOQTPOCHFL-UPHRSURJSA-N   maleic acid   (Z)
```

That layering gives an exact, no-machine-learning test. Two candidates sharing
block 1 but differing in block 2 are stereoisomers; differing in block 1 means
different connectivity entirely. So chemresolver queries several sources and
classifies the disagreement rather than picking a winner:

```bash
$ chemresolver compare "OC(=O)/C=C/C(=O)O" "OC(=O)/C=C\\C(=O)O"
relation   stereoisomers
confident  True
note: same connectivity, different stereochemistry - these are NOT interchangeable
```

When sources disagree on **connectivity**, no structure is reported at all —
guessing is how wrong compounds enter datasets.

> **Why not Tanimoto similarity or KNN?** Morgan/ECFP fingerprints ignore
> chirality by default, and even with `useChirality=True` fumaric and maleic
> acid score ≈1.0. Similarity search is built to be blurry about exactly the
> detail being preserved here. Stereochemistry is not a property to predict;
> it is either specified in the name or it isn't. The InChIKey layer test is
> exact where a similarity threshold is a guess.

### 2. Isotope labels — the silent substitution

Isotopic substitution lives in InChIKey block 2 too:

```
RYYVLZVUVIJVGH-UHFFFAOYSA-N   caffeine
RYYVLZVUVIJVGH-GQALSZNTSA-N   caffeine-d9
```

So a resolver asked for `Caffeine-d9` that returns plain caffeine produces a
result that looks completely healthy — and is a different molecule at a
different *m/z*. For anyone quantifying against an internal standard that is a
wrong number, not an error message.

`audit_label()` compares the label the **name** claims against the label the
**structure** carries:

```bash
$ chemresolver audit "Caffeine-d9" "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
claimed   D9
observed  -
status    label_lost  (ok=False)
```

| Status | Meaning |
|---|---|
| `unlabelled` | none claimed, none found |
| `label_confirmed` | agree; mass shift reported |
| `label_lost` | name claims a label, structure has none — **the bug** |
| `label_mismatch` | both present, nuclides or counts disagree |
| `label_unclaimed` | structure labelled, name silent |

Notations *parsed* from a name: `Caffeine-d9`, `Caffeine-D9`, `d3-atropine`,
`[2H9]-caffeine`, `[13C6]-glucose`, `Glucose-13C6`, `L-Leucine-15N`,
`L-Lysine-13C6,15N2`.

Parsing the label is not the same as resolving the compound. Prefix
(`d3-atropine`), parenthesised-nuclide (`(2H3)atropine`) and dual-label
(`L-Lysine-13C6,15N2`) names are read correctly here but resolve in no source
tested, so they come back `not_found` - see the benchmark table above. The
audit is only as useful as the resolution beneath it.

Mass shifts are monoisotopic and quantitative
(D9 = +9.0565 Da, ¹³C₆ = +6.0201 Da), so the output feeds an ion list directly.

### 3. Reproducibility — resolution has no fixed output

CIR and PubChem are living databases. A name resolved today may resolve
differently in two years as records get corrected and stereochemistry added. A
methods section saying *"names were resolved with chemresolver"* is therefore
**not reproducible**.

Caching alone doesn't fix that — a `name → SMILES` cache is just a faster way
to be irreproducible. What fixes it is recording, per lookup: which source
answered, what it said, and *when*. The table is **append-only**, so drift
becomes visible instead of being silently overwritten.

```bash
# resolve, recording provenance, and emit a citable lockfile
chemresolver -i compounds.csv -o results.csv \
             --cache runs.sqlite --lockfile resolutions.lock.json

# replay the run exactly as it stood on a past date
chemresolver -i compounds.csv --cache runs.sqlite --as-of 2026-01-01

# years later, a reader checks whether it still holds
chemresolver verify resolutions.lock.json
```

`verify` distinguishes a record that merely *gained stereochemistry* from one
whose structure changed outright:

```
checked 8  agree 7  drift 1  lost 0  gained 0
  DRIFT Alanine: QNAYBMKLOCPYGJ-UHFFFAOYSA-N -> QNAYBMKLOCPYGJ-UWTATZPHSA-N
        [stereo_or_isotope_change]
NOT reproducible
```

---

## Verdicts

| Status | Meaning | Confidence |
|---|---|---|
| `exact` | sources agree on the full InChIKey | high (≥2 sources) / medium (1) |
| `stereo_ambiguous` | agree on connectivity, not stereochemistry — or centres unassigned | low |
| `isotope_ambiguous` | agree on connectivity, disagree on labelling | low |
| `conflicting` | disagree on connectivity — **no structure reported** | none |
| `label_failure` | name claims a label the structure lacks | none |
| `not_found` | no source resolved the name | none |
| `error` | all sources failed | none |

---

## Output schema

```
Compound_Name, Status, Confidence, SMILES, InChIKey, Skeleton, StereoBlock,
PubChemID, Formula, ExactMass, StereoElements, UnassignedStereo,
LabelStatus, Label, MassShift, ParentInChIKey, ReportedBy,
SourcesAgreed, SourcesDisagreed, Notes
```

`Skeleton` (block 1) is the connectivity hash — safe to join on when
stereochemistry is uncertain. `StereoBlock` (block 2) is not.

---

## CLI

```bash
chemresolver --test                                  # bundled sample file
chemresolver -i in.csv -o out.csv --workers 8        # batch
chemresolver -i in.csv --cache runs.sqlite           # record provenance
chemresolver -i in.csv --as-of 2026-01-01            # point-in-time replay
chemresolver -i in.csv --max-age 90                  # cache freshness budget
chemresolver lockfile --cache runs.sqlite -o r.json  # export lockfile
chemresolver verify r.json                           # check for drift
chemresolver audit "Caffeine-d9" "<smiles>"          # label check
chemresolver compare "<smiles-a>" "<smiles-b>"       # relationship
```

`audit` and `verify` exit non-zero on failure, so they drop into CI.

---

## Design notes

**Tautomer canonicalization destroys stereochemistry.** RDKit turns
`C[C@@H](N)C(=O)O` (L-alanine) into `CC(N)C(=O)O` — racemic, no warning. For a
package whose purpose is preserving stereochemical distinctions, that operation
can never touch the reported structure. Standardization is therefore split into
three levels:

| Level | Operations | Stereo/isotopes | Used for |
|---|---|---|---|
| `CLEANUP` | sanitize, normalize, reionize | preserved | **the reported structure** |
| `PARENT` | + salt strip, uncharge | preserved | salt-form equivalence |
| `COMPARISON` | + canonical tautomer | **may be lost** | equality tests only |

`compare()` checks the InChIKey skeleton *before* consulting the tautomer key,
so L-/D-alanine come back as `stereoisomers, confident=True` even though their
comparison keys are stereo-blind. When a verdict *does* rest on a lossy key,
`confident=False` says so.

**Rate limiting is enforced, not advised.** PubChem's ceiling is 5 requests/s;
since the CLI exposes `--workers`, the limiter lives inside the source rather
than in the caller's good intentions.

---

## Demo

```bash
python examples/demo_pipeline.py
```

Runs entirely offline with stubbed sources — deterministic, and safe in CI. It
walks a simulated LC-MS target list through every verdict, then exports a
lockfile and re-verifies it against a simulated future database state.

---

## Roadmap

- PubChem skeleton search on InChIKey block 1, to enumerate the full
  stereoisomer family when a name is ambiguous
- Fuzzy matching on the **name** side (`Acetylsalicilic acid`) — a spelling
  problem, kept separate from the chemistry
- A test corpus of vendor catalogue names to harden `parse_label_from_name`
  against forms like `Leucine-5,5,5-d3` and `13C6,15N2-lysine`
- HELM / peptide notation input

---

## License

MIT — see [LICENSE](LICENSE).

## Citation

```bibtex
@software{chemresolver,
  author  = {Amar Kumar},
  title   = {chemresolver: name resolution with stereochemical and isotopic auditing},
  year    = {2026},
  url     = {https://github.com/akumar901/chemresolver},
  version = {2.0.3}
}
```
