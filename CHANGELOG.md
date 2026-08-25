# Changelog

## 2.0.0 — 2026-08

Version 1.x answered "what is this compound?". This release adds "and how much
should you trust that?" — the motivating observation being that a name resolver's
worst failures are indistinguishable from success.

### Added

**Stereochemical auditing** (`chemresolver.standardize`)
- Three explicit standardization levels: `CLEANUP` (lossless, reported),
  `PARENT` (salt-stripped), `COMPARISON` (tautomer-canonical, lossy).
- `compare()` classifies two structures as identical, same-salt-parent,
  tautomers, stereoisomers, isotopologues, constitutional isomers or different,
  using InChIKey block 1 (connectivity) vs block 2 (stereo + isotopes).
- Unassigned stereocentres counted and surfaced rather than silently accepted.

**Isotope label verification** (`chemresolver.isotopes`)
- `audit_label()` parses the label claimed by a compound *name* and checks it
  against the label present in the resolved *structure*, catching the case
  where a source returns the unlabelled analyte for a labelled query.
- Monoisotopic mass shifts and unlabelled-parent InChIKeys, for MS workflows.

**Provenance and reproducibility** (`chemresolver.cache`)
- Append-only SQLite store recording source, source version and UTC timestamp
  per lookup; failures recorded too.
- `as_of` point-in-time replay and `max_age_days` freshness budgets.
- Hash-stamped lockfiles (`export_lockfile`) and drift verification
  (`verify_lockfile`), distinguishing stereo/isotope changes from structural ones.

**Resolution**
- OPSIN added as a third source; it parses IUPAC names deterministically and
  preserves stereodescriptors, so it takes priority over database lookups.
- Multi-source reconciliation with seven verdicts replacing `OK`/`Not found`.
- Rate limiting enforced inside the sources (PubChem 5 req/s), with bounded
  exponential-backoff retry.
- CLI subcommands: `lockfile`, `verify`, `audit`, `compare`; flags `--cache`,
  `--as-of`, `--max-age`, `--lockfile`.

- `MoleculeResolverSource`, an adapter exposing
  [MoleculeResolver](https://github.com/MoleculeResolver/molecule-resolver) as a
  source backend, so its ten-service coverage can be combined with this
  package's label auditing and provenance. Optional extra:
  `pip install "chemresolver[moleculeresolver]"`.

### Changed

- Output CSV expanded from 5 to 20 columns.
- `Status` vocabulary replaced: `exact`, `stereo_ambiguous`,
  `isotope_ambiguous`, `conflicting`, `label_failure`, `not_found`, `error`.
- `resolve()` returns a `Resolution` object rather than a dict.
- Direct REST calls replace the `cirpy` and `pubchempy` dependencies, so rate
  limiting and version stamping are under this package's control.
- When sources disagree on connectivity, no structure is reported at all.

- Minimum Python raised from 3.9 to 3.10. The `moleculeresolver` extra depends
  on `molecule-resolver`, which requires 3.10+, so on 3.9 the base install
  succeeded while `pip install "chemresolver[all]"` failed with an unhelpful
  resolver error. Python 3.9 reaches end of life in October 2026.

- Source priority now flips for isotopically labelled names. OPSIN normally
  ranks first because it preserves stereodescriptors, but it *derives* label
  positions from the name: given `Caffeine-d9` it returns
  `RYYVLZVUVIJVGH-CNEGHGOSSA-N` (eight deuteriums on sp3 carbons, one on the
  aromatic C8), where the reagent sold under that name is the trimethyl-d9,
  `RYYVLZVUVIJVGH-GQALSZNTSA-N`. Same formula, same exact mass, different
  compound. A registry lookup now outranks a derivation whenever a label is
  claimed.
- New `isotope_ambiguous` sub-case: sources agreeing on the *number* of
  labelled atoms but disagreeing on their *positions* is reported as an
  isotopic conflict rather than a stereochemical one.

### Fixed

Both found by running `examples/demo_pipeline.py`:

- Cached rows stored no InChIKey, so every exported lockfile had null keys and
  could never verify.
- Isotopic disagreement between sources was misreported as stereochemical
  disagreement; the two are now distinguished (`isotope_ambiguous`).

### Migration from 1.x

`resolve()` now returns an object: `r.inchikey` rather than `r['InChIKey']`.
Code checking `Status == "OK"` should check `r.status == "exact"`, or accept
`("exact", "stereo_ambiguous")` to preserve 1.x behaviour — note that the
latter includes rows 1.x would have reported as clean.

## 1.0.0

Initial release. CIR + PubChem name resolution to InChIKey, SMILES and CID.
