# Changelog

## 2.0.3 — 2026-09

Documentation only; no code changes.

### Fixed

- Quick start showed `resolve("Caffeine-d9")` returning `exact`. Since 2.0.1 it
  returns `isotope_ambiguous`, because OPSIN declares the name underdetermined.
  The example contradicted the behaviour described elsewhere in the same file.
- Install instructions offered `pip install chemresolver`. The package is not on
  PyPI; the section now covers installing from source, and notes that without
  the `[all]` extra there is no OPSIN and therefore none of the ambiguity
  warnings.
- "Notations handled" listed prefix and dual-label forms without distinguishing
  parsing a label from resolving the compound. Those names parse correctly and
  resolve in no source tested, which the benchmark table already showed.
- Citation block pinned the wrong version.

## 2.0.2 — 2026-08

### Added

- `STEREOCHEMISTRY_IGNORED` is now read alongside `APPEARS_AMBIGUOUS`. OPSIN
  drops (+)/(-) optical rotation descriptors, because their relationship to
  absolute configuration is not algorithmic, and warns when it does. Whether
  that matters depends on the name: `(-)-menthol` loses three stereocentres,
  while `(+)-(R)-2-butanol` is unaffected because the (R) supplies what the (+)
  cannot. The warning alone cannot separate the two, so it is combined with the
  unassigned-stereocentre count and only flagged when the descriptor was
  load-bearing.
- A source that declares its own answer underdetermined is now demoted below
  any source that has not, so the reported structure comes from a registry
  where one is available. Both suggestions from Daniel Lowe on
  [dan2097/opsin#332](https://github.com/dan2097/opsin/issues/332).

## 2.0.1 — 2026-08

### Fixed

- **OPSIN's `APPEARS_AMBIGUOUS` warning was being suppressed.** OPSIN detects
  when a name does not determine the structure it returned - `Caffeine-d9`
  gives a deuterium count but no positions - and emits the diagnostic on
  stderr by default, which `py2opsin` re-raises as a `RuntimeWarning`. 2.0.0
  silenced that warning to hide parse noise from trade names, discarding the
  most useful thing OPSIN says about a labelled name. Warnings are now
  captured and the two cases separated.

### Added

- A source declaring its own answer underdetermined now flags the result on
  its own, without needing a second source to disagree: `resolve("Caffeine-d9")`
  returns `isotope_ambiguous` from OPSIN alone. Thanks to Daniel Lowe for
  pointing to `nameAppearsToBeAmbiguous()`
  ([dan2097/opsin#332](https://github.com/dan2097/opsin/issues/332)).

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
  preserves stereodescriptors, so it takes priority over database lookups for
  unlabelled names (see the priority flip under Changed for labelled ones).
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

### Fixed

- **OPSIN results were silently corrupted under `--workers > 1`.** `py2opsin`
  writes its input to a fixed filename (`py2opsin_temp_input.txt`) in the
  working directory and reads it back, so concurrent calls overwrite each
  other. Observed live: `Fumaric acid` returned caffeine's InChIKey skeleton.
  The corruption produces a valid SMILES for the wrong compound, with no
  error. Each call now gets its own temp file, and calls are serialised.
- **PubChem silently stopped returning `IsomericSMILES`.** PUG-REST renamed its
  properties: `SMILES` is now the isomeric form and `ConnectivitySMILES` the
  flat one. The legacy names are still accepted in the request URL but omitted
  from the response, so the client received `200 OK` with the key simply
  absent and reported `Not found` for every compound. Both schemas are now
  requested, stereo-bearing keys preferred, and a connectivity-only fallback is
  flagged `stereo_degraded` rather than passed off as the answer.
- **An unavailable source vanished instead of explaining itself.** A missing
  `py2opsin` left OPSIN silently absent, so runs looked fully corroborated
  while relying on two sources rather than three. Unavailability now carries
  the underlying exception and an install hint.
- Cached rows stored no InChIKey, so every exported lockfile had null keys and
  could never verify.
- Isotopic disagreement between sources was misreported as stereochemical
  disagreement; the two are now distinguished (`isotope_ambiguous`).

The first three were found by running the code against live databases rather
than by review; the last two by running `examples/demo_pipeline.py`.

### Migration from 1.x

`resolve()` now returns an object: `r.inchikey` rather than `r['InChIKey']`.
Code checking `Status == "OK"` should check `r.status == "exact"`, or accept
`("exact", "stereo_ambiguous")` to preserve 1.x behaviour — note that the
latter includes rows 1.x would have reported as clean.

## 1.0.0

Initial release. CIR + PubChem name resolution to InChIKey, SMILES and CID.
