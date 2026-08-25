# Testing chemresolver 2.0 locally

Work through these in order. Steps 1–5 need no network; step 6 is where the
untested code lives, so budget the most time there.

---

## 0. Prerequisites

Python 3.10 or newer. Check:

```bash
python3 --version
```

RDKit ships as a wheel for macOS, Linux and Windows on Python 3.10–3.13, so
`pip install` works — no conda needed.

---

## 1. Set up an isolated environment

Do **not** install into your system Python. If something is broken you want to
be able to delete the whole thing and start over.

```bash
cd ~/Downloads/chemresolver-repo        # wherever you unpacked it

python3 -m venv .venv
source .venv/bin/activate               # Windows: .venv\Scripts\activate

python -m pip install --upgrade pip
```

Your prompt should now be prefixed with `(.venv)`. Everything below assumes
that's active.

---

## 2. Install in editable mode

```bash
pip install -e ".[all]"
```

`[all]` pulls in `py2opsin` and `pytest` alongside the core `rdkit` and
`requests`. Editable mode means your edits take effect without reinstalling.

Confirm:

```bash
python -c "import chemresolver; print(chemresolver.__version__)"
chemresolver --version
```

Both should print `2.0.0`. If the `chemresolver` command isn't found, the venv
isn't active.

---

## 3. Run the test suite

```bash
pytest tests/ -v
```

Expect **65 passing**. All of these are offline — sources are stubbed — so a
failure here is a real bug, not a network problem.

Useful variations:

```bash
pytest tests/ -v -k isotope        # just the isotope tests
pytest tests/ --cov=chemresolver   # coverage, needs pytest-cov (in [all])
pytest tests/ -x                   # stop at first failure
```

---

## 4. Run the demo

```bash
python examples/demo_pipeline.py
```

This is the fastest way to see whether the whole thing behaves. Six sections
print. Check specifically that:

- **Caffeine-d9** comes back `isotope_ambiguous`, with a note saying
  *"cir returned the unlabelled form"*
- **Fumaric acid** and **Maleic acid** get different InChIKeys but the same
  first 14 characters
- Section 5 ends `reproducible: True` with `agree=7`

If section 5 says `agree=0, gained=7`, you're running an older copy — that was
a bug the demo itself caught.

---

## 5. Try the CLI by hand

```bash
# the label audit — the headline feature
chemresolver audit "Caffeine-d9" "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
echo "exit code: $?"      # expect 1 — audit failed, correctly
```

Expected: `status label_lost (ok=False)`. The nonzero exit is deliberate so this
drops into CI or a shell script.

```bash
# structure comparison
chemresolver compare "OC(=O)/C=C/C(=O)O" "OC(=O)/C=C\\C(=O)O"
```

Expected: `relation stereoisomers`, `confident True`.

Note the doubled backslash — in bash, `\\C` inside double quotes becomes the
single `\C` that SMILES needs. In PowerShell use single quotes:
`chemresolver compare 'OC(=O)/C=C/C(=O)O' 'OC(=O)/C=C\C(=O)O'`.

---

## 6. Test the network sources — this is the part that has never run

Everything above uses stubs. `sources.py` was written against the documented
PubChem and CIR API shapes but **has never made a real request**. Test it
directly:

```bash
python -c "
from chemresolver.sources import PubChemSource, CirSource, OpsinSource
for S in (OpsinSource, PubChemSource, CirSource):
    r = S()('Aspirin')
    print(f'{r.source:9} {r.status:10} cid={r.pubchem_cid} {r.smiles}')
"
```

You want three `OK` lines. Things that may need fixing:

- **PubChem returns `Not found` for everything** → the property name in the
  URL has probably changed. Open the URL in a browser and look at the JSON:
  `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/Aspirin/property/IsomericSMILES,InChIKey/JSON`
  If `IsomericSMILES` is gone, fix the URL in `PubChemSource.__call__`.
  **Do not just switch to `CanonicalSMILES`** — that one has no stereochemistry,
  which would silently defeat the point of this package.
- **OPSIN says `py2opsin not installed`** → `pip install py2opsin`. It also
  needs a Java runtime; check with `java -version`. OPSIN is the highest-priority
  source, so without it everything quietly falls back to database lookups.
- **CIR times out** → normal, it goes down often. Retry later before assuming
  the code is wrong.

Then a real end-to-end run:

```bash
chemresolver --test --cache runs.sqlite --lockfile resolutions.lock.json
cat results.csv | head -3
```

The bundled file includes `Caffeine-d9`, `Fumaric acid`/`Maleic acid`,
`Glucose`/`D-Glucose` and `Alanine`/`L-Alanine` precisely because they should
produce *different* verdicts. Read that output carefully — this is the first
time real database answers hit the reconciliation logic, and it's where you'll
learn whether the verdicts are calibrated sensibly or whether everything comes
back `stereo_ambiguous` and the flag becomes noise.

Then check the reproducibility loop:

```bash
chemresolver verify resolutions.lock.json      # should report agreement
sqlite3 runs.sqlite "SELECT query, source, status, retrieved_at FROM resolutions LIMIT 10;"
```

---

## 7. Test the built package

Before publishing, confirm it installs from a wheel and not just from your
source tree — this catches missing package data and bad entry points.

```bash
pip install build
python -m build          # writes dist/*.whl and dist/*.tar.gz

deactivate
python3 -m venv /tmp/fresh
source /tmp/fresh/bin/activate
pip install dist/chemresolver-2.0.0-py3-none-any.whl

chemresolver --version
python -c "
from chemresolver.utils import get_test_compounds_path
import os; print('bundled CSV present:', os.path.exists(get_test_compounds_path()))
"
deactivate
```

That last check matters — if `package-data` were misconfigured, `--test` would
fail only for installed users and never for you.

---

## 8. Try it on your own data

```bash
chemresolver -i your_compounds.csv -o results.csv --cache runs.sqlite --workers 4
```

Input needs a `Compound_Name` column. Start with `--workers 1` on a real list —
if the rate limiter has a problem you'd rather find out on one thread than
eight.

The row that tells you whether this was worth building is any compound where
1.x said `OK` and 2.0 says `stereo_ambiguous`, `isotope_ambiguous` or
`conflicting`. Those are the answers you were previously trusting without
knowing.

---

## Cleanup

```bash
deactivate
rm -rf .venv /tmp/fresh runs.sqlite results.csv resolutions.lock.json dist build
```
