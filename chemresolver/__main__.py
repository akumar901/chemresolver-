"""
chemresolver.__main__
=====================

Command line interface.

    chemresolver --test
    chemresolver -i compounds.csv -o results.csv --cache runs.sqlite
    chemresolver -i compounds.csv --as-of 2026-01-01      # replay the past
    chemresolver lockfile --cache runs.sqlite -o resolutions.lock.json
    chemresolver verify   --cache runs.sqlite resolutions.lock.json
    chemresolver audit    "Caffeine-d9" "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
    chemresolver compare  "OC(=O)/C=C/C(=O)O" "OC(=O)/C=C\\\\C(=O)O"
"""

from __future__ import annotations

import argparse
import json
import sys

from . import __version__


def _resolve_cmd(args) -> int:
    from .cache import ResolutionCache
    from .io import resolve_file
    from .resolver import Resolver
    from .utils import get_test_compounds_path

    src = get_test_compounds_path() if args.test else args.input
    if not src:
        print("error: give --input PATH or --test", file=sys.stderr)
        return 2

    cache = ResolutionCache(args.cache) if args.cache else None
    resolver = Resolver(cache=cache, max_age_days=args.max_age,
                        as_of=args.as_of)
    resolve_file(src, args.output, resolver=resolver, workers=args.workers,
                 quiet=args.quiet)

    if args.lockfile and cache is not None:
        lock = cache.export_lockfile(as_of=args.as_of)
        cache.write_lockfile(lock, args.lockfile)
        if not args.quiet:
            print(f"lockfile {args.lockfile}  hash={lock['lockfile_hash']}")
    return 0


def _lockfile_cmd(args) -> int:
    from .cache import ResolutionCache
    cache = ResolutionCache(args.cache)
    lock = cache.export_lockfile(as_of=args.as_of)
    cache.write_lockfile(lock, args.output)
    print(f"wrote {args.output}: {lock['n_entries']} entries, "
          f"hash={lock['lockfile_hash']}")
    return 0


def _verify_cmd(args) -> int:
    from .cache import ResolutionCache
    from .resolver import Resolver

    lock = json.loads(open(args.lockfile).read())
    cache = ResolutionCache(args.cache) if args.cache else None
    resolver = Resolver(cache=cache)

    def resolve_fn(name):
        r = resolver.resolve(name)
        return {"inchikey": r.inchikey}

    rep = ResolutionCache.verify_lockfile(lock, resolve_fn)
    print(f"checked {rep['n_checked']}  agree {rep['n_agree']}  "
          f"drift {rep['n_drift']}  lost {rep['n_lost']}  "
          f"gained {rep['n_gained']}")
    for d in rep["drift"]:
        print(f"  DRIFT {d.get('query')}: {d.get('was')} -> {d.get('now')} "
              f"[{d.get('kind', 'error')}]")
    for l in rep["lost"]:
        print(f"  LOST  {l['query']}: was {l['was']}")
    print("reproducible" if rep["reproducible"] else "NOT reproducible")
    return 0 if rep["reproducible"] else 1


def _audit_cmd(args) -> int:
    from .isotopes import audit_label, describe
    a = audit_label(args.name, args.smiles)
    rep = describe(args.smiles)
    print(f"name      {args.name}")
    print(f"claimed   {','.join(str(x) for x in a.claimed) or '-'}")
    print(f"observed  {rep.label_string or '-'}")
    print(f"status    {a.status}  (ok={a.ok})")
    print(f"parent    {rep.parent_inchikey}")
    if rep.mass_shift:
        print(f"shift     +{rep.mass_shift:.4f} Da")
    print(f"\n{a.message}")
    return 0 if a.ok else 1


def _compare_cmd(args) -> int:
    from .standardize import compare
    c = compare(args.a, args.b)
    print(f"relation   {c['relation']}")
    print(f"confident  {c['confident']}")
    for k in ("a", "b"):
        r = c[k]
        print(f"{k}: {r.inchikey}  unassigned_stereo={r.n_unassigned_stereo} "
              f"isotopes={r.n_isotopes}")
    for n in c["notes"]:
        print(f"note: {n}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="chemresolver",
        description="Resolve chemical names to identifiers, with stereochemical "
                    "and isotopic auditing and recorded provenance.")
    p.add_argument("--version", action="version",
                   version=f"chemresolver {__version__}")
    sub = p.add_subparsers(dest="command")

    # default (resolve) options live on the top-level parser too
    for parser in (p,):
        parser.add_argument("-i", "--input", help="input CSV with a Compound_Name column")
        parser.add_argument("-o", "--output", default="results.csv")
        parser.add_argument("--test", action="store_true",
                            help="run the bundled sample file")
        parser.add_argument("--workers", type=int, default=4)
        parser.add_argument("--cache", help="path to the SQLite provenance cache")
        parser.add_argument("--max-age", type=float, dest="max_age",
                            help="reject cached rows older than N days")
        parser.add_argument("--as-of", dest="as_of",
                            help="replay the cache as of an ISO date")
        parser.add_argument("--lockfile", help="also write a lockfile here")
        parser.add_argument("--quiet", action="store_true")

    lk = sub.add_parser("lockfile", help="export a citable lockfile from a cache")
    lk.add_argument("--cache", required=True)
    lk.add_argument("-o", "--output", default="resolutions.lock.json")
    lk.add_argument("--as-of", dest="as_of")
    lk.set_defaults(func=_lockfile_cmd)

    vf = sub.add_parser("verify", help="re-resolve and diff against a lockfile")
    vf.add_argument("lockfile")
    vf.add_argument("--cache")
    vf.set_defaults(func=_verify_cmd)

    au = sub.add_parser("audit", help="check a structure against the label its name claims")
    au.add_argument("name")
    au.add_argument("smiles")
    au.set_defaults(func=_audit_cmd)

    cp = sub.add_parser("compare", help="classify the relationship between two structures")
    cp.add_argument("a")
    cp.add_argument("b")
    cp.set_defaults(func=_compare_cmd)

    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if getattr(args, "func", None):
        return args.func(args)
    return _resolve_cmd(args)


if __name__ == "__main__":
    raise SystemExit(main())
