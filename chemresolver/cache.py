"""
chemresolver.cache
==================

A provenance-recording SQLite cache for name resolution.

The reproducibility problem
---------------------------
CIR and PubChem are living databases. A compound name resolved today may
resolve to a different structure in two years - records get corrected,
stereochemistry gets added, deprecated CIDs get merged. A paper whose methods
say "compound names were resolved using chemresolver" is therefore not
reproducible, because the resolution step has no fixed output.

Caching alone does not fix this; a cache that stores only ``name -> SMILES`` is
just a faster way to be irreproducible. What makes resolution citable is
recording, for every single lookup: which source answered, what it said, and
*when*. That turns a resolution run into a dated, hashable artifact you can
publish next to the paper and that a reader can verify years later.

Three capabilities follow from the provenance table:

``as_of``           replay a run as it stood on a given date, ignoring later
                    rows - point-in-time reproducibility.
``export_lockfile`` emit a hash-stamped JSON record of exactly what resolved to
                    what, suitable for a supplementary file.
``verify_lockfile`` re-resolve and diff against the lockfile, reporting drift
                    per compound.
"""

from __future__ import annotations

import hashlib
import json
import sqlite3
import time
from contextlib import closing
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Iterable, Optional

SCHEMA_VERSION = 1

_SCHEMA = """
CREATE TABLE IF NOT EXISTS meta (
    key   TEXT PRIMARY KEY,
    value TEXT
);

CREATE TABLE IF NOT EXISTS resolutions (
    id               INTEGER PRIMARY KEY AUTOINCREMENT,
    query            TEXT NOT NULL,
    query_type       TEXT NOT NULL DEFAULT 'name',
    source           TEXT NOT NULL,
    source_version   TEXT,
    status           TEXT NOT NULL,
    smiles           TEXT,
    inchikey         TEXT,
    skeleton         TEXT,
    pubchem_cid      INTEGER,
    payload          TEXT,
    retrieved_at     TEXT NOT NULL,
    resolver_version TEXT,
    record_hash      TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_lookup
    ON resolutions (query, query_type, source, retrieved_at DESC);
CREATE INDEX IF NOT EXISTS idx_skeleton   ON resolutions (skeleton);
CREATE INDEX IF NOT EXISTS idx_inchikey   ON resolutions (inchikey);
"""


def _utcnow() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _hash_record(d: dict) -> str:
    """Stable content hash over the chemistry-bearing fields only."""
    material = {k: d.get(k) for k in
                ("query", "query_type", "source", "status", "smiles",
                 "inchikey", "pubchem_cid")}
    blob = json.dumps(material, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(blob.encode()).hexdigest()[:16]


@dataclass
class CachedResolution:
    query: str
    query_type: str
    source: str
    source_version: Optional[str]
    status: str
    smiles: Optional[str]
    inchikey: Optional[str]
    skeleton: Optional[str]
    pubchem_cid: Optional[int]
    payload: dict
    retrieved_at: str
    resolver_version: Optional[str]
    record_hash: str

    @property
    def age_days(self) -> float:
        then = datetime.fromisoformat(self.retrieved_at)
        return (datetime.now(timezone.utc) - then).total_seconds() / 86400.0


class ResolutionCache:
    """SQLite-backed store of resolution events, append-only by design.

    Rows are never overwritten. Re-resolving a name appends a new row, so the
    history of what a source said over time is preserved and drift is
    detectable rather than silently erased.
    """

    def __init__(self, path: str | Path = "chemresolver_cache.sqlite",
                 resolver_version: str = "2.0.0"):
        self.path = str(path)
        self.resolver_version = resolver_version
        with closing(sqlite3.connect(self.path)) as con:
            con.executescript(_SCHEMA)
            con.execute(
                "INSERT OR IGNORE INTO meta (key, value) VALUES (?, ?)",
                ("schema_version", str(SCHEMA_VERSION)))
            con.execute(
                "INSERT OR IGNORE INTO meta (key, value) VALUES (?, ?)",
                ("created_at", _utcnow()))
            con.commit()

    # -- write ----------------------------------------------------------

    def put(self, query: str, source: str, status: str, *,
            query_type: str = "name", smiles: Optional[str] = None,
            inchikey: Optional[str] = None, pubchem_cid: Optional[int] = None,
            source_version: Optional[str] = None,
            payload: Optional[dict] = None,
            retrieved_at: Optional[str] = None) -> str:
        """Append a resolution event. Returns its record hash."""
        rec = {
            "query": query, "query_type": query_type, "source": source,
            "source_version": source_version, "status": status,
            "smiles": smiles, "inchikey": inchikey,
            "skeleton": inchikey[:14] if inchikey else None,
            "pubchem_cid": pubchem_cid,
            "payload": json.dumps(payload or {}, sort_keys=True),
            "retrieved_at": retrieved_at or _utcnow(),
            "resolver_version": self.resolver_version,
        }
        rec["record_hash"] = _hash_record(rec)

        with closing(sqlite3.connect(self.path)) as con:
            con.execute(
                """INSERT INTO resolutions
                   (query, query_type, source, source_version, status, smiles,
                    inchikey, skeleton, pubchem_cid, payload, retrieved_at,
                    resolver_version, record_hash)
                   VALUES (:query, :query_type, :source, :source_version,
                           :status, :smiles, :inchikey, :skeleton,
                           :pubchem_cid, :payload, :retrieved_at,
                           :resolver_version, :record_hash)""", rec)
            con.commit()
        return rec["record_hash"]

    # -- read -----------------------------------------------------------

    def get(self, query: str, source: str, *, query_type: str = "name",
            max_age_days: Optional[float] = None,
            as_of: Optional[str] = None) -> Optional[CachedResolution]:
        """Most recent resolution for a query.

        ``as_of`` (ISO date or datetime) restricts to rows retrieved on or
        before that instant, replaying the cache as it stood then.
        ``max_age_days`` instead rejects rows older than a freshness budget.
        """
        sql = ("SELECT query, query_type, source, source_version, status, "
               "smiles, inchikey, skeleton, pubchem_cid, payload, "
               "retrieved_at, resolver_version, record_hash "
               "FROM resolutions WHERE query=? AND query_type=? AND source=?")
        args: list = [query, query_type, source]
        if as_of:
            sql += " AND retrieved_at <= ?"
            args.append(as_of)
        sql += " ORDER BY retrieved_at DESC, id DESC LIMIT 1"

        with closing(sqlite3.connect(self.path)) as con:
            row = con.execute(sql, args).fetchone()
        if not row:
            return None

        cr = CachedResolution(
            query=row[0], query_type=row[1], source=row[2], source_version=row[3],
            status=row[4], smiles=row[5], inchikey=row[6], skeleton=row[7],
            pubchem_cid=row[8], payload=json.loads(row[9] or "{}"),
            retrieved_at=row[10], resolver_version=row[11], record_hash=row[12],
        )
        if max_age_days is not None and cr.age_days > max_age_days:
            return None
        return cr

    def history(self, query: str, *, query_type: str = "name") -> list[CachedResolution]:
        """Every recorded answer for a query, oldest first - the drift record."""
        with closing(sqlite3.connect(self.path)) as con:
            rows = con.execute(
                "SELECT query, query_type, source, source_version, status, "
                "smiles, inchikey, skeleton, pubchem_cid, payload, "
                "retrieved_at, resolver_version, record_hash "
                "FROM resolutions WHERE query=? AND query_type=? "
                "ORDER BY retrieved_at ASC, id ASC",
                (query, query_type)).fetchall()
        return [CachedResolution(
            query=r[0], query_type=r[1], source=r[2], source_version=r[3],
            status=r[4], smiles=r[5], inchikey=r[6], skeleton=r[7],
            pubchem_cid=r[8], payload=json.loads(r[9] or "{}"),
            retrieved_at=r[10], resolver_version=r[11], record_hash=r[12],
        ) for r in rows]

    def drifted(self) -> list[dict]:
        """Queries where one source has returned more than one distinct answer."""
        with closing(sqlite3.connect(self.path)) as con:
            rows = con.execute(
                """SELECT query, source, COUNT(DISTINCT inchikey) n,
                          GROUP_CONCAT(DISTINCT inchikey)
                   FROM resolutions
                   WHERE inchikey IS NOT NULL
                   GROUP BY query, source HAVING n > 1""").fetchall()
        return [{"query": r[0], "source": r[1], "n_distinct": r[2],
                 "inchikeys": (r[3] or "").split(",")} for r in rows]

    def stats(self) -> dict:
        with closing(sqlite3.connect(self.path)) as con:
            n = con.execute("SELECT COUNT(*) FROM resolutions").fetchone()[0]
            q = con.execute(
                "SELECT COUNT(DISTINCT query) FROM resolutions").fetchone()[0]
            span = con.execute(
                "SELECT MIN(retrieved_at), MAX(retrieved_at) "
                "FROM resolutions").fetchone()
        return {"n_events": n, "n_queries": q,
                "first": span[0], "last": span[1],
                "n_drifted": len(self.drifted())}

    # -- citable artifacts ----------------------------------------------

    def export_lockfile(self, queries: Optional[Iterable[str]] = None,
                        as_of: Optional[str] = None,
                        source_priority: Optional[list[str]] = None) -> dict:
        """Emit a hash-stamped record of resolutions, for publication.

        One entry per query, taking the highest-priority source that answered.
        The ``lockfile_hash`` covers all entries, so any later alteration is
        detectable.
        """
        source_priority = source_priority or ["opsin", "pubchem", "cir"]

        with closing(sqlite3.connect(self.path)) as con:
            if queries is None:
                queries = [r[0] for r in con.execute(
                    "SELECT DISTINCT query FROM resolutions ORDER BY query")]

        entries = []
        for q in sorted(set(queries)):
            best = None
            for src in source_priority:
                cr = self.get(q, src, as_of=as_of)
                if cr and cr.status == "OK":
                    best = cr
                    break
            if best is None:
                for src in source_priority:
                    cr = self.get(q, src, as_of=as_of)
                    if cr:
                        best = cr
                        break
            if best is None:
                entries.append({"query": q, "status": "no record"})
                continue
            entries.append({
                "query": best.query, "source": best.source,
                "source_version": best.source_version, "status": best.status,
                "smiles": best.smiles, "inchikey": best.inchikey,
                "pubchem_cid": best.pubchem_cid,
                "retrieved_at": best.retrieved_at,
                "record_hash": best.record_hash,
            })

        body = json.dumps(entries, sort_keys=True, separators=(",", ":"))
        return {
            "chemresolver_lockfile_version": 1,
            "resolver_version": self.resolver_version,
            "generated_at": _utcnow(),
            "as_of": as_of,
            "n_entries": len(entries),
            "lockfile_hash": hashlib.sha256(body.encode()).hexdigest()[:32],
            "entries": entries,
        }

    @staticmethod
    def write_lockfile(lock: dict, path: str | Path) -> Path:
        p = Path(path)
        p.write_text(json.dumps(lock, indent=2, sort_keys=False))
        return p

    @staticmethod
    def verify_lockfile(lock: dict,
                        resolve_fn: Callable[[str], dict]) -> dict:
        """Re-resolve every entry and diff against the lockfile.

        ``resolve_fn`` takes a query and returns a dict with at least an
        ``inchikey`` key. Reports per-compound drift: agreements, changed
        structures, and entries that no longer resolve at all.
        """
        agree, drift, lost, gained = [], [], [], []

        for e in lock.get("entries", []):
            q = e["query"]
            try:
                now = resolve_fn(q) or {}
            except Exception as exc:
                drift.append({"query": q, "error": str(exc)})
                continue

            old_key, new_key = e.get("inchikey"), now.get("inchikey")
            if old_key and new_key and old_key == new_key:
                agree.append(q)
            elif old_key and not new_key:
                lost.append({"query": q, "was": old_key})
            elif new_key and not old_key:
                gained.append({"query": q, "now": new_key})
            elif old_key != new_key:
                same_skeleton = bool(old_key and new_key
                                     and old_key[:14] == new_key[:14])
                drift.append({
                    "query": q, "was": old_key, "now": new_key,
                    "kind": ("stereo_or_isotope_change" if same_skeleton
                             else "structure_change"),
                })

        n = len(lock.get("entries", []))
        return {
            "n_checked": n,
            "n_agree": len(agree),
            "n_drift": len(drift),
            "n_lost": len(lost),
            "n_gained": len(gained),
            "reproducible": not (drift or lost or gained),
            "drift": drift, "lost": lost, "gained": gained,
            "verified_at": _utcnow(),
            "lockfile_generated_at": lock.get("generated_at"),
        }
