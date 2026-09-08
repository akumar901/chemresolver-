"""
chemresolver.sources_moleculeresolver
=====================================

Adapter exposing `MoleculeResolver <https://github.com/MoleculeResolver/molecule-resolver>`_
as a chemresolver source backend.

Why depend on it rather than compete with it
--------------------------------------------
MoleculeResolver (Müller, *J. Cheminformatics* 17:117, 2025) already does
multi-service structure resolution well: ten services, batch search, parallel
retrieval, cross-checking, and three years of maintenance behind it.
Reimplementing that badly would help nobody.

What it does *not* do - by deliberate design - is treat an isotopic label as
part of the query. Its name-normalisation step deletes deuterium notation
before searching (``prefixes_to_delete`` contains ``(2H\\d+)`` and ``[2H\\d+]``;
``suffixes_to_delete`` contains ``-d2``), because its goal is to find the base
structure behind a messy name. That is correct for its purpose and wrong for
an internal-standard workflow, where ``Caffeine-d9`` and ``Caffeine`` are
different reagents with different *m/z*.

So the division of labour is clean: MoleculeResolver finds the structure,
chemresolver audits whether that structure is the one the name asked for and
records the provenance of the answer.

Usage
-----
::

    from chemresolver import Resolver
    from chemresolver.sources_moleculeresolver import MoleculeResolverSource

    r = Resolver(sources=[MoleculeResolverSource()], cache=cache)
    r.resolve("Caffeine-d9")      # -> label_failure, because MR strips the label

Requires ``pip install molecule-resolver`` and a Java runtime (it bundles
OPSIN as a jar).

Licence note
------------
MoleculeResolver is MIT licensed, so depending on it - or vendoring parts of it
with attribution - is permitted. Keep its copyright notice with any code you
copy, and cite the paper if you publish.
"""

from __future__ import annotations

from typing import Optional

from .sources import SourceResponse


class MoleculeResolverSource:
    """Wrap MoleculeResolver as a single chemresolver source.

    Parameters
    ----------
    api_keys
        Passed through as ``available_service_API_keys``. Only ``chemeo``
        currently needs one.
    services
        Restrict to specific services, e.g. ``["pubchem", "opsin"]``. ``None``
        uses the MoleculeResolver default set.
    differentiate
        Forwarded to ``differentiate_isomers`` / ``differentiate_tautomers`` /
        ``differentiate_isotopes``. Left at ``True``, which is both the
        MoleculeResolver default and the only setting compatible with
        chemresolver's purpose - turning these off would merge exactly the
        distinctions this package exists to preserve.
    """

    name = "moleculeresolver"

    def __init__(self, api_keys: Optional[dict] = None,
                 services: Optional[list[str]] = None,
                 differentiate: bool = True):
        self.api_keys = api_keys or {}
        self.services = services
        self.differentiate = differentiate
        try:
            import moleculeresolver  # noqa: F401
            self.available = True
            self.version = getattr(moleculeresolver, "__version__",
                                   "molecule-resolver")
        except Exception:
            self.available = False
            self.version = None

    def _kwargs(self) -> dict:
        kw = {
            "available_service_API_keys": self.api_keys,
            "differentiate_isomers": self.differentiate,
            "differentiate_tautomers": self.differentiate,
            "differentiate_isotopes": self.differentiate,
        }
        return kw

    def __call__(self, query: str) -> SourceResponse:
        if not self.available:
            return SourceResponse(self.name, query, "error",
                                  error="molecule-resolver not installed")
        try:
            from moleculeresolver import MoleculeResolver
        except Exception as exc:
            return SourceResponse(self.name, query, "error", error=str(exc))

        try:
            with MoleculeResolver(**self._kwargs()) as mr:
                kw = {"services_to_use": self.services} if self.services else {}
                mol = mr.find_single_molecule([query], ["name"], **kw)
        except TypeError:
            # tolerate signature drift between MoleculeResolver versions
            try:
                with MoleculeResolver(**self._kwargs()) as mr:
                    mol = mr.find_single_molecule([query], ["name"])
            except Exception as exc:
                return SourceResponse(self.name, query, "error", error=str(exc),
                                      source_version=self.version)
        except Exception as exc:
            return SourceResponse(self.name, query, "error", error=str(exc),
                                  source_version=self.version)

        if not mol:
            return SourceResponse(self.name, query, "Not found",
                                  source_version=self.version)

        smiles = getattr(mol, "SMILES", None) or getattr(mol, "smiles", None)
        if not smiles:
            return SourceResponse(self.name, query, "Not found",
                                  source_version=self.version)

        cid = None
        raw_cid = getattr(mol, "CID", None) or getattr(mol, "cid", None)
        try:
            cid = int(raw_cid) if raw_cid is not None else None
        except (TypeError, ValueError):
            cid = None

        payload = {}
        for attr in ("synonyms", "CAS", "identifier", "mode", "service"):
            val = getattr(mol, attr, None)
            if val is not None:
                payload[attr] = str(val)[:500]

        return SourceResponse(self.name, query, "OK", smiles=smiles,
                              pubchem_cid=cid, source_version=self.version,
                              payload=payload)


def sources_with_moleculeresolver(**kw) -> list:
    """OPSIN, then MoleculeResolver, then the direct PubChem/CIR clients.

    OPSIN stays first: it parses IUPAC names deterministically and keeps
    stereodescriptors, and it is the only source that cannot silently return a
    different compound than the one named.
    """
    from .sources import OpsinSource, PubChemSource, CirSource
    return [OpsinSource(), MoleculeResolverSource(**kw),
            PubChemSource(), CirSource()]
