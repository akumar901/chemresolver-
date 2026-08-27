"""chemresolver - resolve chemical names to identifiers, and report how much to trust the result."""

__version__ = "2.0.1"

from .standardize import (standardize, compare, StandardizationResult,
                          CLEANUP, PARENT, COMPARISON, RELATIONS)
from .isotopes import (describe, audit_label, parse_label_from_name,
                       IsotopeLabel, IsotopeReport, LabelAudit, STATUSES)
from .cache import ResolutionCache, CachedResolution
from .sources import (SourceResponse, OpsinSource, PubChemSource, CirSource,
                      RateLimiter, default_sources)
from .sources_moleculeresolver import (MoleculeResolverSource,
                                       sources_with_moleculeresolver)
from .resolver import Resolver, Resolution, reconcile, resolve, VERDICTS
from .io import read_names, write_results, summarize, format_summary, resolve_file
from .utils import get_test_compounds_path

__all__ = [
    "__version__",
    "standardize", "compare", "StandardizationResult",
    "CLEANUP", "PARENT", "COMPARISON", "RELATIONS",
    "describe", "audit_label", "parse_label_from_name",
    "IsotopeLabel", "IsotopeReport", "LabelAudit", "STATUSES",
    "ResolutionCache", "CachedResolution",
    "SourceResponse", "OpsinSource", "PubChemSource", "CirSource",
    "RateLimiter", "default_sources",
    "MoleculeResolverSource", "sources_with_moleculeresolver",
    "Resolver", "Resolution", "reconcile", "resolve", "VERDICTS",
    "read_names", "write_results", "summarize", "format_summary", "resolve_file",
    "get_test_compounds_path",
]
