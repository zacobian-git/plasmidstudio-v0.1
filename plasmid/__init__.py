"""PlasmidStudio engine -- DNA sequence handling, restriction analysis and maps.

The engine is deliberately dependency-free: everything here runs on the
Python standard library.  That is not purism, it is packaging.  A desktop
build has to carry every dependency into a signed installer, and each one
added is weight in the download and another thing that can break on a lab
machine that has not seen an update in two years.
"""

from .digest import Fragment, Site, digest, find_sites, non_cutters, unique_cutters
from .enzymes import ENZYMES, Enzyme, common_set
from .features import Feature, Record
from .seq import DnaSeq, reverse_complement, translate

__version__ = "0.1.0-dev"

__all__ = [
    "DnaSeq",
    "Enzyme",
    "ENZYMES",
    "Feature",
    "Fragment",
    "Record",
    "Site",
    "common_set",
    "digest",
    "find_sites",
    "non_cutters",
    "reverse_complement",
    "translate",
    "unique_cutters",
]
