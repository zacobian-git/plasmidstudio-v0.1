"""PlasmidStudio engine -- DNA sequence handling, restriction analysis and maps.

The engine is deliberately dependency-free: everything here runs on the
Python standard library.  That is not purism, it is packaging.  A desktop
build has to carry every dependency into a signed installer, and each one
added is weight in the download and another thing that can break on a lab
machine that has not seen an update in two years.
"""

# Submodules are imported by name so that `plasmid.align` and
# `plasmid.annotate` stay the modules.  Their main functions are called
# `align` and `annotate` too, and re-exporting those here would shadow the
# modules: `from plasmid import align` would hand back a function, and
# `plasmid.align.validate_clone` would raise AttributeError.  Import the
# functions from their own module instead.
from . import (
    align,
    annotate,
    cloning,
    edit,
    io_ab1,
    io_fasta,
    io_genbank,
    io_snapgene,
    mutagenesis,
    orfs,
    primers,
    specificity,
)
from .align import Alignment, CloneReport, Difference, ReadResult, validate_clone
from .annotate import KnownFeature, find_known, load_library_from_genbank
from .cloning import (
    Assembly,
    End,
    gibson,
    golden_gate,
    ligate,
    restriction_fragments,
)
from .digest import Fragment, Site, digest, find_sites, non_cutters, unique_cutters
from .edit import EditResult
from .enzymes import ENZYMES, VALIDATED_AGAINST, Enzyme, common_set
from .features import Feature, Record
from .io_ab1 import Ab1Error, Trace, read_ab1, read_ab1_bytes
from .io_fasta import (
    FastaError,
    looks_like_fasta,
    read_fasta,
    read_fasta_file,
    read_fasta_records,
    write_fasta,
    write_fasta_file,
)
from .io_genbank import read_genbank, read_genbank_file, write_genbank, write_genbank_file
from .io_snapgene import (
    SnapGeneError,
    looks_like_snapgene,
    read_snapgene,
    read_snapgene_file,
)
from .mutagenesis import (
    MutagenesisDesign,
    Mutation,
    design_mutagenesis,
    mutant_record,
)
from .orfs import Orf, find_orfs, longest_orf, orfs_as_features
from .specificity import (
    PairSpecificity,
    PrimingSite,
    Specificity,
    pair_specificity,
    specificity_penalty,
)
from .primers import (
    Conditions,
    Primer,
    PrimerPair,
    TooRepetitive,
    design_primers,
    pcr,
    tm,
)
from .seq import DnaSeq, reverse_complement, translate

__version__ = "0.5.0"

__all__ = [
    "Ab1Error",
    "Alignment",
    "Assembly",
    "CloneReport",
    "Conditions",
    "Difference",
    "FastaError",
    "DnaSeq",
    "EditResult",
    "End",
    "KnownFeature",
    "MutagenesisDesign",
    "Mutation",
    "Orf",
    "Primer",
    "PrimerPair",
    "ReadResult",
    "SnapGeneError",
    "Trace",
    "VALIDATED_AGAINST",
    "align",          # the module
    "annotate",       # the module
    "cloning",        # the module
    "edit",           # the module
    "design_mutagenesis",
    "design_primers",
    "find_known",
    "find_orfs",
    "gibson",
    "golden_gate",
    "ligate",
    "load_library_from_genbank",
    "mutant_record",
    "longest_orf",
    "looks_like_fasta",
    "looks_like_snapgene",
    "orfs_as_features",
    "pcr",
    "TooRepetitive",
    "pair_specificity",
    "specificity_penalty",
    "PairSpecificity",
    "PrimingSite",
    "Specificity",
    "io_ab1",         # the module
    "io_fasta",       # the module
    "io_genbank",     # the module
    "io_snapgene",    # the module
    "mutagenesis",    # the module
    "orfs",           # the module
    "primers",        # the module
    "specificity",    # the module
    "read_ab1",
    "read_ab1_bytes",
    "read_fasta",
    "read_fasta_file",
    "read_fasta_records",
    "restriction_fragments",
    "tm",
    "validate_clone",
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
    "read_genbank",
    "read_genbank_file",
    "read_snapgene",
    "read_snapgene_file",
    "reverse_complement",
    "translate",
    "unique_cutters",
    "write_fasta",
    "write_fasta_file",
    "write_genbank",
    "write_genbank_file",
]
