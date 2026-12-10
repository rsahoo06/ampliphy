"""ampliphy: marker-gene extraction and phylogeny from assemblies and reads."""
__version__ = "1.0.0"

from .ispcr import ispcr
from .mapping import map_reads_to_ref
from .nw import needleman_wunsch
from .phylo import distance_matrix, nj_tree, orient_seqs, reverse_complement
from .sam import SAM, Read
