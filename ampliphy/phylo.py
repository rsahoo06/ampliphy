import numpy as np
from biotite.sequence.phylo import neighbor_joining

from .nw import needleman_wunsch


COMPLEMENT = {
	"A": "T", "T": "A", "G": "C", "C": "G",
	"R": "Y", "Y": "R", "S": "S", "W": "W",
	"K": "M", "M": "K", "B": "V", "V": "B",
	"D": "H", "H": "D", "N": "N", "-": "-"
}


def reverse_complement(seq: str) -> str:
	"""Return the reverse complement of a DNA sequence"""
	return "".join([COMPLEMENT.get(base, "N") for base in seq.upper()[::-1]])


def orient_seqs(seqs: list[str], match: int = 1, mismatch: int = -1, gap: int = -1) -> list[str]:
	"""Orient all sequences the same way as the first sequence

	Each sequence (and its reverse complement) is aligned to the first sequence
	with Needleman-Wunsch and whichever orientation scores best is kept.

	Args:
		seqs (list[str]): sequences to orient

	Returns:
		list[str]: sequences in a consistent orientation
	"""
	if len(seqs) == 0:
		return []

	oriented = [seqs[0]]
	for seq in seqs[1:]:
		_, fwd_score = needleman_wunsch(seqs[0], seq, match, mismatch, gap)
		rc_seq = reverse_complement(seq)
		_, rev_score = needleman_wunsch(seqs[0], rc_seq, match, mismatch, gap)
		if rev_score > fwd_score:
			oriented.append(rc_seq)
		else:
			oriented.append(seq)

	return oriented


def count_differences(aln_a: str, aln_b: str) -> int:
	"""Count aligned positions that differ (mismatch or gap = 1 difference)"""
	diffs = 0
	for a, b in zip(aln_a, aln_b):
		if a != b:
			diffs += 1
	return diffs


def distance_matrix(seqs: list[str], match: int = 1, mismatch: int = -1, gap: int = -1) -> list[list[int]]:
	"""Calculate pairwise distances among sequences by aligning each pair with NW

	Args:
		seqs (list[str]): sequences, already in a consistent orientation

	Returns:
		list[list[int]]: symmetrical matrix of pairwise distances
	"""
	n = len(seqs)
	matrix = [[0 for _ in range(n)] for _ in range(n)]
	for i in range(n):
		for j in range(i + 1, n):
			(aln_a, aln_b), _ = needleman_wunsch(seqs[i], seqs[j], match, mismatch, gap)
			dist = count_differences(aln_a, aln_b)
			matrix[i][j] = dist
			matrix[j][i] = dist
	return matrix


def nj_tree(names: list[str], matrix: list[list[int]]) -> str:
	"""Infer a neighbor joining tree and return it in Newick format"""
	distances = np.array(matrix, dtype=float)
	tree = neighbor_joining(distances)
	return tree.to_newick(labels=names, round_distance=2)
