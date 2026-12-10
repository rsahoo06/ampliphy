import numpy as np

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
	"""Infer an unrooted neighbor-joining tree (Saitou & Nei 1987) in Newick format

	Args:
		names (list[str]): leaf labels, in the same order as the matrix
		matrix (list[list[int]]): symmetrical matrix of pairwise distances

	Returns:
		str: the tree in Newick format, e.g. "((A:1.00,B:2.00):0.50,C:1.00,D:3.00);"
	"""
	n = len(names)
	if n < 3:
		raise ValueError("Need at least 3 sequences to infer a neighbor-joining tree")

	dist = np.array(matrix, dtype=float)
	nodes = list(names)  # Newick string for each current cluster

	while len(nodes) > 3:
		n = len(nodes)
		row_sums = dist.sum(axis=1)
		# Q-matrix: pick the pair whose joining minimises total tree length
		q = (n - 2) * dist - row_sums[:, None] - row_sums[None, :]
		np.fill_diagonal(q, np.inf)
		i, j = np.unravel_index(np.argmin(q), q.shape)

		# branch lengths from i and j to their new parent node
		len_i = 0.5 * dist[i, j] + (row_sums[i] - row_sums[j]) / (2 * (n - 2))
		len_j = dist[i, j] - len_i
		len_i, len_j = max(len_i, 0.0), max(len_j, 0.0)
		new_node = f"({nodes[i]}:{len_i:.2f},{nodes[j]}:{len_j:.2f})"

		# distance from the new node to every other cluster
		new_dist = 0.5 * (dist[i] + dist[j] - dist[i, j])
		keep = [k for k in range(n) if k not in (i, j)]
		dist = np.vstack([
			np.hstack([dist[np.ix_(keep, keep)], new_dist[keep, None]]),
			np.append(new_dist[keep], 0.0),
		])
		nodes = [nodes[k] for k in keep] + [new_node]

	# join the last three clusters at a central node
	d01, d02, d12 = dist[0, 1], dist[0, 2], dist[1, 2]
	lengths = [(d01 + d02 - d12) / 2, (d01 + d12 - d02) / 2, (d02 + d12 - d01) / 2]
	leaves = [f"{node}:{max(length, 0.0):.2f}" for node, length in zip(nodes, lengths)]
	return "(" + ",".join(leaves) + ");"
