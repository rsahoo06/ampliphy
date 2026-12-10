from ampliphy.phylo import count_differences, distance_matrix, nj_tree, orient_seqs, reverse_complement


def test_reverse_complement():
    assert reverse_complement("AACGTN") == "NACGTT"
    assert reverse_complement("acgR") == "YCGT"


def test_orient_flips_reverse_complemented_sequence():
    ref = "ATGCGTACGTTAGCCGATAGGCTA"
    oriented = orient_seqs([ref, reverse_complement(ref), ref])
    assert oriented == [ref, ref, ref]


def test_distance_matrix_counts_mismatches_and_gaps():
    m = distance_matrix(["ACGTACGT", "ACGTACGT", "ACGAACGT", "ACGTCGT"])
    assert m[0][1] == 0
    assert m[0][2] == 1
    assert m[0][3] == 1
    assert all(m[i][j] == m[j][i] for i in range(4) for j in range(4))
    assert count_differences("AC-T", "ACGA") == 2


def test_nj_tree_newick():
    names = ["A", "B", "C", "D"]
    matrix = [[0, 2, 7, 8], [2, 0, 7, 8], [7, 7, 0, 3], [8, 8, 3, 0]]
    newick = nj_tree(names, matrix)
    assert newick.endswith(";")
    for n in names:
        assert n in newick


def test_nj_recovers_additive_tree_branch_lengths():
    # classic additive example: leaf branch lengths a=2, b=3, c=4, d=2, e=1
    names = ["a", "b", "c", "d", "e"]
    matrix = [
        [0, 5, 9, 9, 8],
        [5, 0, 10, 10, 9],
        [9, 10, 0, 8, 7],
        [9, 10, 8, 0, 3],
        [8, 9, 7, 3, 0],
    ]
    newick = nj_tree(names, matrix)
    for leaf in ["a:2.00", "b:3.00", "c:4.00", "d:2.00", "e:1.00"]:
        assert leaf in newick
    assert "(a:2.00,b:3.00):3.00" in newick  # a and b form a clade 3 from c


def test_nj_needs_three_sequences():
    import pytest

    with pytest.raises(ValueError):
        nj_tree(["a", "b"], [[0, 1], [1, 0]])
