from ampliphy.nw import make_score_matrix, needleman_wunsch


def test_identical_sequences():
    (a, b), score = needleman_wunsch("ACGT", "ACGT", 1, -1, -1)
    assert (a, b) == ("ACGT", "ACGT")
    assert score == 4


def test_gap_is_placed():
    (a, b), score = needleman_wunsch("ACGT", "AGT", 1, -1, -1)
    assert a == "ACGT"
    assert b.replace("-", "") == "AGT"
    assert len(b) == 4
    assert score == 2


def test_alignment_lengths_match_and_score_is_corner():
    seq_a, seq_b = "GATTACA", "GCATGCU"
    matrix = make_score_matrix(seq_a, seq_b, 1, -1, -1)
    (a, b), score = needleman_wunsch(seq_a, seq_b, 1, -1, -1)
    assert len(a) == len(b)
    assert score == matrix[-1][-1] == 0
    assert a.replace("-", "") == seq_a and b.replace("-", "") == seq_b


def test_first_row_and_column_are_gap_penalties():
    matrix = make_score_matrix("AC", "GTA", 1, -1, -2)
    assert matrix[0] == [0, -2, -4, -6]
    assert [row[0] for row in matrix] == [0, -2, -4]
