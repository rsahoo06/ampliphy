"""
Needleman-Wunsch global alignment.

Builds a score matrix with linear gap penalties and traces back through it
to recover one optimal alignment.
"""


def make_score_matrix(seq_a: str, seq_b: str, match: int, mismatch: int, gap: int) -> list[list[int]]:
    """Build and fill the score matrix for two sequences."""
    rows = len(seq_a) + 1
    cols = len(seq_b) + 1

    # start with a matrix of zeros
    matrix = [[0] * cols for _ in range(rows)]

    # first column and first row are just gaps all the way
    for i in range(1, rows):
        matrix[i][0] = i * gap
    for j in range(1, cols):
        matrix[0][j] = j * gap

    # fill in the rest of the matrix
    for i in range(1, rows):
        for j in range(1, cols):
            # moving diagonally means the two bases are lined up (match or mismatch)
            if seq_a[i - 1].upper() == seq_b[j - 1].upper():
                diagonal = matrix[i - 1][j - 1] + match
            else:
                diagonal = matrix[i - 1][j - 1] + mismatch
            # moving down means a gap in seq_b, moving right means a gap in seq_a
            up = matrix[i - 1][j] + gap
            left = matrix[i][j - 1] + gap
            matrix[i][j] = max(diagonal, up, left)

    return matrix


def traceback(matrix: list[list[int]], seq_a: str, seq_b: str, match: int, mismatch: int, gap: int) -> tuple[str, str]:
    """Trace back from the bottom right corner to get one optimal alignment."""
    aligned_a = []
    aligned_b = []
    i = len(seq_a)
    j = len(seq_b)

    # keep going until we get back to the top left corner
    while i > 0 or j > 0:
        # check the diagonal first (need i and j both > 0 so we stay in the matrix)
        if i > 0 and j > 0:
            if seq_a[i - 1].upper() == seq_b[j - 1].upper():
                diag_score = match
            else:
                diag_score = mismatch
            if matrix[i][j] == matrix[i - 1][j - 1] + diag_score:
                aligned_a.append(seq_a[i - 1])
                aligned_b.append(seq_b[j - 1])
                i -= 1
                j -= 1
                continue
        # next check if we came from above (gap in seq_b)
        if i > 0 and matrix[i][j] == matrix[i - 1][j] + gap:
            aligned_a.append(seq_a[i - 1])
            aligned_b.append("-")
            i -= 1
        # otherwise we came from the left (gap in seq_a)
        else:
            aligned_a.append("-")
            aligned_b.append(seq_b[j - 1])
            j -= 1

    # we built the alignment backwards so flip it around
    aligned_a.reverse()
    aligned_b.reverse()
    return "".join(aligned_a), "".join(aligned_b)


def needleman_wunsch(seq_a: str, seq_b: str, match: int, mismatch: int, gap: int) -> tuple[tuple[str, str], int]:
    """Globally align two sequences and return ((aligned_a, aligned_b), score)."""
    matrix = make_score_matrix(seq_a, seq_b, match, mismatch, gap)
    aligned_a, aligned_b = traceback(matrix, seq_a, seq_b, match, mismatch, gap)
    # the score of the whole alignment is in the bottom right corner
    score = matrix[len(seq_a)][len(seq_b)]
    return (aligned_a, aligned_b), score
