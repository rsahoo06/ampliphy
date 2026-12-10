from ampliphy.ispcr import filter_hits, make_bed, sort_hits, step_two


def hit(contig, start, end, ident=100.0, length=20, qlen=20):
    # blast outfmt "6 std qlen": qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen
    return ["p", contig, str(ident), str(length), "0", "0", "1", str(length), str(start), str(end), "1e-5", "40", str(qlen)]


def test_filter_hits_requires_identity_and_full_length():
    lines = ["\t".join(h) for h in [hit("c", 1, 20), hit("c", 1, 20, ident=70.0), hit("c", 1, 18, length=18)]]
    assert len(filter_hits("\n".join(lines))) == 1


def test_step_two_pairs_facing_primers_on_same_contig():
    fwd = hit("c1", 100, 119)
    rev = hit("c1", 420, 401)        # minus strand, downstream
    too_far = hit("c1", 5000, 4981)
    other_contig = hit("c2", 420, 401)
    pairs = step_two(sort_hits([rev, fwd, too_far, other_contig]), max_amplicon_size=2000)
    assert pairs == [(fwd, rev)]
    assert make_bed(pairs) == "c1\t119\t400\n"
