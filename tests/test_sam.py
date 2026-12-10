from ampliphy.sam import SAM, Read


def sam_line(qname, flag, pos, cigar, seq, rname="ref"):
    return "\t".join([qname, str(flag), rname, str(pos), "60", cigar, "*", "0", "0", seq, "I" * len(seq)])


def test_flag_decoding():
    assert Read(sam_line("r", 0, 1, "4M", "ACGT")).is_forward
    assert Read(sam_line("r", 16, 1, "4M", "ACGT")).is_reverse
    assert not Read(sam_line("r", 4, 1, "*", "ACGT")).is_mapped
    assert not Read(sam_line("r", 256, 1, "4M", "ACGT")).is_primary
    assert not Read(sam_line("r", 2048, 1, "4M", "ACGT")).is_primary


def test_cigar_with_clip_insertion_and_deletion():
    # 2 soft-clipped, 3 matched, 1 inserted, 2 matched, 1 deleted, 2 matched
    read = Read(sam_line("r", 0, 10, "2S3M1I2M1D2M", "NNACGTTAGC"))
    assert read.base_at_pos(10) == "A"
    assert read.base_at_pos(12) == "GT"   # insertion attached to preceding base
    assert read.base_at_pos(15) == ""     # deleted
    assert read.base_at_pos(16) == "G"
    assert read.base_at_pos(9) == ""      # before the alignment
    assert read.mapped_seq() == "ACGTTA-GC"


def test_consensus_majority_and_ambiguity():
    sam = SAM()
    for line in [
        sam_line("r1", 0, 1, "4M", "ACGT"),
        sam_line("r2", 0, 1, "4M", "ACGT"),
        sam_line("r3", 0, 1, "4M", "ACCT"),
        sam_line("r4", 0, 3, "2M", "TT"),  # position 3 becomes G,G,C,T -> no majority
        sam_line("u", 4, 0, "*", "AAAA"),   # unmapped: ignored
    ]:
        sam.add_read(Read(line))
    assert sam.references == ["ref"]
    assert sam.consensus("ref") == "ACNT"


def test_consensus_drops_majority_deletion_and_best_reference():
    sam = SAM()
    for i in range(3):
        sam.add_read(Read(sam_line(f"d{i}", 0, 1, "2M1D2M", "ACGT", rname="a")))
    sam.add_read(Read(sam_line("x", 0, 1, "5M", "ACTGT", rname="a")))
    sam.add_read(Read(sam_line("y", 0, 1, "4M", "TTTT", rname="b")))
    assert sam.best_reference() == "a"
    assert sam.best_consensus() == "ACGT"


def test_from_sam(tmp_path):
    path = tmp_path / "x.sam"
    path.write_text("@HD\tVN:1.6\n" + sam_line("r1", 0, 1, "4M", "ACGT") + "\n")
    sam = SAM.from_sam(str(path))
    assert sam.consensus("ref") == "ACGT"
