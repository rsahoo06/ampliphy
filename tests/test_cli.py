import pytest

from ampliphy.cli import pair_reads, read_fasta, seq_label


def test_pair_reads():
    pairs = pair_reads(["x/S1_1.fastq", "x/S1_2.fastq", "S2_2.fq.gz", "S2_1.fq.gz"])
    assert pairs == {"S1": ["x/S1_1.fastq", "x/S1_2.fastq"], "S2": ["S2_1.fq.gz", "S2_2.fq.gz"]}


def test_pair_reads_missing_mate():
    with pytest.raises(SystemExit):
        pair_reads(["S1_1.fastq"])


def test_read_fasta_and_label():
    records = read_fasta(">E_coli:10-20 Bacteria\nACG\nTT\n>B\nGG\n")
    assert records == [("E_coli:10-20 Bacteria", "ACGTT"), ("B", "GG")]
    assert seq_label(records[0][0]) == "E_coli"
