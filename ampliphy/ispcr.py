"""
In silico PCR (isPCR).

step_one   finds primer binding sites in an assembly with BLAST (blastn-short)
step_two   finds pairs of sites that would produce an amplicon
step_three extracts the amplicon sequences with seqtk
"""
import subprocess
import tempfile


def run_blast(primer_file, assembly_file):
    """Run blastn-short and return the output as a string."""
    result = subprocess.run(
        ["blastn", "-task", "blastn-short", "-query", primer_file,
         "-subject", assembly_file, "-outfmt", "6 std qlen",
         # small word size / softer penalty so divergent 16S sequences still amplify
         "-word_size", "6", "-penalty", "-2"],
        capture_output=True, text=True
    )
    return result.stdout


def filter_hits(blast_output):
    """Keep full length hits with at least 80% identity."""
    hits = []
    for line in blast_output.splitlines():
        fields = line.split("\t")
        # fields[2] is percent identity, fields[3] is alignment length, fields[12] is query length
        if float(fields[2]) >= 80 and fields[3] == fields[12]:
            hits.append(fields)
    return hits


def sort_hits(hits):
    """Sort hits by contig and then by position."""
    return sorted(hits, key=lambda h: (h[1], min(int(h[8]), int(h[9]))))


def step_one(primer_file: str, assembly_file: str) -> list[list[str]]:
    """Find sorted primer hits in the assembly."""
    blast_output = run_blast(primer_file, assembly_file)
    hits = filter_hits(blast_output)
    return sort_hits(hits)


def step_two(sorted_hits: list[list[str]], max_amplicon_size: int = 2000) -> list[tuple[list[str], list[str]]]:
    """Find pairs of hits that would make an amplicon."""
    pairs = []
    for left in sorted_hits:
        for right in sorted_hits:
            # same contig
            if left[1] != right[1]:
                continue
            # left must point right, right must point left
            if int(left[8]) > int(left[9]) or int(right[8]) < int(right[9]):
                continue
            # left hit must come before right hit
            if int(left[9]) >= int(right[9]):
                continue
            # whole amplicon must be small enough
            if int(right[8]) - int(left[8]) + 1 > max_amplicon_size:
                continue
            pairs.append((left, right))
    return pairs


def make_bed(hit_pairs):
    """Make a BED string of the sequence between each pair of primers."""
    bed = ""
    for left, right in hit_pairs:
        # start is the 3' end of the left primer, end is just before the right primer
        bed += f"{left[1]}\t{left[9]}\t{int(right[9]) - 1}\n"
    return bed


def step_three(hit_pairs: list[tuple[list[str], list[str]]], assembly_file: str) -> str:
    """Get the amplicon sequences using seqtk."""
    bed = make_bed(hit_pairs)
    with tempfile.NamedTemporaryFile("w", suffix=".bed") as bed_file:
        bed_file.write(bed)
        bed_file.flush()
        result = subprocess.run(["seqtk", "subseq", assembly_file, bed_file.name],
                                capture_output=True, text=True)
    return result.stdout


def ispcr(primer_file: str, assembly_file: str, max_amplicon_size: int = 2000) -> str:
    """Run all three isPCR steps and return the amplicons as a fasta string."""
    sorted_hits = step_one(primer_file, assembly_file)
    hit_pairs = step_two(sorted_hits, max_amplicon_size)
    if len(hit_pairs) == 0:
        return ""
    return step_three(hit_pairs, assembly_file)
