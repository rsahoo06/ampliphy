#!/usr/bin/env python3
"""Generate a small synthetic dataset for trying out ampliphy.

A random ~250 bp "V4-like" region is evolved along a simple tree to make six
related taxa. Each taxon's region is flanked by the 515F / 806R primer sites
and random sequence. Four taxa become "assemblies" (two stored on the reverse
strand), two are given as mapping references, and two read samples are
simulated from close relatives of the references.

usage: python examples/make_example_data.py [outdir]   (default: examples/data)
"""
import os
import random
import sys

random.seed(42)

FWD_PRIMER = "GTGCCAGCAGCCGCGGTAA"      # 515F (degenerate bases resolved)
REV_PRIMER = "ATTAGAAACCCCTGTAGTCC"     # reverse complement of 806R
PRIMERS_FASTA = ">515F\nGTGYCAGCMGCCGCGGTAA\n>806R\nGGACTACNVGGGTWTCTAAT\n"
COMP = str.maketrans("ACGT", "TGCA")


def rand_seq(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def mutate(seq, n_subs, n_indels=0):
    seq = list(seq)
    for _ in range(n_subs):
        i = random.randrange(len(seq))
        seq[i] = random.choice([b for b in "ACGT" if b != seq[i]])
    for _ in range(n_indels):
        i = random.randrange(20, len(seq) - 20)
        if random.random() < 0.5:
            del seq[i]
        else:
            seq.insert(i, random.choice("ACGT"))
    return "".join(seq)


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def genome(region, flank=3000):
    return rand_seq(flank) + FWD_PRIMER + region + REV_PRIMER + rand_seq(flank)


def wrap(seq, width=80):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def simulate_reads(template, n_pairs=300, read_len=150, insert=300, err=0.005):
    r1s, r2s = [], []
    for k in range(n_pairs):
        start = random.randrange(0, len(template) - insert)
        frag = template[start:start + insert]
        if random.random() < 0.5:
            frag = revcomp(frag)
        r1 = mutate(frag[:read_len], int(read_len * err))
        r2 = mutate(revcomp(frag)[:read_len], int(read_len * err))
        r1s.append((f"read{k}/1", r1))
        r2s.append((f"read{k}/2", r2))
    return r1s, r2s


def write_fastq(path, reads):
    with open(path, "w") as f:
        for name, seq in reads:
            f.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "data")
    os.makedirs(outdir, exist_ok=True)

    # ((A,B),(C,(D,E)),F)-ish tree of V4-like regions
    root = rand_seq(253)
    clade1 = mutate(root, 15, 1)
    clade2 = mutate(root, 15, 1)
    taxa = {
        "Taxon_A": mutate(clade1, 5),
        "Taxon_B": mutate(clade1, 6),
        "Taxon_C": mutate(clade2, 8),
        "Taxon_D": mutate(clade2, 4, 1),
        "Ref_E": mutate(clade2, 10),
        "Ref_F": mutate(root, 25, 1),
    }

    with open(os.path.join(outdir, "primers.fna"), "w") as f:
        f.write(PRIMERS_FASTA)

    for i, name in enumerate(["Taxon_A", "Taxon_B", "Taxon_C", "Taxon_D"]):
        g = genome(taxa[name])
        if i % 2:
            g = revcomp(g)  # put some on the other strand
        with open(os.path.join(outdir, f"{name}.fna"), "w") as f:
            f.write(f">{name}\n{wrap(g)}\n")

    with open(os.path.join(outdir, "refs.fna"), "w") as f:
        for name in ["Ref_E", "Ref_F"]:
            f.write(f">{name}\n{wrap(rand_seq(200) + FWD_PRIMER + taxa[name] + REV_PRIMER + rand_seq(200))}\n")

    # read samples: close relatives of each reference
    for sample, ref in [("Sample_1", "Ref_E"), ("Sample_2", "Ref_F")]:
        template = rand_seq(200) + FWD_PRIMER + mutate(taxa[ref], 4) + REV_PRIMER + rand_seq(200)
        r1, r2 = simulate_reads(template)
        write_fastq(os.path.join(outdir, f"{sample}_1.fastq"), r1)
        write_fastq(os.path.join(outdir, f"{sample}_2.fastq"), r2)

    print(f"Example data written to {outdir}")


if __name__ == "__main__":
    main()
