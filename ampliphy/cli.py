"""
ampliphy command line interface.

Extract a marker region (e.g. the 16S V4 region) from genome assemblies (in
silico PCR) and from paired-end reads (read mapping -> consensus -> in silico
PCR), orient and align the amplicons with Needleman-Wunsch, compute pairwise
differences, and print a neighbor-joining tree in Newick format.

usage: ampliphy -p PRIMERS [-a ASSEMBLY ...] [-r READS ...] [-s REF_SEQS]
"""

import argparse
import os
import re
import shutil
import sys
from tempfile import TemporaryDirectory

from . import __version__
from .ispcr import ispcr
from .mapping import map_reads_to_ref
from .phylo import distance_matrix, nj_tree, orient_seqs


def parse_args(argv=None):
	p = argparse.ArgumentParser(
		prog="ampliphy",
		description="Extract a marker region (e.g. 16S V4) from assemblies and/or reads and build a neighbor-joining tree",
	)
	p.add_argument(
		"-a", "--assemblies",
		nargs="+",
		default=[],
		help="Path(s) to assembly FASTA file(s)",
	)
	p.add_argument(
		"-p", "--primers",
		required=True,
		help="Path to a FASTA file containing the primer pair",
	)
	p.add_argument(
		"-r", "--reads",
		nargs="+",
		default=[],
		help="Paired read files named like <sampleID>_1.fastq and <sampleID>_2.fastq",
	)
	p.add_argument(
		"-s", "--ref-seqs",
		help="FASTA of reference sequences for read mapping (required with -r); their amplicons are added to the tree",
	)
	p.add_argument(
		"--max-amplicon-size",
		type=int,
		default=2000,
		help="Maximum amplicon length in bp (default: 2000)",
	)
	p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")

	args = p.parse_args(argv)

	if args.reads and not args.ref_seqs:
		p.error("-s/--ref-seqs is required when reads are provided")
	if not (args.assemblies or args.reads or args.ref_seqs):
		p.error("provide at least one of -a/--assemblies, -r/--reads or -s/--ref-seqs")

	return args


def check_dependencies(need_mapping: bool) -> None:
	"""Exit with a helpful message if a required external tool is missing."""
	tools = ["blastn", "seqtk"] + (["minimap2"] if need_mapping else [])
	missing = [t for t in tools if shutil.which(t) is None]
	if missing:
		sys.exit(f"Missing required tool(s) on PATH: {', '.join(missing)}")


def pair_reads(read_files: list[str]) -> dict[str, list[str]]:
	"""Group read files into pairs based on <sampleID>_[12].fastq(.gz)

	Returns:
		dict[str, list[str]]: sampleID -> [read 1 path, read 2 path]
	"""
	pairs = {}
	for read_file in read_files:
		match = re.match(r"(.+)_([12])\.f(ast)?q(\.gz)?$", os.path.basename(read_file))
		if match is None:
			sys.exit(f"Read file name does not match <sampleID>_[12].fastq: {read_file}")
		sample, read_num = match.group(1), match.group(2)
		if sample not in pairs:
			pairs[sample] = [None, None]
		pairs[sample][int(read_num) - 1] = read_file

	for sample, (r1, r2) in pairs.items():
		if r1 is None or r2 is None:
			sys.exit(f"Missing a read file for sample {sample}")

	return pairs


def read_fasta(fasta_text: str) -> list[tuple[str, str]]:
	"""Parse FASTA formatted text (e.g. isPCR output) into a list of (header, sequence)"""
	records = []
	for chunk in fasta_text.split(">")[1:]:
		lines = chunk.strip().split("\n")
		records.append((lines[0], "".join(lines[1:])))
	return records


def seq_label(header: str) -> str:
	"""Get a clean leaf label from an amplicon FASTA header

	e.g. 'Escherichia_coli:512-813 Bacteria' -> 'Escherichia_coli'
	"""
	return header.split()[0].split(":")[0]


def amplicons_from_assemblies(assemblies: list[str], primers: str, max_size: int) -> tuple[list[str], list[str]]:
	"""isPCR on each assembly, keeping one amplicon per assembly"""
	names = []
	seqs = []
	for assembly in assemblies:
		amplicons = read_fasta(ispcr(primers, assembly, max_size))
		if len(amplicons) == 0:
			print(f"Warning: no amplicon found in {assembly}", file=sys.stderr)
			continue
		header, seq = amplicons[0]
		names.append(seq_label(header))
		seqs.append(seq)
	return names, seqs


def amplicons_from_refs(ref_seqs: str, primers: str, max_size: int) -> tuple[list[str], list[str]]:
	"""isPCR on the reference file, keeping one amplicon per reference sequence"""
	names = []
	seqs = []
	for header, seq in read_fasta(ispcr(primers, ref_seqs, max_size)):
		label = seq_label(header)
		if label in names:
			continue
		names.append(label)
		seqs.append(seq)
	return names, seqs


def amplicons_from_reads(read_pairs: dict[str, list[str]], ref_seqs: str, primers: str, max_size: int) -> tuple[list[str], list[str]]:
	"""Map each read pair to the references, then isPCR on the best consensus"""
	names = []
	seqs = []
	with TemporaryDirectory() as tmpdir:
		for sample in sorted(read_pairs):
			r1, r2 = read_pairs[sample]
			sam = map_reads_to_ref(ref=ref_seqs, r1=r1, r2=r2)
			consensus = sam.best_consensus()
			if consensus == "":
				print(f"Warning: no reads mapped for {sample}", file=sys.stderr)
				continue

			consensus_file = os.path.join(tmpdir, f"{sample}_consensus.fna")
			with open(consensus_file, "w") as fout:
				fout.write(f">{sample}\n{consensus}\n")

			amplicons = read_fasta(ispcr(primers, consensus_file, max_size))
			if len(amplicons) == 0:
				print(f"Warning: no amplicon found in consensus for {sample}", file=sys.stderr)
				continue
			names.append(sample)
			seqs.append(amplicons[0][1])
	return names, seqs


def main(argv=None):
	args = parse_args(argv)
	check_dependencies(need_mapping=bool(args.reads))

	names = []
	seqs = []

	if args.assemblies:
		a_names, a_seqs = amplicons_from_assemblies(args.assemblies, args.primers, args.max_amplicon_size)
		names += a_names
		seqs += a_seqs

	if args.reads:
		read_pairs = pair_reads(args.reads)
		r_names, r_seqs = amplicons_from_reads(read_pairs, args.ref_seqs, args.primers, args.max_amplicon_size)
		names += r_names
		seqs += r_seqs

	if args.ref_seqs:
		ref_names, ref_amp_seqs = amplicons_from_refs(args.ref_seqs, args.primers, args.max_amplicon_size)
		names += ref_names
		seqs += ref_amp_seqs

	if len(seqs) < 3:
		sys.exit("Need at least 3 sequences to infer a neighbor-joining tree")

	seqs = orient_seqs(seqs)
	matrix = distance_matrix(seqs)
	print(nj_tree(names, matrix))


if __name__ == "__main__":
	main()
