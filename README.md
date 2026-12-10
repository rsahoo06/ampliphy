# ampliphy

**Marker-gene phylogenies straight from genome assemblies *and* raw sequencing reads.**

`ampliphy` pulls a marker region (for example the 16S rRNA V4 region) out of
whatever data you have, puts every sequence in the same orientation, aligns
them, and builds a neighbor-joining tree. Assemblies and read sets can be mixed
in a single run, so a freshly sequenced isolate can be placed next to
published genomes without assembling it first.

```
assemblies ──► in silico PCR ─────────────────────────────────┐
                                                               ├─► orient ─► pairwise NW alignment ─► distance matrix ─► NJ tree (Newick)
paired reads ─► map to references ─► consensus ─► in silico PCR┘
```

## Features

- **In silico PCR** – finds primer binding sites with `blastn-short`, pairs
  facing primers on the same contig within a maximum product size, and
  extracts the amplicons with `seqtk`. Tuned to tolerate primer mismatches so
  divergent taxa still amplify.
- **Read-to-amplicon** – maps paired-end reads with `minimap2`, picks the
  reference with the most support, and builds a majority-rule consensus from a
  pure-Python SAM parser (FLAG decoding, full CIGAR handling including soft
  clips, insertions and deletions).
- **Needleman–Wunsch global alignment** implemented from scratch, used both to
  orient sequences (forward vs. reverse complement) and to count pairwise
  differences.
- **Neighbor-joining** (Saitou & Nei) implemented in NumPy, with Newick output.
- **Tested**: unit tests for every module plus an end-to-end test on
  simulated data, run in CI on every push.

## Installation

The pipeline calls three external tools: BLAST+, seqtk and minimap2. The
easiest way to get everything is conda:

```bash
git clone https://github.com/rsahoo06/ampliphy.git
cd ampliphy
conda env create -f environment.yml
conda activate ampliphy
pip install -e .
```

(On Debian/Ubuntu: `sudo apt install ncbi-blast+ seqtk minimap2`, then `pip install -e .`)

## Usage

```
ampliphy -p PRIMERS [-a ASSEMBLY ...] [-r READS ...] [-s REF_SEQS] [--max-amplicon-size N]
```

| Option | Description |
| --- | --- |
| `-p, --primers` | FASTA with the forward and reverse primer |
| `-a, --assemblies` | One or more assembly FASTA files (one amplicon taken per assembly) |
| `-r, --reads` | Paired reads named `<sample>_1.fastq` / `<sample>_2.fastq` (`.fq`, `.gz` also accepted) |
| `-s, --ref-seqs` | Reference sequences for read mapping (required with `-r`); their amplicons are added to the tree |
| `--max-amplicon-size` | Largest product to accept, in bp (default 2000) |

The tree is written to stdout in Newick format; warnings (e.g. an assembly
with no product) go to stderr. At least three sequences are needed.

### Try it on example data

A script generates a small synthetic dataset: six taxa evolved along a known
tree, with the V4 region embedded in random flanking sequence (two of the
assemblies are stored on the reverse strand), plus simulated paired-end reads
for two samples.

```bash
python examples/make_example_data.py          # writes examples/data/
cd examples/data
ampliphy -p primers.fna -a Taxon_*.fna -r Sample_*_?.fastq -s refs.fna > tree.nwk
```

```
(Taxon_D:4.06,(Sample_1:4.00,Ref_E:0.00):8.94,(Taxon_C:6.44,((Sample_2:4.00,Ref_F:0.00):23.94,(Taxon_A:4.80,Taxon_B:6.20):11.56):13.06):1.06);
```

The known structure is recovered: each read sample is placed next to the
reference it was simulated from, and the two clades separate cleanly, even
though two assemblies were reverse-complemented.

### Use it as a library

```python
from ampliphy import ispcr, map_reads_to_ref, needleman_wunsch, orient_seqs, distance_matrix, nj_tree

(aln_a, aln_b), score = needleman_wunsch("GATTACA", "GCATGCA", match=1, mismatch=-1, gap=-1)

sam = map_reads_to_ref("refs.fna", "S1_1.fastq", "S1_2.fastq")
consensus = sam.best_consensus()
```

## Project layout

```
ampliphy/
├── ispcr.py     # BLAST-based in silico PCR
├── mapping.py   # minimap2 wrapper
├── sam.py       # SAM Read parser + pileup/consensus
├── nw.py        # Needleman–Wunsch global alignment
├── phylo.py     # orientation, distance matrix, neighbor joining
└── cli.py       # command-line entry point
tests/           # pytest unit + end-to-end tests
examples/        # synthetic data generator
```

## Running the tests

```bash
pytest -v
```

The end-to-end test is skipped automatically if BLAST+, seqtk or minimap2
are not on your `PATH`.

## Notes and limitations

- Distances are raw counts of differing aligned positions (mismatches + gap
  positions), not model-corrected distances.
- Alignment is pure Python and O(n·m) per pair, which is fine for amplicon-length
  sequences (hundreds of bp) but not for whole genes across hundreds of samples.
- When an assembly yields multiple products (e.g. multiple rRNA operons), the
  first one is used.

## License

MIT
