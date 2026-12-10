"""
Classes for working with read mappings in SAM format.

Read  parses a single alignment line (FLAG decoding, CIGAR walking)
SAM   collects mapped reads per reference and builds a majority-rule consensus
"""
from collections import Counter, defaultdict


class Read:
    """A single alignment entry (one line) from the alignment section of a SAM file.

    Each of the 11 mandatory SAM fields is stored in a named attribute. Any
    optional fields (e.g., NM:i:0) are stored as a list of strings in `tags`.
    The FLAG field is used to set the attributes `is_mapped`, `is_forward`,
    `is_reverse`, and `is_primary`.

    Args:
        line (str): a non-header line from a SAM file
    """

    def __init__(self, line: str):
        cols = line.rstrip("\n").split("\t")

        # Mandatory fields
        self.qname = cols[0]
        self.flag = int(cols[1])
        self.rname = cols[2]
        self.pos = int(cols[3])
        self.mapq = int(cols[4])
        self.cigar = cols[5]
        self.rnext = cols[6]
        self.pnext = int(cols[7])
        self.tlen = int(cols[8])
        self.seq = cols[9]
        self.qual = cols[10]

        # Optional fields
        self.tags = cols[11:]

        # Decode the FLAG. Convert it to a 12-bit binary string and reverse it
        # so that bits[0] is the 1 bit, bits[2] is the 4 bit, bits[4] is the 16 bit...
        bits = f"{self.flag:012b}"[::-1]

        self.is_mapped = bits[2] == "0"  # bit 4 is UNMAP
        self.is_reverse = self.is_mapped and bits[4] == "1"  # bit 16 is REVERSE
        self.is_forward = self.is_mapped and bits[4] == "0"
        # primary = not secondary (256) and not supplementary (2048)
        self.is_primary = bits[8] == "0" and bits[11] == "0"

    def __repr__(self):
        return f"Read('{self.qname}', flag={self.flag}, pos={self.pos}, cigar='{self.cigar}')"

    def _split_cigar(self) -> list:
        """Split the CIGAR string into a list of (length, operation) tuples."""
        operations = []
        number = ""
        for char in self.cigar:
            if char.isdigit():
                number += char
            else:
                operations.append((int(number), char))
                number = ""
        return operations

    def _align(self, source: str) -> dict:
        """Map each reference position covered by the alignment to the bases of
        `source` (SEQ or QUAL) that align there.

        An insertion is added onto the end of the entry for the reference base
        immediately before it. Reference positions deleted in the read, and
        clipped bases, are not included.

        Returns:
            dict[int, str]: 1-base reference position -> aligned bases
        """
        aligned = {}
        if not self.is_mapped or self.cigar == "*":
            return aligned

        ref_pos = self.pos  # next reference position to be consumed
        read_idx = 0  # next index in the read to be consumed
        last_pos = None  # last reference position added to the dict

        for length, op in self._split_cigar():
            if op in "M=X":  # consumes the read and the reference
                for _ in range(length):
                    aligned[ref_pos] = source[read_idx]
                    last_pos = ref_pos
                    ref_pos += 1
                    read_idx += 1
            elif op == "I":  # consumes the read only
                if last_pos is not None:
                    aligned[last_pos] += source[read_idx:read_idx + length]
                read_idx += length
            elif op == "S":  # soft clip: in SEQ, but not aligned
                read_idx += length
            elif op in "DN":  # consumes the reference only
                ref_pos += length
            # H (hard clip) and P consume neither the read nor the reference
        return aligned

    def base_at_pos(self, pos: int) -> str:
        """Return the read base(s) aligned to a 1-base reference position.

        If the read has an insertion directly after this position, the inserted
        bases are included. Returns "" if the alignment doesn't include the
        position (unmapped, outside the alignment, deleted, or clipped).
        """
        return self._align(self.seq).get(pos, "")

    def qual_at_pos(self, pos: int) -> str:
        """Same as base_at_pos, but returns the QUAL characters."""
        return self._align(self.qual).get(pos, "")

    def mapped_seq(self) -> str:
        """Return the mapped portion of the read (no clipped bases).

        Deletions are shown as "-" (one per deleted reference base) and
        insertions are included.
        """
        if not self.is_mapped or self.cigar == "*":
            return ""

        mapped = ""
        read_idx = 0
        for length, op in self._split_cigar():
            if op in "M=XI":  # bases from the read
                mapped += self.seq[read_idx:read_idx + length]
                read_idx += length
            elif op == "S":
                read_idx += length
            elif op in "DN":
                mapped += "-" * length
        return mapped


class SAM:
    """Mapped reads from a SAM file, grouped by reference sequence.

    Only mapped, primary alignments are kept. Use `consensus()` to build a
    majority-rule consensus sequence for a reference.
    """

    def __init__(self):
        self._reads = defaultdict(list)  # reference name -> list[Read]

    @classmethod
    def from_sam(cls, sam_file: str) -> "SAM":
        """Load all alignment lines from a SAM file (header lines are skipped)."""
        sam = cls()
        with open(sam_file) as fin:
            for line in fin:
                if line.startswith("@") or not line.strip():
                    continue
                sam.add_read(Read(line))
        return sam

    def add_read(self, read: Read) -> None:
        if read.is_mapped and read.is_primary:
            self._reads[read.rname].append(read)

    @property
    def references(self) -> list:
        """Names of references with at least one mapped read."""
        return list(self._reads)

    def reads(self, ref: str) -> list:
        return list(self._reads.get(ref, []))

    def best_reference(self) -> str:
        """The reference with the most mapped reads ("" if nothing mapped)."""
        if not self._reads:
            return ""
        return max(self._reads, key=lambda ref: len(self._reads[ref]))

    def pileup(self, ref: str) -> dict:
        """Count the bases each read places at each reference position.

        A deletion in a read counts as "" at that position, and an insertion is
        counted together with the reference base before it (e.g. "AT").

        Returns:
            dict[int, Counter]: 1-base reference position -> Counter of alleles
        """
        counts = defaultdict(Counter)
        for read in self._reads.get(ref, []):
            aligned = read._align(read.seq)
            if not aligned:
                continue
            for pos in range(min(aligned), max(aligned) + 1):
                counts[pos][aligned.get(pos, "")] += 1
        return counts

    def consensus(self, ref: str, min_fraction: float = 0.5) -> str:
        """Majority-rule consensus of the reads mapped to `ref`.

        At each covered position the most common allele is used if it is
        supported by more than `min_fraction` of the reads, otherwise "N".
        Positions inside the covered span with no reads are also "N".
        """
        counts = self.pileup(ref)
        if not counts:
            return ""
        consensus = []
        for pos in range(min(counts), max(counts) + 1):
            alleles = counts.get(pos)
            if not alleles:
                consensus.append("N")
                continue
            allele, n = alleles.most_common(1)[0]
            if n > min_fraction * sum(alleles.values()):
                consensus.append(allele)
            else:
                consensus.append("N")
        return "".join(consensus)

    def best_consensus(self) -> str:
        """Consensus of the reference with the most mapped reads."""
        best = self.best_reference()
        return self.consensus(best) if best else ""
