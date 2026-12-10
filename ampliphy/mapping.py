"""Short-read mapping with minimap2."""
import os
import subprocess
from tempfile import TemporaryDirectory

from .sam import SAM


def map_reads_to_ref(ref: str, r1: str, r2: str) -> SAM:
    """Map paired reads to the reference sequence(s) and load the alignments.

    Uses minimap2's short-read preset with a small k-mer size and a soft
    mismatch penalty so reads from divergent strains still map.

    Args:
        ref (str): path to reference FASTA
        r1 (str): path to read 1 FASTQ
        r2 (str): path to read 2 FASTQ

    Returns:
        SAM: the mapped, primary alignments
    """
    cmd = ["minimap2", "-ax", "sr", "-k", "10", "-B", "1", "--score-N", "0", ref, r1, r2]
    with TemporaryDirectory() as tmpdir:
        sam_path = os.path.join(tmpdir, "mapping.sam")
        with open(sam_path, "w") as out:
            subprocess.run(cmd, stdout=out, stderr=subprocess.DEVNULL, check=True)
        return SAM.from_sam(sam_path)
