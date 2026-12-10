"""Runs the full pipeline on the synthetic example data (needs blastn, seqtk, minimap2)."""
import os
import shutil
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
pytestmark = pytest.mark.skipif(
    any(shutil.which(t) is None for t in ["blastn", "seqtk", "minimap2"]),
    reason="external tools not installed",
)


def test_pipeline_recovers_expected_clades(tmp_path, monkeypatch, capsys):
    from glob import glob

    from ampliphy.cli import main

    subprocess.run([sys.executable, os.path.join(ROOT, "examples", "make_example_data.py"), str(tmp_path)], check=True)
    d = str(tmp_path)
    main([
        "-p", f"{d}/primers.fna",
        "-a", *sorted(glob(f"{d}/Taxon_*.fna")),
        "-r", *sorted(glob(f"{d}/Sample_*_?.fastq")),
        "-s", f"{d}/refs.fna",
    ])
    newick = capsys.readouterr().out.strip()
    for name in ["Taxon_A", "Taxon_B", "Taxon_C", "Taxon_D", "Ref_E", "Ref_F", "Sample_1", "Sample_2"]:
        assert name in newick
    # each read sample should be sister to the reference it was simulated from
    for a, b in [("Ref_E", "Sample_1"), ("Ref_F", "Sample_2"), ("Taxon_A", "Taxon_B")]:
        assert is_cherry(newick, a, b), newick


def is_cherry(newick, a, b):
    """True if leaves a and b form a two-leaf clade like (a:1.0,b:2.0)"""
    import re
    return any(
        re.search(rf"\({x}:[\d.]+,{y}:[\d.]+\)", newick) for x, y in [(a, b), (b, a)]
    )
