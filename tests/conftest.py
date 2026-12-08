"""Shared fixtures: AB1 files generated from the bundled demo data."""
import glob
import os

import pytest

DEMO_ANALYSIS = os.path.join(os.path.dirname(__file__), "..", "demo_data", "input", "Analysis")


@pytest.fixture(scope="session")
def demo_ab1_files(tmp_path_factory):
    """AB1 files converted from the first three demo samples (BAM + consensus)."""
    from ab1tools.cli import convert_sample

    out = tmp_path_factory.mktemp("demo_ab1")
    files = []
    for barcode_dir in sorted(glob.glob(os.path.join(DEMO_ANALYSIS, "barcode*")))[:3]:
        bams = glob.glob(os.path.join(barcode_dir, "alignments", "*.bam"))
        consensus = os.path.join(barcode_dir, "consensus", "consensus.fastq")
        if not bams or not os.path.exists(consensus):
            continue
        convert_sample(bams[0], consensus, str(out), no_plot=True)
        files = sorted(glob.glob(os.path.join(str(out), "**", "*.ab1"), recursive=True))
    if not files:
        pytest.skip("demo data not available")
    return files
