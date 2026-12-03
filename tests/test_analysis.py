import os
import pandas as pd
from Bio import SeqIO


def test_fasta_contains_12_sequences():
    records = list(SeqIO.parse("data/TP53_sequences.fasta", "fasta"))
    assert len(records) == 12


def test_alignment_has_12_sequences():
    records = list(SeqIO.parse("results/aligned_sequences.fasta", "fasta"))
    assert len(records) == 12


def test_alignment_sequences_have_equal_length():
    records = list(SeqIO.parse("results/aligned_sequences.fasta", "fasta"))
    lengths = [len(record.seq) for record in records]
    assert len(set(lengths)) == 1


def test_conservation_results_exist():
    df = pd.read_csv("results/conservation_scores.csv")
    assert not df.empty
    assert "Conservation_Percentage" in df.columns


def test_functional_region_results():
    df = pd.read_csv("results/functional_region_conservation.csv")
    assert len(df) == 5
    assert df["Average_Conservation"].between(0, 100).all()


def test_pairwise_identity_results():
    df = pd.read_csv("results/pairwise_identity.csv", index_col=0)
    assert df.shape == (12, 12)
    assert (df.values.diagonal() == 100).all()
    assert (df.values >= 0).all()
    assert (df.values <= 100).all()


def test_all_four_graphs_exist():
    graphs = [
        "tp53_conservation.png",
        "tp53_coverage.png",
        "tp53_functional_regions.png",
        "tp53_pairwise_identity.png"
    ]

    for graph in graphs:
        assert os.path.exists(os.path.join("results/graphs", graph))