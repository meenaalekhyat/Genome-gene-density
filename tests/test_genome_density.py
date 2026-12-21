import gzip
import numpy as np
import pytest
from genome_density import read_fasta, window_features

def test_window_features_basic():
    df = window_features("ACGTCGNNcgAT", window_size =12)
    row = df.iloc[0]
    assert row["n_frac"] == pytest.approx(2/12)
    assert row["gc"] == pytest.approx(0.6)
    assert row["cpg_density"] == pytest.approx(0.3)
    assert row["cpg_oe"] == pytest.approx(10/3)
    
def test_all_n_windows_gives_nan():
    df = window_features("NNNNNNNN", window_size = 8)
    row = df.iloc[0]
    assert row["n_frac"] == 1.0
    assert np.isnan(row["gc"])
    assert np.isnan(row["cpg_density"])
    assert np.isnan(row["cpg_oe"])
    
def test_repeat_frac():
    df = window_features("ACgtAC", window_size=6)
    row = df.iloc[0]
    assert row["repeat_frac"] == pytest.approx(2 / 6)

def test_read_fasta_reads_the_given_file(tmp_path):
    path = tmp_path / "chrTest.fa.gz"
    with gzip.open(path, "wt") as f:
        f.write(">chrTest\nACGT\nNNcg\n")
    assert read_fasta(path) == "ACGTNNcg"
    
