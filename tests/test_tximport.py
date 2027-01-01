"""Unit tests for the tximport-equivalent summarisation.

These are the checks that catch the failure mode this pipeline exists to avoid:
counts that silently ignore effective length.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from importlib import import_module

tx = import_module("02_tximport")


@pytest.fixture
def toy():
    # two genes, two transcripts each, two samples with different effective
    # lengths (sample B has a longer insert -> shorter effective length)
    idx = ["t1", "t2", "t3", "t4"]
    tpm = pd.DataFrame({"A": [100.0, 300.0, 600.0, 0.0],
                        "B": [200.0, 200.0, 500.0, 100.0]}, index=idx)
    tpm = tpm / tpm.sum() * 1e6
    reads = pd.DataFrame({"A": [10.0, 60.0, 240.0, 0.0],
                          "B": [40.0, 40.0, 200.0, 20.0]}, index=idx)
    efflen = pd.DataFrame({"A": [500.0, 1000.0, 2000.0, 800.0],
                           "B": [300.0, 800.0, 1800.0, 600.0]}, index=idx)
    t2g = pd.DataFrame({"ensembl_gene_id": ["g1", "g1", "g2", "g2"],
                        "external_gene_name": ["G1", "G1", "G2", "G2"]}, index=idx)
    return tpm, reads, efflen, t2g


def test_gene_tpm_sums_transcripts(toy):
    tpm, reads, efflen, t2g = toy
    g_tpm, g_cnt, g_len = tx.summarise_to_gene(tpm, reads, efflen, t2g)
    assert np.isclose(g_tpm.loc["g1", "A"], tpm.loc[["t1", "t2"], "A"].sum())
    assert np.isclose(g_cnt.loc["g2", "B"], reads.loc[["t3", "t4"], "B"].sum())


def test_effective_length_is_abundance_weighted(toy):
    tpm, reads, efflen, t2g = toy
    _, _, g_len = tx.summarise_to_gene(tpm, reads, efflen, t2g)
    w = (tpm.loc[["t1", "t2"], "A"] * efflen.loc[["t1", "t2"], "A"]).sum()
    assert np.isclose(g_len.loc["g1", "A"], w / tpm.loc[["t1", "t2"], "A"].sum())


def test_zero_abundance_gene_falls_back_to_mean_length(toy):
    tpm, reads, efflen, t2g = toy
    tpm.loc[["t1", "t2"], "A"] = 0.0
    _, _, g_len = tx.summarise_to_gene(tpm, reads, efflen, t2g)
    assert np.isclose(g_len.loc["g1", "A"], efflen.loc[["t1", "t2"], "A"].mean())
    assert np.isfinite(g_len.values).all()


@pytest.mark.parametrize("method", ["numreads", "scaledTPM", "lengthScaledTPM"])
def test_library_size_is_preserved(toy, method):
    tpm, reads, efflen, t2g = toy
    g_tpm, g_cnt, g_len = tx.summarise_to_gene(tpm, reads, efflen, t2g)
    out = tx.counts_from_abundance(g_tpm, g_cnt, g_len, method)
    assert np.allclose(out.sum(axis=0), g_cnt.sum(axis=0))


def test_length_scaling_changes_counts_when_efflen_differs(toy):
    """The whole point: with different effective lengths between samples, the
    length-scaled counts must differ from the raw estimated counts."""
    tpm, reads, efflen, t2g = toy
    g_tpm, g_cnt, g_len = tx.summarise_to_gene(tpm, reads, efflen, t2g)
    ls = tx.counts_from_abundance(g_tpm, g_cnt, g_len, "lengthScaledTPM")
    assert not np.allclose(ls.values, g_cnt.values)


def test_mapping_rate_gate_raises(toy):
    tpm, reads, efflen, t2g = toy
    with pytest.raises(Exception):
        tx.summarise_to_gene(tpm, reads, efflen, t2g.iloc[:1], min_rate=0.95)
