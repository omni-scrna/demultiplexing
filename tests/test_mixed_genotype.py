import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from demultiplex_mixed_genotype import assign, demultiplex, strain_genotypes  # noqa: E402


def test_strain_genotypes_parses_gt_and_missing():
    info = pd.DataFrame({"gt_BL6": ["0/0", "1|1", None], "gt_CAST": ["1/1", "0/1", "./."]})
    strains, prior = strain_genotypes(info)
    assert strains == ["BL6", "CAST"]
    assert prior[0, 0].tolist() == [1, 0, 0] and prior[0, 1].tolist() == [0, 0, 1]
    assert prior[1, 0].tolist() == [0, 0, 1] and prior[1, 1].tolist() == [0, 1, 0]
    assert np.allclose(prior[2], 1 / 3)


def test_assign_rules():
    ID = np.array([[0.95, 0.05], [0.6, 0.4], [0.99, 0.01], [0.99, 0.01]])
    dbl = np.array([[0.0], [0.0], [0.95], [0.0]])
    strain, cls, *_ = assign(ID, dbl, np.array([20, 20, 20, 5]), ["BL6", "CAST"])
    assert cls.tolist() == ["singlet", "unassigned", "doublet", "unassigned"]
    assert strain.tolist() == ["BL6", None, None, None]


def _pool(rng, n_per=40, n_snp=600):
    # realistic 10x depth: most cell x SNP entries have 0-1 reads (vireo's blind
    # mode collapses to uniform probabilities on very deep toy data)
    G = rng.choice([0, 2], size=(n_snp, 3))           # homozygous strain genotypes
    strain_of = np.repeat([0, 1, 2], n_per)
    DP = rng.poisson(0.3, size=(len(strain_of), n_snp))
    AD = rng.binomial(DP, np.clip(G[:, strain_of].T / 2 * 0.95 + 0.02, 0, 1))
    code = np.array(["0/0", "0/1", "1/1"])
    info = pd.DataFrame({f"gt_{s}": code[G[:, j]] for j, s in enumerate(["BL6", "SvImJ", "CAST"])})
    a = ad.AnnData(X=sp.csr_matrix((len(strain_of), 4)),
                   obs=pd.DataFrame({"pool_id": "p"}, index=[f"p:c{i}" for i in range(len(strain_of))]))
    a.uns["genotype"] = {"AD": sp.csr_matrix(AD), "DP": sp.csr_matrix(DP),
                         "barcodes": np.array(a.obs_names)}
    a.uns["snp_info"] = info
    return a, np.array(["BL6", "SvImJ", "CAST"])[strain_of]


def test_demultiplex_known_and_blind_recover_strains():
    a, truth = _pool(np.random.default_rng(0))
    for mode in ("known", "blind"):
        res = demultiplex(a, mode=mode, n_init=5)
        assert (res["strain"].to_numpy() == truth).mean() > 0.95, mode
        assert set(res.columns) >= {"pool_id", "cell_id", "strain", "sample_id", "multiplet"}
        assert res.loc[res["strain"].notna(), "sample_id"].str.startswith("p_").all()


def test_allele_counts_aligns_rows_and_zero_fills():
    from demultiplex_mixed_genotype import allele_counts
    a = ad.AnnData(X=sp.csr_matrix((3, 2)), obs=pd.DataFrame(index=["p:a", "p:b", "p:c"]))
    a.uns["genotype"] = {"AD": sp.csr_matrix([[1, 0], [0, 2]]), "DP": sp.csr_matrix([[3, 0], [0, 4]]),
                         "barcodes": np.array(["p:c", "p:a"])}
    AD, DP = allele_counts(a)
    assert AD.toarray().tolist() == [[0, 2], [0, 0], [1, 0]]
    assert DP.toarray().tolist() == [[0, 4], [0, 0], [3, 0]]
