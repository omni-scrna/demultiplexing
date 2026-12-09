import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from demultiplex_mixed_genotype import allele_counts, assign_strain, strain_genotypes, write_tsv  # noqa: E402

STRAINS = ["BL6", "SvImJ", "CAST"]


def test_strain_genotypes_parses_gt_and_missing():
    info = pd.DataFrame({"gt_BL6": ["0/0", "1|1", None], "gt_CAST": ["1/1", "0/1", "./."]})
    strains, prior = strain_genotypes(info)
    assert strains == ["BL6", "CAST"]
    assert prior[0, 0].tolist() == [1, 0, 0] and prior[0, 1].tolist() == [0, 0, 1]
    assert prior[1, 0].tolist() == [0, 0, 1] and prior[1, 1].tolist() == [0, 1, 0]
    assert np.allclose(prior[2], 1 / 3)


def test_allele_counts_aligns_rows_and_zero_fills():
    a = ad.AnnData(X=sp.csr_matrix((3, 2)), obs=pd.DataFrame(index=["p:a", "p:b", "p:c"]))
    a.uns["genotype"] = {"AD": sp.csr_matrix([[1, 0], [0, 2]]), "DP": sp.csr_matrix([[3, 0], [0, 4]]),
                         "barcodes": np.array(["p:c", "p:a"])}
    AD, DP = allele_counts(a)
    assert AD.toarray().tolist() == [[0, 2], [0, 0], [1, 0]]
    assert DP.toarray().tolist() == [[0, 4], [0, 0], [3, 0]]


def _pool(rng, n_per=40, n_snp=600, n_doublet=0, n_shallow=0):
    """Toy pool at realistic 10x depth (mostly 0-1 reads per cell x SNP)."""
    G = rng.choice([0, 2], size=(n_snp, 3))           # homozygous strain genotypes
    strain_of = np.repeat([0, 1, 2], n_per)
    p_alt = G[:, strain_of].T / 2 * 0.95 + 0.02
    if n_doublet:                                     # BL6 + CAST mixtures
        p_alt = np.vstack([p_alt, np.tile((G[:, 0] + G[:, 2]) / 4 * 0.95 + 0.02, (n_doublet, 1))])
    DP = rng.poisson(0.3, size=(len(p_alt), n_snp))
    if n_shallow:                                     # too few covered SNPs
        p_alt = np.vstack([p_alt, np.full((n_shallow, n_snp), 0.5)])
        DP = np.vstack([DP, np.zeros((n_shallow, n_snp), dtype=int)])
        DP[-n_shallow:, :5] = 1
    AD = rng.binomial(DP, np.clip(p_alt, 0, 1))
    n = len(DP)
    code = np.array(["0/0", "0/1", "1/1"])
    a = ad.AnnData(X=sp.csr_matrix((n, 4)),
                   obs=pd.DataFrame({"pool_id": "p"}, index=[f"p:c{i}" for i in range(n)]))
    a.obs["strain_published"] = pd.array([STRAINS[s] for s in strain_of] + [None] * (n - len(strain_of)),
                                         dtype="string")
    a.uns["genotype"] = {"AD": sp.csr_matrix(AD), "DP": sp.csr_matrix(DP), "barcodes": np.array(a.obs_names)}
    a.uns["snp_info"] = pd.DataFrame({f"gt_{s}": code[G[:, j]] for j, s in enumerate(STRAINS)})
    a.uns["pool_lookup"] = pd.DataFrame({"pool_id": "p", "sample_id": [f"p_{s}" for s in STRAINS],
                                         "strain": STRAINS})
    return a, np.array(STRAINS)[strain_of]


def test_assign_strain_recovers_strains_and_output_columns():
    a, truth = _pool(np.random.default_rng(0))
    res = assign_strain(a)
    assert list(res.columns) == ["pool_id", "cell_id", "strain", "sample_id", "multiplet", "class",
                                 "strain_published"]
    assert res["cell_id"].tolist() == a.obs_names.tolist()
    assert (res["strain"].to_numpy() == truth).mean() > 0.95
    sing = res["class"] == "singlet"
    assert (res.loc[sing, "sample_id"] == "p_" + res.loc[sing, "strain"]).all()


def test_assign_strain_doublets_and_unassigned_get_na():
    a, truth = _pool(np.random.default_rng(1), n_doublet=10, n_shallow=5)
    res = assign_strain(a)
    n = len(truth)
    assert (res["class"].iloc[n:n + 10] == "doublet").mean() >= 0.8
    assert (res["class"].iloc[n + 10:] == "unassigned").all()
    assert res.loc[res["multiplet"], "class"].eq("doublet").all()
    other = res["class"] != "singlet"
    assert res.loc[other, "strain"].isna().all() and res.loc[other, "sample_id"].isna().all()


def test_write_tsv_formats_like_fwrite(tmp_path):
    df = pd.DataFrame({"strain": ["BL6", None], "multiplet": [False, True]})
    write_tsv(df, tmp_path / "x.tsv")
    assert (tmp_path / "x.tsv").read_text() == "strain\tmultiplet\nBL6\tFALSE\n\tTRUE\n"
