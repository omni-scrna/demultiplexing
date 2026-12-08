#!/usr/bin/env python3
"""Genotype demultiplexing module (mixed_genotype), with vireo.

Reads the raw h5ad + called cell barcodes of one pool of a mixed-genotype
dataset (e.g. janssen_kidney_2023) and assigns each called cell to a strain
with vireo (vireoSNP), using the strain genotypes as fixed donor genotypes
(like `vireo -d vireo_ref.vcf -t GT` in the authors' pipeline). Inputs, all
written by ambient-data-download:

  uns['genotype']     {AD, DP, barcodes}: cellsnp-lite allele counts,
                      genotyped barcodes x SNPs; row i = barcodes[i]
  uns['snp_info']     one row per SNP; gt_<strain> = "0/0" | "0/1" | "1/1"
  uns['pool_lookup']  pool_id, sample_id, strain

Assignment follows vireo's donor_ids.tsv rules: singlet probability < 0.9 ->
unassigned, doublet probability >= 0.9 -> doublet, fewer than 10 covered SNPs
-> unassigned. Doublets and unassigned cells get NA for strain and sample_id.

Output columns (formatted like the R modules' fwrite: TRUE/FALSE, empty NA):
  pool_id, cell_id, strain, sample_id, multiplet, class, strain_published
strain_published is the authors' vireo label, kept for comparison.
"""

import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from common import cli  # noqa: E402  (src/common, copied from boilerplate)

OUTPUT_ID = "demultiplexed_tsv"
GT_PROB = {"0/0": [1, 0, 0], "0/1": [0, 1, 0], "1/0": [0, 1, 0], "1/1": [0, 0, 1]}
ASSIGN_THRESHOLD = 0.9
MIN_VARS = 10


# arg parsing (api >= 0.8 passes `--output <id>=<path>` once per output)
def parse_args(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    rest, outputs, i = [], {}, 0
    while i < len(argv):
        if argv[i] == "--output" and i + 1 < len(argv):
            key, _, path = argv[i + 1].partition("=")
            outputs[key] = path
            i += 2
        else:
            rest.append(argv[i])
            i += 1
    p = argparse.ArgumentParser(description="Genotype demultiplexing (vireo)", allow_abbrev=False)
    cli.add_base_args(p)                         # --output_dir, --name
    cli.add_stage_args(p, "demultiplexing")      # --rawdata_h5ad, --called_cells_tsv
    p.add_argument("--min_snp_depth", type=int, default=1,
                   help="drop SNPs with fewer total reads than this across the called cells")
    p.add_argument("--seed", type=int, default=0, help="vireo random seed")
    args = p.parse_args(rest)
    args.outputs = outputs
    return args


def strain_genotypes(snp_info):
    """(strains, GT_prior) from uns['snp_info']: GT_prior is SNPs x strains x 3
    (P(0/0), P(0/1), P(1/1)); missing genotypes are uniform, as in vireo."""
    gt_cols = [c for c in snp_info.columns if c.startswith("gt_")]
    if not gt_cols:
        raise ValueError("uns['snp_info'] has no gt_<strain> columns")
    prior = np.full((len(snp_info), len(gt_cols), 3), 1 / 3)
    for j, c in enumerate(gt_cols):
        codes = snp_info[c].astype("string").fillna(".").str.replace("|", "/", regex=False).to_numpy()
        for code, prob in GT_PROB.items():
            prior[codes == code, j, :] = prob
    return [c[3:] for c in gt_cols], prior


def allele_counts(adata):
    """AD, DP (cells x SNPs, csr) in adata.obs_names order, from uns['genotype'].
    Cells that were not genotyped get zero rows."""
    g = adata.uns["genotype"]
    idx = pd.Index(np.asarray(g["barcodes"]).astype(str)).get_indexer(adata.obs_names.astype(str))
    keep = sp.diags((idx >= 0).astype(np.float64))
    rows = np.where(idx >= 0, idx, 0)
    return (sp.csr_matrix(keep @ sp.csr_matrix(g["AD"])[rows]),
            sp.csr_matrix(keep @ sp.csr_matrix(g["DP"])[rows]))


def assign_strain(adata, min_snp_depth=1, seed=0):
    """Run vireo with the known strain genotypes; return the output table."""
    from vireoSNP import vireo_wrap

    for key in ("genotype", "snp_info", "pool_lookup"):
        if key not in adata.uns:
            raise ValueError(f"uns['{key}'] missing -- is this a mixed_genotype dataset?")
    strains, GT_prior = strain_genotypes(pd.DataFrame(adata.uns["snp_info"]))

    # vireo wants SNPs x cells; drop SNPs without reads
    AD, DP = (m.T.tocsr().astype(np.float64) for m in allele_counts(adata))
    keep = np.asarray(DP.sum(axis=1)).ravel() >= max(min_snp_depth, 1)
    AD, DP, GT_prior = AD[keep], DP[keep], GT_prior[keep]
    print(f"  vireo: {adata.n_obs} cells, {keep.sum()} SNPs with reads, strains {strains}")

    res = vireo_wrap(AD, DP, GT_prior=GT_prior, n_donor=len(strains), learn_GT=False,
                     n_init=1, check_doublet=True, random_seed=seed)

    # vireo's write_donor_id() rules
    ID_prob, doublet_prob = res["ID_prob"], res["doublet_prob"]
    n_vars = np.asarray((DP > 0).sum(axis=0)).ravel()
    cls = np.full(adata.n_obs, "singlet", dtype=object)
    cls[ID_prob.max(axis=1) < ASSIGN_THRESHOLD] = "unassigned"
    cls[doublet_prob.max(axis=1) >= ASSIGN_THRESHOLD] = "doublet"
    cls[n_vars < MIN_VARS] = "unassigned"
    best = np.asarray(strains, dtype=object)[ID_prob.argmax(axis=1)]

    # output table; sample_id from pool_lookup, like the HTO module
    out = pd.DataFrame({
        "pool_id": adata.obs["pool_id"].astype(str).to_numpy(),
        "cell_id": adata.obs_names.to_numpy(),
        "strain": np.where(cls == "singlet", best, None),
    })
    lookup = pd.DataFrame(adata.uns["pool_lookup"])[["pool_id", "strain", "sample_id"]].astype(str)
    out = out.merge(lookup, on=["pool_id", "strain"], how="left")
    out["multiplet"] = cls == "doublet"
    out["class"] = cls
    if "strain_published" in adata.obs:
        out["strain_published"] = adata.obs["strain_published"].astype("string").to_numpy()
    return out


def write_tsv(df, path):
    """Write like data.table::fwrite in the R modules: TRUE/FALSE, empty for NA."""
    out = df.copy()
    for col in out.columns:
        if out[col].dtype == bool:
            out[col] = np.where(out[col], "TRUE", "FALSE")
    out.to_csv(path, sep="\t", index=False, na_rep="")


def main():
    args = parse_args()
    print(f"Full command: {' '.join(sys.argv)}")
    for k, v in vars(args).items():
        print(f"  {k}: {v}")

    print("  reading raw h5ad + called cell barcodes ..")
    called = pd.read_csv(args.called_cells_tsv, sep="\t", dtype={"cell_id": str})["cell_id"]
    raw = ad.read_h5ad(args.rawdata_h5ad, backed="r")
    adata = raw[raw.obs_names[raw.obs_names.isin(called)]].to_memory()

    print("  demultiplexing strains (vireo, known genotypes) ..")
    result = assign_strain(adata, min_snp_depth=args.min_snp_depth, seed=args.seed)
    print("  classification counts:\n" + result.groupby(["class", "strain"], dropna=False).size().to_string())

    path = Path(args.outputs.get(OUTPUT_ID, Path(args.output_dir) / f"{args.name}_demultiplexed.tsv"))
    path.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(result, path)
    print(f"  wrote: {path}")


if __name__ == "__main__":
    main()
