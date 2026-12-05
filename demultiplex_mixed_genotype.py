#!/usr/bin/env python3
"""Genotype demultiplexing module (mixed_genotype), with vireo.

Reads the raw h5ad + called cell barcodes (post CELLCALL) of one pool of a
mixed-genotype dataset (e.g. janssen_kidney_2023) and assigns each called
cell to a strain, or flags it as a doublet / unassigned, with vireo
(vireoSNP) run on the cellsnp-lite allele counts stored by DATA_RAW:

  uns['genotype']          {AD, DP, barcodes}: genotyped barcodes x SNPs
                           (ALT reads, total reads); row i = barcodes[i]
  uns['snp_info']          one row per SNP column; gt_<strain> = "0/0" | "0/1" | "1/1"
  uns['pool_lookup']       pool_id, sample_id, strain

--genotype_mode
  known  (default) vireo with the strain genotypes as fixed donor genotypes,
         like `vireo -d vireo_ref.vcf -t GT` in the authors' pipeline; cells
         come out labelled with the strain names.
  blind  vireo learns the genotypes itself (n_donor = number of strains);
         donors are then named by the closest strain genotype.

Assignment follows vireo's own donor_ids.tsv rules: singlet probability < 0.9
-> unassigned, doublet probability >= 0.9 -> doublet, fewer than 10 covered
SNPs -> unassigned.

Output: the same columns, order and formatting as the R demux modules
(pool_id, cell_id, <label>, sample_id, multiplet; TRUE/FALSE; empty for NA),
followed by vireo details:
  pool_id, cell_id, strain, sample_id, multiplet,
  class, prob_max, prob_doublet, n_vars, strain_published
sample_id is "{pool_id}_{strain}", empty for doublets and unassigned cells
(like the HTO module's negatives).
strain_published is the authors' vireo label (from DATA_RAW), for comparison.
"""

import argparse
import sys
from itertools import combinations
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


def strip_output_args(argv):
    """api >= 0.8 passes `--output <id>=<path>` once per output; take them out."""
    rest, outputs, i = [], {}, 0
    while i < len(argv):
        if argv[i] == "--output" and i + 1 < len(argv):
            key, _, path = argv[i + 1].partition("=")
            outputs[key] = path
            i += 2
        else:
            rest.append(argv[i])
            i += 1
    return rest, outputs


def parse_args(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    rest, outputs = strip_output_args(argv)
    p = argparse.ArgumentParser(description="Genotype demultiplexing (vireo)", allow_abbrev=False)
    cli.add_base_args(p)                         # --output_dir, --name
    cli.add_stage_args(p, "demultiplexing")      # --rawdata_h5ad, --called_cells_tsv
    p.add_argument("--genotype_mode", choices=["known", "blind"], default="known",
                   help="known: strain genotypes as fixed donor genotypes; blind: vireo learns them")
    p.add_argument("--min_snp_depth", type=int, default=1,
                   help="drop SNPs with fewer total reads than this across the called cells")
    p.add_argument("--seed", type=int, default=0, help="vireo random seed")
    p.add_argument("--n_init", type=int, default=50, help="vireo initialisations (blind mode only)")
    args = p.parse_args(rest)
    args.outputs = outputs
    return args


def output_path(args):
    if OUTPUT_ID in args.outputs:
        return Path(args.outputs[OUTPUT_ID])
    return Path(args.output_dir) / f"{args.name}_demultiplexed.tsv"


def strain_genotypes(snp_info):
    """(strains, GT_prior) from uns['snp_info']: GT_prior is SNPs x strains x 3
    (P(0/0), P(0/1), P(1/1)); missing / unknown genotypes are uniform, as in vireo."""
    gt_cols = [c for c in snp_info.columns if c.startswith("gt_")]
    if not gt_cols:
        raise ValueError("uns['snp_info'] has no gt_<strain> columns")
    strains = [c[3:] for c in gt_cols]
    prior = np.full((len(snp_info), len(strains), 3), 1 / 3)
    for j, c in enumerate(gt_cols):
        codes = snp_info[c].astype("string").fillna(".").str.replace("|", "/", regex=False).to_numpy()
        for code, prob in GT_PROB.items():
            prior[codes == code, j, :] = prob
    return strains, prior


def allele_counts(adata, cells=None):
    """AD, DP (cells x SNPs, csr) for `cells` (default: adata.obs_names).

    Read from uns['genotype'] = {AD, DP, barcodes}: genotyped barcodes x SNPs,
    row i = barcodes[i]. Cells that were not genotyped get zero rows. Returns
    None when the dataset has no allele counts."""
    g = adata.uns.get("genotype") if hasattr(adata.uns, "get") else None
    if g is None or "AD" not in g or "DP" not in g:
        return None
    cells = adata.obs_names if cells is None else cells
    bcs = pd.Index(np.asarray(g["barcodes"]).astype(str))
    idx = bcs.get_indexer(pd.Index(cells).astype(str))
    present = idx >= 0
    keep = sp.diags(present.astype(np.float64))

    def rows(M):
        M = sp.csr_matrix(M)
        return sp.csr_matrix(keep @ M[np.where(present, idx, 0)])

    return rows(g["AD"]), rows(g["DP"])


def assign(ID_prob, doublet_prob, n_vars, donor_names):
    """vireo's write_donor_id() rules."""
    prob_max = ID_prob.max(axis=1)
    prob_doublet = doublet_prob.max(axis=1) if doublet_prob.size else np.zeros(len(prob_max))
    best = np.asarray(donor_names, dtype=object)[ID_prob.argmax(axis=1)]
    cls = np.full(len(best), "singlet", dtype=object)
    cls[prob_max < ASSIGN_THRESHOLD] = "unassigned"
    cls[prob_doublet >= ASSIGN_THRESHOLD] = "doublet"
    cls[n_vars < MIN_VARS] = "unassigned"
    strain = np.where(cls == "singlet", best, None)
    return strain, cls, prob_max, prob_doublet


def run_vireo(AD, DP, GT_prior, mode, n_init=50, seed=0):
    """AD, DP: SNPs x cells. Returns (ID_prob, doublet_prob, donor order index).
    In blind mode the learned donors are matched to the closest strain."""
    from vireoSNP import vireo_wrap
    from vireoSNP.utils.vireo_base import optimal_match

    n_donor = GT_prior.shape[1]
    if mode == "known":
        res = vireo_wrap(AD, DP, GT_prior=GT_prior, n_donor=n_donor, learn_GT=False,
                         n_init=1, check_doublet=True, random_seed=seed)
        order = np.arange(n_donor)
    else:
        res = vireo_wrap(AD, DP, n_donor=n_donor, learn_GT=True, n_init=n_init,
                         n_extra_donor=int(round(np.sqrt(n_donor))),
                         check_doublet=True, random_seed=seed)
        # idx[k] = learned donor that best matches strain k
        order = np.asarray(optimal_match(GT_prior, res["GT_prob"])[1])
    return res["ID_prob"][:, order], res["doublet_prob"], order


def demultiplex(adata, mode="known", min_snp_depth=1, n_init=50, seed=0):
    counts = allele_counts(adata)
    if counts is None:
        raise ValueError("uns['genotype'] AD/DP missing -- is this a mixed_genotype dataset?")
    if "snp_info" not in adata.uns:
        raise ValueError("uns['snp_info'] missing")
    strains, GT_prior = strain_genotypes(pd.DataFrame(adata.uns["snp_info"]))

    # vireo wants SNPs x cells
    AD = counts[0].T.tocsr().astype(np.float64)
    DP = counts[1].T.tocsr().astype(np.float64)
    keep = np.asarray(DP.sum(axis=1)).ravel() >= max(min_snp_depth, 1)
    AD, DP, GT_prior = AD[keep], DP[keep], GT_prior[keep]
    print(f"  vireo ({mode}): {adata.n_obs} cells, {keep.sum()} SNPs with reads, strains {strains}")

    ID_prob, doublet_prob, order = run_vireo(AD, DP, GT_prior, mode, n_init=n_init, seed=seed)
    if ID_prob.max(axis=1).mean() < 1.5 / ID_prob.shape[1]:
        print("  WARNING: vireo returned near-uniform donor probabilities; "
              "the assignment failed (try --genotype_mode known)")
    n_vars = np.asarray((DP > 0).sum(axis=0)).ravel()
    strain, cls, prob_max, prob_doublet = assign(ID_prob, doublet_prob, n_vars, strains)

    pool_id = adata.obs["pool_id"].astype(str).to_numpy() if "pool_id" in adata.obs \
        else np.array([c.split(":")[0] for c in adata.obs_names])
    out = pd.DataFrame({
        "pool_id": pool_id,
        "cell_id": adata.obs_names.to_numpy(),
        "strain": strain,
        "sample_id": [f"{p}_{s}" if s is not None else None for p, s in zip(pool_id, strain)],
        "multiplet": cls == "doublet",
        "class": cls,
        "prob_max": prob_max,
        "prob_doublet": prob_doublet,
        "n_vars": n_vars,
    })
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

    called = pd.read_csv(args.called_cells_tsv, sep="\t", dtype={"cell_id": str})["cell_id"]
    raw = ad.read_h5ad(args.rawdata_h5ad, backed="r")
    keep = raw.obs_names[raw.obs_names.isin(called)]
    print(f"  {len(called)} called cells, {len(keep)} found in the raw h5ad")
    adata = raw[keep].to_memory()

    result = demultiplex(adata, mode=args.genotype_mode, min_snp_depth=args.min_snp_depth,
                         n_init=args.n_init, seed=args.seed)
    counts = result.groupby(["class", "strain"], dropna=False).size()
    print("  assignments:\n" + counts.to_string())
    if "strain_published" in result:
        both = result["strain"].notna() & result["strain_published"].isin(
            [s for s in result["strain"].dropna().unique()])
        if both.any():
            agree = (result.loc[both, "strain"] == result.loc[both, "strain_published"]).mean()
            print(f"  agreement with published vireo labels (cells singlet in both): {agree:.4f} "
                  f"({both.sum()} cells)")

    path = output_path(args)
    path.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(result, path)
    print(f"  wrote: {path}")


if __name__ == "__main__":
    main()
