# de_analysis.py — Stage 5: Differential expression
#
# Purpose:
#   Runs pseudo-bulk differential expression for one perturbation vs.
#   non-targeting control using pydeseq2. Workflow:
#     1. Subset AnnData to cells belonging to the target perturbation
#        and the control group.
#     2. Aggregate raw counts per biological replicate (pseudo-bulk).
#        If no replicate metadata is available, treat each cell as a
#        pseudo-replicate (note: inflates power, use with caution).
#     3. Run DESeq2 via pydeseq2: estimate size factors, dispersion,
#        fit NB GLM, Wald test.
#     4. Output results table sorted by adjusted p-value.
#
# Inputs (via snakemake.input):
#   - adata: normalized AnnData (raw counts in .layers["counts"])
#
# Outputs (via snakemake.output):
#   - de_table: CSV with columns gene, baseMean, log2FoldChange,
#               lfcSE, stat, pvalue, padj
#
# Wildcard:
#   - {perturbation}: the perturbation being tested (from checkpoint)
#
# TODO: implement pseudo-bulk aggregation and DESeq2 run

import pandas as pd
import anndata as ad
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def run_deseq2(
    adata: ad.AnnData,
    perturbation: str,
    control: str,
    alpha: float,
    lfc_threshold: float,
) -> pd.DataFrame:
    raise NotImplementedError


if __name__ == "__main__":
    adata = ad.read_h5ad(snakemake.input.adata)
    results = run_deseq2(
        adata,
        perturbation=snakemake.wildcards.perturbation,
        control=snakemake.params.control,
        alpha=snakemake.params.alpha,
        lfc_threshold=snakemake.params.lfc_threshold,
    )
    results.to_csv(snakemake.output.de_table, index=False)
