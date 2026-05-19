# downstream.py — Stage 6: Downstream analysis
#
# Purpose:
#   Aggregates all per-perturbation DE results and performs:
#     1. Gene Set Enrichment Analysis (GSEA) via gseapy:
#          - Ranked GSEA using log2FC-ranked gene lists per perturbation.
#          - Gene sets from MSigDB Hallmarks and KEGG (configurable).
#     2. Perturbation-level clustering:
#          - Build a perturbation x gene score matrix from DE results.
#          - Cluster perturbations by transcriptional similarity (Leiden).
#          - Store cluster labels in a summary AnnData.
#     3. Summary figures:
#          - Heatmap of top DE genes across perturbations.
#          - Dot plot of significant GSEA pathways per perturbation.
#          - UMAP colored by perturbation cluster.
#
# Inputs (via snakemake.input):
#   - adata: normalized AnnData (.h5ad)
#   - de_dir: directory containing per-perturbation DE CSVs
#
# Outputs (via snakemake.output):
#   - gsea: aggregated GSEA results CSV
#   - clusters: perturbation-cluster AnnData (.h5ad)
#   - figures: directory of saved figures
#
# TODO: implement GSEA, clustering, and figure generation

import os
import glob
import pandas as pd
import anndata as ad
import gseapy as gp
import matplotlib
matplotlib.use("Agg")


def run_gsea_per_perturbation(
    de_results: dict[str, pd.DataFrame], gene_sets: list[str]
) -> pd.DataFrame:
    raise NotImplementedError


def cluster_perturbations(
    de_results: dict[str, pd.DataFrame], resolution: float
) -> ad.AnnData:
    raise NotImplementedError


def make_summary_figures(
    adata: ad.AnnData,
    perturbation_clusters: ad.AnnData,
    gsea_results: pd.DataFrame,
    output_dir: str,
) -> None:
    raise NotImplementedError


if __name__ == "__main__":
    de_files = glob.glob(os.path.join(snakemake.input.de_dir, "*_de_results.csv"))
    de_results = {
        os.path.basename(f).replace("_de_results.csv", ""): pd.read_csv(f)
        for f in de_files
    }

    gsea_results = run_gsea_per_perturbation(de_results, snakemake.params.gene_sets)
    gsea_results.to_csv(snakemake.output.gsea, index=False)

    adata_clusters = cluster_perturbations(
        de_results, snakemake.params.cluster_resolution
    )
    adata_clusters.write_h5ad(snakemake.output.clusters)

    adata = ad.read_h5ad(snakemake.input.adata)
    os.makedirs(snakemake.output.figures, exist_ok=True)
    make_summary_figures(adata, adata_clusters, gsea_results, snakemake.output.figures)
