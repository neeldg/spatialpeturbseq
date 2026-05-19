# normalize.py — Stage 4: Normalization and dimensionality reduction
#
# Purpose:
#   Processes QC-filtered AnnData through the standard single-cell
#   normalization workflow:
#     1. Library-size normalization to target_sum counts per cell.
#     2. log1p transformation.
#     3. Highly variable gene (HVG) selection (n_top_genes).
#     4. PCA on HVG-subset (n_pcs components).
#     5. Neighbor graph construction.
#     6. UMAP embedding.
#   Raw counts are preserved in adata.layers["counts"].
#   Saves processed AnnData and a UMAP colored by perturbation.
#
# Inputs (via snakemake.input):
#   - adata: QC-filtered AnnData (.h5ad)
#
# Outputs (via snakemake.output):
#   - adata: normalized AnnData with PCA + UMAP (.h5ad)
#   - umap_plot: UMAP plot colored by perturbation label
#
# TODO: implement normalization and embedding steps

import scanpy as sc
import matplotlib
matplotlib.use("Agg")


def normalize_and_embed(
    adata: sc.AnnData,
    target_sum: float,
    n_top_genes: int,
    n_pcs: int,
    n_neighbors: int,
    umap_min_dist: float,
) -> sc.AnnData:
    raise NotImplementedError


if __name__ == "__main__":
    adata = sc.read_h5ad(snakemake.input.adata)
    adata = normalize_and_embed(
        adata,
        target_sum=snakemake.params.target_sum,
        n_top_genes=snakemake.params.n_top_genes,
        n_pcs=snakemake.params.n_pcs,
        n_neighbors=snakemake.params.n_neighbors,
        umap_min_dist=snakemake.params.umap_min_dist,
    )
    adata.write_h5ad(snakemake.output.adata)
    sc.pl.umap(adata, color="perturbation", save=snakemake.output.umap_plot)
