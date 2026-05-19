# Stage 4 — Normalization and dimensionality reduction
#
# Takes the QC-filtered AnnData and performs: library-size normalization,
# log1p transform, highly variable gene (HVG) selection, PCA, neighbor
# graph construction, and UMAP embedding. Saves the processed AnnData
# (with obsm embeddings) to results/normalized/.

rule normalization_all:
    input:
        "results/normalized/adata_normalized.h5ad"


rule normalize:
    input:
        adata="results/qc/adata_qc_filtered.h5ad",
    output:
        adata="results/normalized/adata_normalized.h5ad",
        umap_plot="results/normalized/umap_perturbations.png",
    params:
        target_sum=config["normalization"]["target_sum"],
        n_top_genes=config["normalization"]["n_top_genes"],
        n_pcs=config["normalization"]["n_pcs"],
        n_neighbors=config["normalization"]["n_neighbors"],
        umap_min_dist=config["normalization"]["umap_min_dist"],
    log:
        "logs/normalization/normalize.log"
    script:
        "../scripts/normalize.py"
