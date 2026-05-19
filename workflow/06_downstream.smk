# Stage 6 — Downstream analysis
#
# Aggregates DE results across perturbations and runs:
#   - Gene Set Enrichment Analysis (GSEA) via gseapy
#   - Perturbation-level clustering (based on DE gene signatures)
#   - Summary figure generation (heatmaps, dot plots, pathway enrichment)
# Final outputs land in results/downstream/.

rule downstream_all:
    input:
        "results/downstream/gsea_results.csv",
        "results/downstream/perturbation_clusters.h5ad",
        directory("results/downstream/summary_figures/"),


rule run_downstream:
    input:
        adata="results/normalized/adata_normalized.h5ad",
        de_dir="results/de/",
    output:
        gsea="results/downstream/gsea_results.csv",
        clusters="results/downstream/perturbation_clusters.h5ad",
        figures=directory("results/downstream/summary_figures/"),
    params:
        gene_sets=config["downstream"]["gsea_gene_sets"],
        cluster_resolution=config["downstream"]["perturbation_cluster_resolution"],
    log:
        "logs/downstream/downstream.log"
    script:
        "../scripts/downstream.py"
