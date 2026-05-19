# Stage 3 — Quality control
#
# Loads the raw count matrix and guide assignments into AnnData. Applies
# cell and gene filters (min_genes, min_cells, max_pct_mito). Optionally
# runs Scrublet doublet detection. Saves QC plots and the filtered AnnData
# object to results/qc/.

rule qc_all:
    input:
        "results/qc/adata_qc_filtered.h5ad"


rule run_qc:
    input:
        count_matrix=config["data"]["count_matrix_dir"],
        guide_assignments="results/guide_assignment/guide_assignments.tsv",
    output:
        adata="results/qc/adata_qc_filtered.h5ad",
        violin_plot="results/qc/qc_violin.png",
        scatter_plot="results/qc/qc_scatter.png",
    params:
        min_cells=config["qc"]["min_cells"],
        min_genes=config["qc"]["min_genes"],
        max_genes=config["qc"]["max_genes"],
        max_pct_mito=config["qc"]["max_pct_mito"],
        run_doublet=config["qc"]["run_doublet_detection"],
    log:
        "logs/qc/qc.log"
    script:
        "../scripts/qc.py"
