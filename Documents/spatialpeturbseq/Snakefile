configfile: "config/config.yaml"

include: "workflow/01_alignment.smk"
include: "workflow/02_guide_assignment.smk"
include: "workflow/03_qc.smk"
include: "workflow/04_normalization.smk"
include: "workflow/05_de.smk"
include: "workflow/06_downstream.smk"


rule all:
    input:
        "results/downstream/gsea_results.csv",
        "results/downstream/perturbation_clusters.h5ad",
        "results/downstream/summary_figures/",
