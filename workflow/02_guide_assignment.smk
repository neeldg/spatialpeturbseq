# Stage 2 — Guide RNA assignment
#
# Reads the guide RNA count matrix (from STARsolo Feature Barcoding output
# or a separate CRISPR count file) and assigns each cell to a perturbation
# based on UMI count thresholding. Cells with no guide or multiple guides
# above threshold are flagged. Outputs a per-cell assignment TSV.

rule guide_assignment_all:
    input:
        "results/guide_assignment/guide_assignments.tsv"


rule assign_guides:
    input:
        count_matrix=config["data"]["count_matrix_dir"],
        whitelist=config["data"]["guide_whitelist"],
    output:
        assignments="results/guide_assignment/guide_assignments.tsv",
        stats="results/guide_assignment/assignment_stats.json",
    params:
        min_umi=config["guide_assignment"]["min_guide_umi"],
        max_guides=config["guide_assignment"]["max_guides_per_cell"],
    log:
        "logs/guide_assignment/assign_guides.log"
    script:
        "../scripts/assign_guides.py"
