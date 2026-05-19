# assign_guides.py — Stage 2: Guide RNA assignment
#
# Purpose:
#   Assigns each cell barcode to a CRISPR perturbation based on guide RNA
#   UMI counts. Strategy:
#     1. Load guide count matrix (cells x guides).
#     2. Filter: a guide is "detected" in a cell if its UMI count >= min_umi.
#     3. Cells with exactly one detected guide are assigned that perturbation.
#     4. Cells with zero detected guides → "unassigned".
#     5. Cells with >max_guides detected guides → "multiplet".
#   Outputs a TSV with columns: cell_barcode, perturbation, assignment_status.
#
# Inputs (via snakemake.input):
#   - count_matrix: path to guide count matrix directory (10x MTX or CSV)
#   - whitelist: guide whitelist TSV (guide_id, target_gene)
#
# Outputs (via snakemake.output):
#   - assignments: per-cell assignment TSV
#   - stats: JSON summary (n_assigned, n_unassigned, n_multiplet)
#
# TODO: implement count matrix loading and thresholding logic

import json
import pandas as pd
import scanpy as sc


def load_guide_counts(count_matrix_dir: str) -> pd.DataFrame:
    # Load guide UMI count matrix; returns DataFrame (cells x guides)
    raise NotImplementedError


def assign_perturbations(
    guide_counts: pd.DataFrame, min_umi: int, max_guides: int
) -> pd.DataFrame:
    # Apply UMI threshold and assign perturbation labels
    raise NotImplementedError


if __name__ == "__main__":
    guide_counts = load_guide_counts(snakemake.input.count_matrix)
    assignments = assign_perturbations(
        guide_counts,
        min_umi=snakemake.params.min_umi,
        max_guides=snakemake.params.max_guides,
    )
    assignments.to_csv(snakemake.output.assignments, sep="\t", index=False)

    stats = assignments["assignment_status"].value_counts().to_dict()
    with open(snakemake.output.stats, "w") as f:
        json.dump(stats, f, indent=2)
