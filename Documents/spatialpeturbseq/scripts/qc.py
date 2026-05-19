# qc.py — Stage 3: Quality control
#
# Purpose:
#   Loads raw count matrix into AnnData, merges guide assignments, and
#   applies sequential QC filters:
#     1. Gene filter: remove genes expressed in fewer than min_cells cells.
#     2. Cell filter: remove cells with fewer than min_genes or more than
#        max_genes expressed genes (likely empty drops or doublets).
#     3. Mitochondrial filter: flag and remove cells where % mito genes
#        exceeds max_pct_mito.
#     4. (Optional) Scrublet doublet detection: score and filter doublets.
#   Generates QC violin and scatter plots. Saves filtered AnnData.
#
# Inputs (via snakemake.input):
#   - count_matrix: raw count matrix directory
#   - guide_assignments: TSV from assign_guides.py
#
# Outputs (via snakemake.output):
#   - adata: QC-filtered AnnData (.h5ad)
#   - violin_plot, scatter_plot: QC diagnostic figures
#
# TODO: implement QC logic and figure generation

import scanpy as sc
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def run_qc(
    count_matrix_dir: str,
    guide_assignments_path: str,
    min_cells: int,
    min_genes: int,
    max_genes: int,
    max_pct_mito: float,
    run_doublet: bool,
) -> sc.AnnData:
    raise NotImplementedError


if __name__ == "__main__":
    adata = run_qc(
        count_matrix_dir=snakemake.input.count_matrix,
        guide_assignments_path=snakemake.input.guide_assignments,
        min_cells=snakemake.params.min_cells,
        min_genes=snakemake.params.min_genes,
        max_genes=snakemake.params.max_genes,
        max_pct_mito=snakemake.params.max_pct_mito,
        run_doublet=snakemake.params.run_doublet,
    )
    adata.write_h5ad(snakemake.output.adata)
