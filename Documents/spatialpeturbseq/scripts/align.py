# align.py — Stage 1: STARsolo alignment
#
# Purpose:
#   Wrapper / post-processing script for STARsolo alignment output.
#   The heavy lifting (STAR execution) is handled by the shell directive in
#   01_alignment.smk. This script can be used for:
#     - Validating STARsolo output directories (checking summary stats)
#     - Merging count matrices across multiple samples into one AnnData
#     - Converting STARsolo filtered/raw directories to AnnData .h5ad format
#
# Inputs (via snakemake.input):
#   - alignment_dir: path to STARsolo Solo.out/Gene/filtered/ directory
#
# Outputs (via snakemake.output):
#   - adata: combined AnnData saved as .h5ad
#
# TODO: implement multi-sample merge logic

import scanpy as sc
import anndata as ad


def load_starsolo_output(alignment_dir: str) -> ad.AnnData:
    # sc.read_10x_mtx reads the barcodes.tsv, features.tsv, matrix.mtx trio
    adata = sc.read_10x_mtx(alignment_dir, var_names="gene_symbols", cache=True)
    return adata


if __name__ == "__main__":
    adata = load_starsolo_output(snakemake.input.alignment_dir)
    adata.write_h5ad(snakemake.output.adata)
