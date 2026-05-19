"""
Load GSE146194 count matrix and guide assignments into a single AnnData object.

The raw files use non-standard prefixed filenames (GSM4367979_exp1-5.*)
rather than the bare names scanpy's read_10x_mtx expects, so we load each
component manually and assemble AnnData ourselves.

Usage
-----
    python scripts/load_data.py

Output
------
    data/raw/adata_raw.h5ad   — cells x genes AnnData with guide metadata in .obs
"""

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scanpy as sc
import anndata as ad

# ── Paths ─────────────────────────────────────────────────────────────────────
RAW_DIR = Path("data/raw")
SAMPLE = "GSM4367979_exp1-5"

MATRIX_FILE     = RAW_DIR / f"{SAMPLE}.matrix.mtx.gz"
FEATURES_FILE   = RAW_DIR / f"{SAMPLE}.features.tsv.gz"
BARCODES_FILE   = RAW_DIR / f"{SAMPLE}.barcodes.tsv.gz"
IDENTITIES_FILE = RAW_DIR / f"{SAMPLE}.cell_identities.csv.gz"

OUT_H5AD = RAW_DIR / "adata_raw.h5ad"


# ── 1. Load count matrix ───────────────────────────────────────────────────────
def load_count_matrix() -> ad.AnnData:
    """Read MTX + barcodes + features into an AnnData (cells × genes)."""
    print("Reading count matrix …")
    # MTX is stored genes × barcodes; transpose → cells × genes
    X = scipy.io.mmread(MATRIX_FILE).T.tocsr()

    barcodes = pd.read_csv(BARCODES_FILE, header=None, names=["cell_barcode"])
    features = pd.read_csv(
        FEATURES_FILE,
        header=None,
        sep="\t",
        names=["gene_id", "gene_name", "feature_type"],
    )

    adata = ad.AnnData(
        X=X,
        obs=barcodes.set_index("cell_barcode"),
        var=features.set_index("gene_id"),
    )
    adata.var_names_make_unique()
    print(f"  {adata.n_obs:,} cells × {adata.n_vars:,} genes")
    return adata


# ── 2. Load guide assignments ──────────────────────────────────────────────────
def load_guide_assignments() -> pd.DataFrame:
    """Read cell_identities CSV and return a DataFrame indexed by cell_barcode."""
    print("Reading guide assignments …")
    df = pd.read_csv(IDENTITIES_FILE, index_col="cell_barcode")
    print(f"  {len(df):,} cells with guide assignments")
    print(f"  Columns: {list(df.columns)}")
    print(f"  Unique perturbations: {df['guide_identity'].nunique()}")
    return df


# ── 3. Merge and annotate ──────────────────────────────────────────────────────
def merge(adata: ad.AnnData, guide_df: pd.DataFrame) -> ad.AnnData:
    """
    Left-join guide assignments onto AnnData.obs.
    Cells with no guide record get NaN in guide columns; those are flagged
    as 'unassigned' in the perturbation column.
    """
    print("Merging guide assignments into AnnData.obs …")
    # Normalise good_coverage to bool regardless of whether pandas read it as
    # bool or as "True"/"False" strings (behaviour varies across pandas versions)
    guide_df["good_coverage"] = (
        guide_df["good_coverage"].astype(str).map({"True": True, "False": False})
    )
    adata.obs = adata.obs.join(guide_df, how="left")

    # After the left join, cells absent from the guide table have NaN in every
    # guide column.  Fill boolean columns so they don't stay as object dtype.
    adata.obs["good_coverage"] = (
        adata.obs["good_coverage"].infer_objects(copy=False).fillna(False).astype(bool)
    )

    has_guide = adata.obs["guide_identity"].notna()
    good_cov  = adata.obs["good_coverage"]

    adata.obs["perturbation"] = adata.obs["guide_identity"].where(
        has_guide & good_cov, other="unassigned"
    )

    # Tidy: keep raw guide columns, add a clean boolean for downstream filtering
    adata.obs["guide_assigned"]   = has_guide & good_cov
    adata.obs["guide_umi_count"]  = adata.obs["UMI_count"]
    adata.obs["guide_read_count"] = adata.obs["read_count"]
    adata.obs["gemgroup"]         = adata.obs["gemgroup"].astype("category")

    assigned = adata.obs["guide_assigned"].sum()
    print(f"  {assigned:,} / {adata.n_obs:,} cells assigned to a perturbation")
    print(
        f"  Unassigned: {adata.n_obs - assigned:,} "
        f"({(adata.n_obs - assigned) / adata.n_obs:.1%})"
    )
    return adata


# ── 4. Basic QC metrics ────────────────────────────────────────────────────────
def add_qc_metrics(adata: ad.AnnData) -> ad.AnnData:
    """Annotate cells with nCount, nFeature, and % mitochondrial reads."""
    print("Computing QC metrics …")
    adata.var["mt"] = adata.var["gene_name"].str.startswith("MT-")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    print(
        f"  Median genes/cell: {adata.obs['n_genes_by_counts'].median():.0f}  "
        f"  Median counts/cell: {adata.obs['total_counts'].median():.0f}  "
        f"  Median %mito: {adata.obs['pct_counts_mt'].median():.1f}%"
    )
    return adata


# ── 5. Summary ─────────────────────────────────────────────────────────────────
def print_summary(adata: ad.AnnData) -> None:
    print("\n── AnnData summary ──────────────────────────────────────────")
    print(adata)
    print("\n── obs columns ──────────────────────────────────────────────")
    print(adata.obs.dtypes.to_string())
    print("\n── Perturbation counts (top 20) ─────────────────────────────")
    print(adata.obs["perturbation"].value_counts().head(20).to_string())


# ── Main ───────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    sc.settings.verbosity = 1

    adata      = load_count_matrix()
    guide_df   = load_guide_assignments()
    adata      = merge(adata, guide_df)
    adata      = add_qc_metrics(adata)

    print_summary(adata)

    print(f"\nSaving to {OUT_H5AD} …")
    adata.write_h5ad(OUT_H5AD)
    print("Done.")
