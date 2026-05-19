# Stage 5 — Differential expression per perturbation
#
# For each guide/perturbation group, runs a pseudo-bulk differential
# expression test (pydeseq2) comparing that group to non-targeting
# control cells. Skips groups with fewer than min_cells_per_group cells.
# Outputs per-perturbation DE result tables to results/de/.

checkpoint get_perturbations:
    input:
        adata="results/normalized/adata_normalized.h5ad",
    output:
        perturbation_list="results/de/perturbation_list.txt",
    run:
        import anndata as ad
        adata = ad.read_h5ad(input.adata)
        min_cells = config["de"]["min_cells_per_group"]
        counts = adata.obs["perturbation"].value_counts()
        valid = counts[counts >= min_cells].index.tolist()
        control = config["de"]["control_guide"]
        valid = [p for p in valid if p != control]
        with open(output.perturbation_list, "w") as f:
            f.write("\n".join(valid))


def de_outputs(wildcards):
    with checkpoints.get_perturbations.get().output[0].open() as f:
        perturbations = f.read().splitlines()
    return expand("results/de/{perturbation}_de_results.csv", perturbation=perturbations)


rule de_all:
    input:
        de_outputs


rule run_de:
    input:
        adata="results/normalized/adata_normalized.h5ad",
    output:
        de_table="results/de/{perturbation}_de_results.csv",
    params:
        control=config["de"]["control_guide"],
        alpha=config["de"]["alpha"],
        lfc_threshold=config["de"]["lfc_threshold"],
    log:
        "logs/de/{perturbation}.log"
    script:
        "../scripts/de_analysis.py"
