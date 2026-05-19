# Perturb-seq Pipeline

End-to-end Snakemake workflow for processing Perturb-seq (CRISPR screen + single-cell RNA-seq) data: from raw FASTQ alignment through guide assignment, QC, normalization, differential expression, and downstream pathway analysis.

---

## Pipeline Stages

| Stage | Snakemake file | Script | Description |
|-------|---------------|--------|-------------|
| 1 | `workflow/01_alignment.smk` | `scripts/align.py` | STARsolo alignment & count matrix generation |
| 2 | `workflow/02_guide_assignment.smk` | `scripts/assign_guides.py` | Guide RNA assignment via count thresholding |
| 3 | `workflow/03_qc.smk` | `scripts/qc.py` | Cell/gene QC, mitochondrial %, doublet detection |
| 4 | `workflow/04_normalization.smk` | `scripts/normalize.py` | Normalization, log1p, HVG selection, PCA, UMAP |
| 5 | `workflow/05_de.smk` | `scripts/de_analysis.py` | Differential expression per perturbation (pydeseq2) |
| 6 | `workflow/06_downstream.smk` | `scripts/downstream.py` | GSEA, perturbation clustering, summary outputs |

---

## Dataset

- **Input:** Raw FASTQ files or pre-generated count matrices in `data/`
- **Guide library:** CRISPR guide RNA reference in `data/guides/`
- **Genome:** Reference genome + GTF in `data/genome/`

Place raw data under `data/` (gitignored). Expected layout:

```
data/
  fastq/          # raw FASTQ files
  genome/         # STAR genome index or FASTA + GTF
  guides/         # guide RNA library whitelist
  count_matrices/ # optional pre-computed STARsolo output
```

---

## How to Run

### 1. Install the environment

```bash
conda env create -f envs/environment.yml
conda activate perturbseq
```

### 2. Configure

Edit `config/config.yaml` to set dataset paths and parameters.

### 3. Dry run (check DAG)

```bash
snakemake -n --cores 1
```

### 4. Full run

```bash
snakemake --cores <N> --use-conda
```

### 5. Run in container

```bash
docker build -t perturbseq-pipeline .
docker run --rm -v $(pwd):/workspace perturbseq-pipeline \
    snakemake --cores <N>
```

---

## Configuration

All tunable parameters live in `config/config.yaml`. Key options:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `min_cells` | 3 | Min cells a gene must appear in |
| `min_genes` | 200 | Min genes per cell |
| `max_pct_mito` | 20 | Max mitochondrial gene % per cell |
| `n_top_genes` | 2000 | Number of highly variable genes |
| `n_pcs` | 50 | PCs for dimensionality reduction |

---

## Results

Output files are written to `results/` (gitignored):

```
results/
  alignment/       # STARsolo outputs
  guide_assignment/ # per-cell guide assignments
  qc/              # QC plots and filtered AnnData
  normalized/      # normalized AnnData, UMAP coords
  de/              # differential expression tables
  downstream/      # GSEA results, clustering, figures
```

---

## Requirements

See `envs/environment.yml`. Core dependencies: Python 3.10, Snakemake, Scanpy, AnnData, pydeseq2, gseapy. 

[ndg]
