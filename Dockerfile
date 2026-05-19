FROM continuumio/miniconda3:23.10.0-1

WORKDIR /workspace

COPY envs/environment.yml .
RUN conda env create -f environment.yml && conda clean -afy

COPY . .

# Activate the conda env for all subsequent RUN / CMD instructions
SHELL ["conda", "run", "-n", "perturbseq", "/bin/bash", "-c"]

ENV PATH /opt/conda/envs/perturbseq/bin:$PATH

CMD ["snakemake", "--cores", "1"]
