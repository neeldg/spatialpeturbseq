# Stage 1 — STARsolo alignment and count matrix generation
#
# Runs STARsolo on paired FASTQ files (cDNA + barcode reads) using a
# pre-built STAR genome index. Outputs per-cell gene expression count
# matrices in the results/alignment/ directory.

SAMPLES, = glob_wildcards(config["data"]["fastq_dir"] + "/{sample}_R1.fastq.gz")


rule alignment_all:
    input:
        expand("results/alignment/{sample}/Solo.out/Gene/filtered/", sample=SAMPLES)


rule star_align:
    input:
        r1=config["data"]["fastq_dir"] + "/{sample}_R1.fastq.gz",
        r2=config["data"]["fastq_dir"] + "/{sample}_R2.fastq.gz",
        genome=config["data"]["genome_dir"],
    output:
        directory("results/alignment/{sample}/Solo.out/Gene/filtered/")
    log:
        "logs/alignment/{sample}.log"
    threads: 8
    shell:
        """
        STAR \
            --soloType CB_UMI_Simple \
            --genomeDir {input.genome} \
            --readFilesIn {input.r2} {input.r1} \
            --readFilesCommand zcat \
            --outSAMtype BAM SortedByCoordinate \
            --outFileNamePrefix results/alignment/{wildcards.sample}/ \
            --runThreadN {threads} \
            2> {log}
        """
