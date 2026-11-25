rule fastqc_raw:
    input:
        r1="data/raw/{sample}_R1.fastq.gz",
        r2="data/raw/{sample}_R2.fastq.gz"
    output:
        directory("results/qc/fastqc/{sample}")
    message:
        "STEP 2 — Raw-read QC (FastQC): {wildcards.sample}"
    shell:
        """
        mkdir -p {output}
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][core]} \
          fastqc --outdir {output} {input.r1} {input.r2}
        """

rule trimmomatic:
    input:
        r1="data/raw/{sample}_R1.fastq.gz",
        r2="data/raw/{sample}_R2.fastq.gz"
    output:
        r1="data/processed/{sample}_R1.trim.fastq.gz",
        r2="data/processed/{sample}_R2.trim.fastq.gz",
        r1_unpaired=temp("data/processed/{sample}_R1.unpaired.fastq.gz"),
        r2_unpaired=temp("data/processed/{sample}_R2.unpaired.fastq.gz")
    threads: config["resources_limits"]["threads"]
    message:
        "STEP 3 — Adapter/quality trimming (Trimmomatic): {wildcards.sample}"
    shell:
        """
        mkdir -p data/processed
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][core]} \
          trimmomatic PE -threads {threads} \
            {input.r1} {input.r2} \
            {output.r1} {output.r1_unpaired} \
            {output.r2} {output.r2_unpaired} \
            LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
        """

rule multiqc:
    input:
        expand("results/qc/fastqc/{sample}", sample=SAMPLES)
    output:
        "results/qc/multiqc_report.html"
    message:
        "STEP 2b — Aggregating QC reports (MultiQC)"
    shell:
        """
        mkdir -p results/qc
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][core]} \
          multiqc results/qc/fastqc -o results/qc/ -n multiqc_report
        """
