rule mark_duplicates:
    input:
        bam="data/processed/{sample}.sorted.bam",
        bai="data/processed/{sample}.sorted.bam.bai"
    output:
        bam=temp("data/processed/{sample}.dedup.bam"),
        metrics="results/qc/{sample}.dup_metrics.txt"
    message:
        "STEP 5 — MarkDuplicates: {wildcards.sample}"
    shell:
        """
        mkdir -p data/processed results/qc
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk --java-options "-Xmx{config[resources_limits][java_memory]}" MarkDuplicates \
            -I {input.bam} -O {output.bam} -M {output.metrics}
        """

rule base_recalibrator:
    input:
        bam="data/processed/{sample}.dedup.bam",
        reference=config["reference"]["fasta"],
        known=config["reference"]["known_sites"]
    output:
        temp("data/processed/{sample}.recal.table")
    params:
        known_args=lambda wc, input: " ".join(f"--known-sites {k}" for k in input.known)
    message:
        "STEP 6 — BaseRecalibrator: {wildcards.sample}"
    shell:
        """
        mkdir -p data/processed
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk --java-options "-Xmx{config[resources_limits][java_memory]}" BaseRecalibrator \
            -I {input.bam} -R {input.reference} \
            {params.known_args} \
            -O {output}
        """

rule apply_bqsr:
    input:
        bam="data/processed/{sample}.dedup.bam",
        table="data/processed/{sample}.recal.table",
        reference=config["reference"]["fasta"]
    output:
        "data/processed/{sample}.final.bam"
    message:
        "STEP 7 — ApplyBQSR: {wildcards.sample}"
    shell:
        """
        mkdir -p data/processed
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk --java-options "-Xmx{config[resources_limits][java_memory]}" ApplyBQSR \
            -I {input.bam} -R {input.reference} \
            --bqsr-recal-file {input.table} \
            -O {output}
        """
