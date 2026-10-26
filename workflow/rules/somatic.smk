rule mutect2:
    input:
        tumor=f"data/processed/{TUMOR}.final.bam",
        normal=f"data/processed/{NORMAL}.final.bam",
        reference=config["reference"]["fasta"]
    output:
        vcf=f"results/somatic/{TUMOR}_vs_{NORMAL}.vcf.gz",
        stats=f"results/somatic/{TUMOR}_vs_{NORMAL}.vcf.gz.stats"
    message:
        "STEP 8 — Mutect2 (somatic): " + TUMOR + " vs " + NORMAL
    shell:
        """
        mkdir -p results/somatic
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk --java-options "-Xmx{config[resources_limits][java_memory]}" Mutect2 \
            -R {input.reference} \
            -I {input.tumor} -I {input.normal} \
            -normal {NORMAL} \
            -O {output.vcf}
        """

rule get_pileup_summaries:
    input:
        bam="data/processed/{sample}.final.bam",
        reference=config["reference"]["fasta"]
    output:
        "results/somatic/{sample}.pileups.table"
    message:
        "STEP 8b — GetPileupSummaries: {wildcards.sample}"
    shell:
        """
        mkdir -p results/somatic
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk GetPileupSummaries \
            -I {input.bam} -R {input.reference} \
            -O {output}
        """

rule calculate_contamination:
    input:
        tumor=f"results/somatic/{TUMOR}.pileups.table",
        normal=f"results/somatic/{NORMAL}.pileups.table"
    output:
        "results/qc/contamination.tsv"
    message:
        "STEP 8c — CalculateContamination"
    shell:
        """
        mkdir -p results/qc
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk CalculateContamination \
            -I {input.tumor} -matched {input.normal} \
            -O {output}
        """

rule filter_mutect_calls:
    input:
        vcf=f"results/somatic/{TUMOR}_vs_{NORMAL}.vcf.gz",
        reference=config["reference"]["fasta"],
        contamination="results/qc/contamination.tsv"
    output:
        f"results/somatic/{TUMOR}_vs_{NORMAL}.pass.vcf.gz"
    message:
        "STEP 9 — FilterMutectCalls"
    shell:
        """
        mkdir -p results/somatic
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk FilterMutectCalls \
            -V {input.vcf} -R {input.reference} \
            --contamination-table {input.contamination} \
            -O {output}
        """
