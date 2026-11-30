rule mutect2:
    input:
        tumor=f"data/processed/{TUMOR}.final.bam",
        normal=f"data/processed/{NORMAL}.final.bam",
        reference=config["reference"]["fasta"]
    output:
        vcf=f"results/somatic/{TUMOR}_vs_{NORMAL}.vcf.gz",
        stats=f"results/somatic/{TUMOR}_vs_{NORMAL}.vcf.gz.stats",
        f1r2=f"results/somatic/{TUMOR}_vs_{NORMAL}.f1r2.tar.gz"
    resources:
        mem_mb=22000
    message:
        "STEP 8 — Mutect2 (somatic): " + TUMOR + " vs " + NORMAL
    shell:
        """
        mkdir -p results/somatic
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk --java-options "-Xmx{config[resources_limits][java_memory]}" Mutect2 \
            -R {input.reference} \
            -I {input.tumor} -I {input.normal} \
            -normal {NORMAL} \
            --f1r2-tar-gz {output.f1r2} \
            -O {output.vcf}
        """

rule learn_read_orientation_model:
    # Catches FFPE/OxoG-style orientation-bias artifacts — Mutect2 calls that
    # only show support from one strand orientation are more likely sequencing
    # artifacts than real mutations. This model is fed into FilterMutectCalls
    # via --ob-priors to down-weight such calls.
    input:
        f"results/somatic/{TUMOR}_vs_{NORMAL}.f1r2.tar.gz"
    output:
        f"results/somatic/{TUMOR}_vs_{NORMAL}.read-orientation-model.tar.gz"
    message:
        "STEP 8d — LearnReadOrientationModel (orientation-bias artifact detection)"
    shell:
        """
        mkdir -p results/somatic
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk LearnReadOrientationModel \
            -I {input} \
            -O {output}
        """

rule get_pileup_summaries:
    input:
        bam="data/processed/{sample}.final.bam",
        reference=config["reference"]["fasta"],
        contam_resource=config["reference"]["contamination_resource"]
    output:
        "results/somatic/{sample}.pileups.table"
    message:
        "STEP 8b — GetPileupSummaries: {wildcards.sample}"
    shell:
        """
        mkdir -p results/somatic
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk GetPileupSummaries \
            -I {input.bam} -R {input.reference} \
            -V {input.contam_resource} -L {input.contam_resource} \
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
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk CalculateContamination \
            -I {input.tumor} -matched {input.normal} \
            -O {output}
        """

rule filter_mutect_calls:
    input:
        vcf=f"results/somatic/{TUMOR}_vs_{NORMAL}.vcf.gz",
        reference=config["reference"]["fasta"],
        contamination="results/qc/contamination.tsv",
        orientation_model=f"results/somatic/{TUMOR}_vs_{NORMAL}.read-orientation-model.tar.gz"
    output:
        f"results/somatic/{TUMOR}_vs_{NORMAL}.pass.vcf.gz"
    message:
        "STEP 9 — FilterMutectCalls"
    shell:
        """
        mkdir -p results/somatic
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk FilterMutectCalls \
            -V {input.vcf} -R {input.reference} \
            --contamination-table {input.contamination} \
            --ob-priors {input.orientation_model} \
            -O {output}
        """
