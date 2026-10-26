rule haplotype_caller:
    # No --pair-hmm-implementation / --smith-waterman overrides — those were
    # only needed to avoid an AVX crash under Rosetta emulation on the M2
    # Mac. Native x86_64 EC2 uses GATK's fast, AVX-optimized default path.
    input:
        bam=f"data/processed/{NORMAL}.final.bam",
        reference=config["reference"]["fasta"]
    output:
        f"results/germline/{NORMAL}.vcf.gz"
    message:
        "STEP 8 — HaplotypeCaller (germline): " + NORMAL
    shell:
        """
        mkdir -p results/germline
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk --java-options "-Xmx{config[resources_limits][java_memory]}" HaplotypeCaller \
            -I {input.bam} -R {input.reference} -O {output}
        """

rule germline_filter:
    input:
        f"results/germline/{NORMAL}.vcf.gz"
    output:
        f"results/germline/{NORMAL}.pass.vcf.gz"
    message:
        "STEP 9 — Germline variant filtration: " + NORMAL
    shell:
        """
        mkdir -p results/germline
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][gatk]} \
          gatk VariantFiltration \
            -V {input} \
            --filter-expression "QD < 2.0" --filter-name "QD2" \
            --filter-expression "FS > 60.0" --filter-name "FS60" \
            -O {output}
        """
