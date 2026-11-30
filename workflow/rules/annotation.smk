rule vep_annotate_germline:
    input:
        f"results/germline/{NORMAL}.pass.vcf.gz"
    output:
        f"results/germline/{NORMAL}.vep.tsv"
    params:
        cache=config["vep"]["cache_dir"],
        assembly=config["vep"]["assembly"]
    message:
        "STEP 10 — VEP annotation (germline): " + NORMAL
    shell:
        """
        mkdir -p results/germline
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][core]} \
          bcftools view -f PASS {input} -Oz -o results/germline/{NORMAL}.pass_only.vcf.gz
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][vep]} \
          vep -i results/germline/{NORMAL}.pass_only.vcf.gz --offline --cache --dir_cache {params.cache} \
            --assembly {params.assembly} --tab -o {output} \
            --af_gnomade --af_gnomadg --max_af \
            --check_existing --pick \
            --symbol \
            --force_overwrite
        """

rule vep_annotate_somatic:
    input:
        f"results/somatic/{TUMOR}_vs_{NORMAL}.pass.vcf.gz"
    output:
        f"results/somatic/{TUMOR}_vs_{NORMAL}.vep.tsv"
    params:
        cache=config["vep"]["cache_dir"],
        assembly=config["vep"]["assembly"]
    message:
        "STEP 10 — VEP annotation (somatic): " + TUMOR + " vs " + NORMAL
    shell:
        """
        mkdir -p results/somatic
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][core]} \
          bcftools view -f PASS {input} -Oz -o results/somatic/{TUMOR}_vs_{NORMAL}.pass_only.vcf.gz
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][vep]} \
          vep -i results/somatic/{TUMOR}_vs_{NORMAL}.pass_only.vcf.gz --offline --cache --dir_cache {params.cache} \
            --assembly {params.assembly} --tab -o {output} \
            --af_gnomade --af_gnomadg --max_af \
            --check_existing --pick \
            --symbol \
            --force_overwrite
        """

rule prioritize_germline:
    input:
        f"results/germline/{NORMAL}.vep.tsv"
    output:
        f"results/germline/{NORMAL}.prioritized.tsv"
    params:
        gnomad_max=config["filtering"]["gnomad_af_max"],
        cosmic_census=config["filtering"]["cosmic_cancer_gene_census"]
    message:
        "STEP 11 — Prioritizing germline variants: " + NORMAL
    script:
        "../scripts/prioritize_variants.py"

rule prioritize_somatic:
    input:
        f"results/somatic/{TUMOR}_vs_{NORMAL}.vep.tsv"
    output:
        f"results/somatic/{TUMOR}_vs_{NORMAL}.prioritized.tsv"
    params:
        gnomad_max=config["filtering"]["gnomad_af_max"],
        cosmic_census=config["filtering"]["cosmic_cancer_gene_census"]
    message:
        "STEP 11 — Prioritizing somatic variants: " + TUMOR + " vs " + NORMAL
    script:
        "../scripts/prioritize_variants.py"
