rule build_exon_bed:
    # General exon annotation used as the TMB/coverage denominator — NOT the
    # original study's exact capture-kit BED (unavailable for this historical
    # dataset). This is an explicit, documented approximation, not a claim
    # of true on-target precision.
    output:
        "exons_merged.bed"
    message:
        "STEP 12 — Building general exon BED (GENCODE) for TMB/coverage denominator"
    shell:
        """
        curl -sO https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz
        zcat gencode.v44.basic.annotation.gtf.gz | awk 'BEGIN{{OFS="\\t"}} $3=="exon" {{print $1, $4-1, $5}}' > exons_raw.bed
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][bedtools]} \
          bash -c "sort -k1,1 -k2,2n exons_raw.bed > exons_sorted.bed && bedtools merge -i exons_sorted.bed > {output}"
        """

rule mosdepth_ontarget:
    input:
        bam="data/processed/{sample}.final.bam",
        bed="exons_merged.bed"
    output:
        summary="results/qc/mosdepth/{sample}_ontarget.mosdepth.summary.txt"
    params:
        prefix=lambda wc: f"results/qc/mosdepth/{wc.sample}_ontarget"
    message:
        "STEP 12b — On-target coverage (mosdepth, GENCODE exon BED): {wildcards.sample}"
    shell:
        """
        mkdir -p results/qc/mosdepth
        docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work {config[containers][mosdepth]} \
          mosdepth --threads 4 --by {input.bed} {params.prefix} {input.bam}
        """

rule compute_tmb:
    input:
        vcf=f"results/somatic/{TUMOR}_vs_{NORMAL}.pass.vcf.gz",
        prioritized=f"results/somatic/{TUMOR}_vs_{NORMAL}.prioritized.tsv",
        bed="exons_merged.bed"
    output:
        filtered_tsv=f"results/somatic/{TUMOR}_vs_{NORMAL}.prioritized.depth_filtered.tsv",
        report_json="results/qc/tmb_report.json"
    params:
        tumor=TUMOR,
        normal=NORMAL,
        min_vaf=config["tmb"]["min_vaf"],
        min_tumor_dp=config["tmb"]["min_tumor_depth"],
        min_normal_dp=config["tmb"]["min_normal_depth"],
        bcftools_cmd=(
            'docker run --rm --user "$(id -u):$(id -g)" -v "$(pwd):/work" -w /work '
            + config["containers"]["core"] + ' bcftools'
        )
    message:
        "STEP 13 — Computing TMB (depth/VAF-confident + unfiltered, with provenance)"
    script:
        "../scripts/compute_tmb.py"
