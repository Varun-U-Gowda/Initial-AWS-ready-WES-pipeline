rule align_sort:
    # No scratch-dir dance needed — EC2's EBS volume is one fast, reliable
    # disk. The exFAT sustained-write corruption issue was specific to the
    # external pen drive and doesn't apply here.
    input:
        r1=lambda wc: preprocessed_fastq(wc, 1),
        r2=lambda wc: preprocessed_fastq(wc, 2),
        reference=config["reference"]["fasta"]
    output:
        temp("data/processed/{sample}.sorted.bam")
    threads: config["resources_limits"]["threads"]
    message:
        "STEP 4 — Alignment (BWA-MEM) + sort: {wildcards.sample}"
    shell:
        """
        mkdir -p data/processed
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][core]} bash -c '
          bwa mem -t {threads} -K 10000000 \
            -R "@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}\\tPL:ILLUMINA" \
            {input.reference} {input.r1} {input.r2} | \
          samtools sort -@ {threads} -m {config[resources_limits][samtools_sort_mem]} \
            -o {output}
        '
        """

rule index_bam:
    input:
        "data/processed/{sample}.sorted.bam"
    output:
        temp("data/processed/{sample}.sorted.bam.bai")
    message:
        "STEP 4b — Indexing sorted BAM: {wildcards.sample}"
    shell:
        """
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][core]} \
          samtools index {input}
        """
