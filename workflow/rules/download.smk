def run_for(sample):
    return samples_df.loc[sample, "run"]

rule prefetch_sra:
    output:
        temp("data/raw/{sample}.sra_done")
    params:
        run=lambda wc: run_for(wc.sample)
    message:
        "STEP 1 — Download (SRA prefetch): {wildcards.sample} ({params.run})"
    shell:
        """
        mkdir -p data/raw
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][core]} \
          prefetch {params.run} -O data/raw/
        touch {output}
        """

rule fasterq_dump:
    input:
        "data/raw/{sample}.sra_done"
    output:
        r1="data/raw/{sample}_R1.fastq.gz",
        r2="data/raw/{sample}_R2.fastq.gz"
    params:
        run=lambda wc: run_for(wc.sample)
    threads: config["resources_limits"]["threads"]
    message:
        "STEP 1 — FASTQ extraction (fasterq-dump): {wildcards.sample} ({params.run})"
    shell:
        """
        mkdir -p data/raw
        docker run --rm -v "$(pwd):/work" -w /work {config[containers][core]} \
          fasterq-dump --split-files --threads {threads} \
            --disk-limit 100G --disk-limit-tmp 100G \
            -O data/raw/ data/raw/{params.run}/{params.run}.sra
        rm -rf data/raw/{params.run}
        gzip data/raw/{params.run}_1.fastq
        gzip data/raw/{params.run}_2.fastq
        mv data/raw/{params.run}_1.fastq.gz {output.r1}
        mv data/raw/{params.run}_2.fastq.gz {output.r2}
        """
