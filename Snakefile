import pandas as pd

configfile: "config/config.yaml"

samples_df = pd.read_csv(config["samples"], sep="\t").set_index("sample", drop=False)
SAMPLES = list(samples_df["sample"])

TUMOR = config["samples_config"].get("tumor")
NORMAL = config["samples_config"].get("normal")

def preprocessed_fastq(wildcards, mate):
    """
    QC-driven preprocessing decision (config[preprocessing][trim_reads]):
    - true  -> Trimmomatic's trimmed output
    - false -> raw FASTQ directly (Trimmomatic never runs)
    """
    if config["preprocessing"]["trim_reads"]:
        return f"data/processed/{wildcards.sample}_R{mate}.trim.fastq.gz"
    else:
        return f"data/raw/{wildcards.sample}_R{mate}.fastq.gz"

onstart:
    shell("""
        mkdir -p data/raw data/processed \
                 results/qc/fastqc results/germline results/somatic \
                 resources/reference resources/vep_cache logs
    """)

include: "workflow/rules/download.smk"
include: "workflow/rules/qc.smk"
include: "workflow/rules/alignment.smk"
include: "workflow/rules/preprocessing.smk"
include: "workflow/rules/germline.smk"
include: "workflow/rules/somatic.smk"
include: "workflow/rules/annotation.smk"
include: "workflow/rules/tmb.smk"

rule all:
    input:
        f"results/germline/{NORMAL}.prioritized.tsv",
        f"results/somatic/{TUMOR}_vs_{NORMAL}.prioritized.tsv",
        "results/qc/multiqc_report.html"
