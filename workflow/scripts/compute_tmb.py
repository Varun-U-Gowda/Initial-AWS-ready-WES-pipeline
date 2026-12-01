"""
Computes a depth/VAF-confident somatic TMB estimate, with full provenance.

Called by Snakemake's `script:` directive. Reads:
  - the PASS-only somatic VCF (for per-variant DP/AD)
  - the prioritized somatic candidate table (protein-altering + rare)
  - the measured exon footprint BED

Applies a depth/VAF confidence filter (thresholds from config), restricts
the prioritized candidates to those that also pass it, and reports TMB
as (confident candidate count) / (measured exon Mb) — alongside the
unfiltered TMB for comparison. All numerator/denominator/threshold values
are written to the JSON report so no number is presented without its
provenance.
"""

import json
import subprocess
import pandas as pd

vcf_path = snakemake.input.vcf
prioritized_path = snakemake.input.prioritized
bed_path = snakemake.input.bed
tumor_sample = snakemake.params.tumor
normal_sample = snakemake.params.normal
min_vaf = float(snakemake.params.min_vaf)
min_tumor_dp = int(snakemake.params.min_tumor_dp)
min_normal_dp = int(snakemake.params.min_normal_dp)
bcftools_bin = snakemake.params.bcftools_cmd

out_filtered_tsv = snakemake.output.filtered_tsv
out_report_json = snakemake.output.report_json

# --- 1. Extract per-variant DP/AD via bcftools (same approach verified
#        earlier against raw VCF values and cross-checked with awk) -------
query_cmd = bcftools_cmd_fmt = (
    f"{bcftools_bin} query -f '%CHROM:%POS\\t[%SAMPLE=%DP,%AD\\t]\\n' {vcf_path}"
)
raw = subprocess.run(query_cmd, shell=True, capture_output=True, text=True, check=True).stdout

records = []
for line in raw.splitlines():
    parts = line.strip().split("\t")
    if not parts or not parts[0]:
        continue
    location = parts[0]
    sample_data = {}
    for field in parts[1:]:
        if not field or "=" not in field:
            continue
        sample, values = field.split("=", 1)
        sample_data[sample] = values.split(",")
    if tumor_sample not in sample_data or normal_sample not in sample_data:
        continue
    try:
        tumor_dp = int(sample_data[tumor_sample][0])
        normal_dp = int(sample_data[normal_sample][0])
        tumor_ad = sample_data[tumor_sample][1:]
        ref_count = int(tumor_ad[0])
        alt_count = sum(int(x) for x in tumor_ad[1:] if x != ".")
        tumor_vaf = alt_count / (ref_count + alt_count) if (ref_count + alt_count) > 0 else 0
    except (ValueError, IndexError, KeyError):
        continue
    records.append({"Location": location, "tumor_DP": tumor_dp,
                     "normal_DP": normal_dp, "tumor_VAF": tumor_vaf})

depth_df = pd.DataFrame(records)
total_parsed = len(depth_df)

mask = (
    (depth_df["tumor_VAF"] > min_vaf)
    & (depth_df["tumor_DP"] >= min_tumor_dp)
    & (depth_df["normal_DP"] >= min_normal_dp)
)
confident = depth_df[mask]
total_confident = len(confident)

# --- 2. Merge with the prioritized candidate set --------------------------
prioritized = pd.read_csv(prioritized_path, sep="\t", dtype=str)
unfiltered_count = len(prioritized)

merged = prioritized.merge(confident, on="Location", how="inner")
confident_count = len(merged)
merged.to_csv(out_filtered_tsv, sep="\t", index=False)

# --- 3. Denominator from the measured exon BED ----------------------------
denom_bp = 0
with open(bed_path) as f:
    for line in f:
        cols = line.strip().split("\t")
        if len(cols) >= 3:
            denom_bp += int(cols[2]) - int(cols[1])
denom_mb = denom_bp / 1_000_000

tmb_unfiltered = unfiltered_count / denom_mb
tmb_confident = confident_count / denom_mb

# --- 4. Write full-provenance report --------------------------------------
report = {
    "numerator_unfiltered_prioritized_candidates": unfiltered_count,
    "numerator_depth_vaf_confident_candidates": confident_count,
    "denominator_exon_bed_path": bed_path,
    "denominator_bp": denom_bp,
    "denominator_mb": round(denom_mb, 6),
    "filter_thresholds": {
        "min_tumor_vaf": min_vaf,
        "min_tumor_depth": min_tumor_dp,
        "min_normal_depth": min_normal_dp,
    },
    "total_variants_with_depth_parsed": total_parsed,
    "total_variants_passing_depth_vaf_filter": total_confident,
    "tmb_unfiltered_mut_per_mb": round(tmb_unfiltered, 2),
    "tmb_depth_vaf_confident_mut_per_mb": round(tmb_confident, 2),
    "note": (
        "Denominator uses a general GENCODE exon annotation, not the "
        "original study's exact capture-kit BED (unavailable for this "
        "historical dataset); true on-target TMB is likely modestly "
        "higher than reported here. 'Confident' TMB applies depth/VAF "
        "thresholds matching [cited paper]; 'unfiltered' reflects the "
        "prioritized candidate list without this additional check."
    ),
}

with open(out_report_json, "w") as f:
    json.dump(report, f, indent=2)

print(json.dumps(report, indent=2))
