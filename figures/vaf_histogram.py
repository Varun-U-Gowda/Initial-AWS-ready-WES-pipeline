#!/usr/bin/env python3
"""
vaf_histogram.py — Builds the somatic tumor VAF distribution
histogram, annotated with IGV-confirmed candidate positions.

Input: depth_vaf_raw.txt — generated earlier in this project via:
    bcftools query -f '%CHROM:%POS\t[%SAMPLE=%DP,%AD\t]\n' \
      results/somatic/Pt3-baseline_vs_Pt3-normal.pass.vcf.gz > depth_vaf_raw.txt

Run this script in the same directory as that file.
"""
import matplotlib.pyplot as plt
import numpy as np

TUMOR = "Pt3-baseline"
NORMAL = "Pt3-normal"

# IGV-confirmed candidate VAFs (gene: VAF), for annotation
CANDIDATES = {
    "PTEN": 0.80,
    "MAP2K1": 0.73,
    "DDX3X": 0.78,
    "NF1": 0.30,
    "TSC2": 0.47,
    "PTPN11": 0.06,
}

vafs = []
with open("depth_vaf_raw.txt") as f:
    for line in f:
        parts = line.strip().split("\t")
        if not parts or not parts[0]:
            continue
        sample_data = {}
        for field in parts[1:]:
            if not field or "=" not in field:
                continue
            sample, values = field.split("=", 1)
            sample_data[sample] = values.split(",")
        if TUMOR not in sample_data:
            continue
        try:
            tumor_ad = sample_data[TUMOR][1:]
            ref_count = int(tumor_ad[0])
            alt_count = sum(int(x) for x in tumor_ad[1:] if x != ".")
            total = ref_count + alt_count
            if total > 0:
                vafs.append(alt_count / total)
        except (ValueError, IndexError, KeyError):
            continue

vafs = np.array(vafs)
print(f"Parsed {len(vafs)} variants with computable VAF")

fig, ax = plt.subplots(figsize=(10, 5))
ax.hist(vafs, bins=50, color="#4C72B0", alpha=0.75, edgecolor="white")

colors = plt.cm.tab10(np.linspace(0, 1, len(CANDIDATES)))
for (gene, vaf), color in zip(CANDIDATES.items(), colors):
    ax.axvline(x=vaf, color=color, linestyle="--", linewidth=1.5)
    ax.text(vaf, ax.get_ylim()[1] * 0.95, gene, rotation=90,
            va="top", ha="right", fontsize=9, color=color, fontweight="bold")

ax.set_xlabel("Tumor Variant Allele Frequency (VAF)", fontsize=11)
ax.set_ylabel("Number of variants", fontsize=11)
ax.set_title("Figure 2, Panel A — Somatic Tumor VAF Distribution\n"
             "(dashed lines: IGV-confirmed candidate positions)",
             fontsize=12, fontweight="bold")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.tight_layout()
plt.savefig("02a_vaf_histogram.png", dpi=150, bbox_inches="tight")
print("Saved 02a_vaf_histogram.png")
