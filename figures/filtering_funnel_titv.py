import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

# --- Panel A: Filtering funnel ---
germline_stages = ["Raw annotated\nvariants", "Final prioritized\ncandidates"]
germline_counts = [352603, 199]

somatic_stages = ["PASS\nvariants", "Prioritized\n(protein-altering,\nrare)", "Depth/VAF\nconfident"]
somatic_counts = [8297, 1292, 1132]

x_g = np.arange(len(germline_stages))
x_s = np.arange(len(somatic_stages)) + len(germline_stages) + 1

ax1.set_yscale('log')
bars_g = ax1.bar(x_g, germline_counts, color='#4C72B0', width=0.6, label='Germline')
bars_s = ax1.bar(x_s, somatic_counts, color='#DD8452', width=0.6, label='Somatic')

all_x = list(x_g) + list(x_s)
all_labels = germline_stages + somatic_stages
ax1.set_xticks(all_x)
ax1.set_xticklabels(all_labels, fontsize=9)

for bars, counts in [(bars_g, germline_counts), (bars_s, somatic_counts)]:
    for bar, count in zip(bars, counts):
        ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height()*1.15,
                  f'{count:,}', ha='center', fontsize=10, fontweight='bold')

ax1.set_ylabel('Variant count (log scale)', fontsize=11)
ax1.set_title('Panel A — Variant Filtering Funnel', fontsize=12, fontweight='bold')
ax1.legend(loc='upper right')
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)

# --- Panel B: Ti/Tv comparison ---
categories = ['Genome-wide\n(germline)', 'Exon-restricted\n(germline)']
values = [2.09, 2.42]
expected_range = (2.8, 3.3)

colors = ['#95A5A6', '#2E86AB']
bars2 = ax2.bar(categories, values, color=colors, width=0.5)

ax2.axhspan(expected_range[0], expected_range[1], alpha=0.15, color='green',
            label=f'Expected exonic range ({expected_range[0]}-{expected_range[1]})')
ax2.axhline(y=1.0, color='red', linestyle='--', alpha=0.5, linewidth=1,
            label='Random/artifact baseline (~1.0)')

for bar, val in zip(bars2, values):
    ax2.text(bar.get_x() + bar.get_width()/2, val + 0.05, f'{val}',
              ha='center', fontsize=11, fontweight='bold')

ax2.set_ylabel('Transition/Transversion (Ti/Tv) ratio', fontsize=11)
ax2.set_title('Panel B — Ti/Tv Ratio: Genome-wide vs. Exon-restricted', fontsize=12, fontweight='bold')
ax2.set_ylim(0, 3.6)
ax2.legend(loc='upper left', fontsize=8)
ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)

plt.suptitle('Figure 1 — Pipeline & Filtering Audit', fontsize=14, fontweight='bold', y=1.02)
plt.tight_layout()
plt.savefig('/Users/varunugowda/Documents/My_Documents/Github_uploads/wes/AWS/aws-pipeline/figures01_filtering_and_qc.png', dpi=150, bbox_inches='tight')
print("Saved figure 1")
