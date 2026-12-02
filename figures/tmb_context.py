import matplotlib.pyplot as plt
import numpy as np

fig, ax = plt.subplots(figsize=(10, 3.5))

# Hugo et al. cohort range (73-3985), log scale, as a horizontal span
cohort_min, cohort_max = 73, 3985
# Convert the paper's mutation COUNTS to approximate mut/Mb using same ~125Mb-ish
# denominator logic is NOT directly comparable (paper used nonsynonymous mutation
# COUNT, not mut/Mb) -- so here we plot our own two values against the FDA
# thresholds, and separately annotate the cohort's raw count range for context,
# WITHOUT falsely converting it onto the same axis.

ax.set_xlim(0, 20)
ax.set_ylim(0, 1)
ax.get_yaxis().set_visible(False)

# FDA threshold lines
ax.axvline(x=10, color='#C44E52', linestyle='--', linewidth=1.5)
ax.text(8.9, 0.8, 'Original FDA\nthreshold (2020)\n≥10 mut/Mb', ha='center', fontsize=8.5, color='#C44E52')

ax.axvline(x=13, color='#8172B2', linestyle='--', linewidth=1.5)
ax.text(14, 0.8, 'Current FDA\nthreshold\n≥13 mut/Mb', ha='center', fontsize=8.5, color='#8172B2')

# Our two values
ax.scatter([9.03], [0.5], s=200, color='#2E86AB', zorder=5, label='Depth/VAF-confident TMB (9.03)')
ax.scatter([10.31], [0.5], s=200, color='#DD8452', zorder=5, marker='D', label='Unfiltered prioritized TMB (10.31)')

ax.annotate('9.03', (9.03, 0.55), textcoords="offset points", xytext=(0, -25), ha='center', fontsize=10, fontweight='bold')
ax.annotate('10.31', (10.53, 0.45), textcoords="offset points", xytext=(0, 20), ha='center', fontsize=10, fontweight='bold')

ax.set_xlabel('Mutations per megabase (mut/Mb)', fontsize=11)
ax.set_title('Figure 2, Panel B — Patient TMB vs. FDA Pembrolizumab Thresholds\n',
             fontsize=10.5, fontweight='bold')
ax.legend(loc='lower right', fontsize=8, markerscale=0.5)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_visible(False)

plt.tight_layout()
plt.savefig('/Users/varunugowda/Documents/My_Documents/Github_uploads/wes/AWS/aws-pipeline/figures/02b_tmb_context.png', dpi=150, bbox_inches='tight')
print("Saved figure 2b")
