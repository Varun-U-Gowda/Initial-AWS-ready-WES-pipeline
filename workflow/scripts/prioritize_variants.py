"""
Filters a VEP tab-delimited annotation file down to rare, protein-altering,
cancer-gene-relevant candidates.

Called by Snakemake's `script:` directive, which injects a `snakemake` object
with .input, .output, .params, .wildcards.

Column names are placeholders — fill in once you've inspected a real VEP
--tab output header, since fields depend on which --fields/plugins are
enabled (e.g. gnomAD, ClinVar via a VEP plugin or a separate bcftools
annotate step).
"""

import pandas as pd

in_path = snakemake.input[0]
out_path = snakemake.output[0]
gnomad_max = snakemake.params.gnomad_max

df = pd.read_csv(in_path, sep="\t", comment="#", header=None, low_memory=False)

# TODO: assign real column names based on your VEP --fields configuration,
# then apply:
#   - coding/splice consequence filter
#   - gnomAD AF < gnomad_max (or missing/novel)
#   - ClinVar pathogenic/likely-pathogenic flag (if annotated)
#   - cancer-gene panel intersection (e.g. COSMIC Cancer Gene Census / melanoma genes)

df.to_csv(out_path, sep="\t", index=False)
