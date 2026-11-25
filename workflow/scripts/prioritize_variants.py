"""
Filters a VEP tab-delimited annotation file down to rare, protein-altering,
cancer-gene-relevant candidates.

Called by Snakemake's `script:` directive, which injects a `snakemake` object
with .input, .output, .params, .wildcards.
"""

import pandas as pd

in_path = snakemake.input[0]
out_path = snakemake.output[0]
gnomad_max = float(snakemake.params.gnomad_max)

# VEP --tab output: lines starting with "##" are free-text metadata comments
# with inconsistent field counts (breaks pandas' C parser if not skipped
# first); the single line starting with "#Uploaded_variation" is the real
# tab-separated column header, immediately followed by the data rows.
with open(in_path) as f:
    n_meta_lines = 0
    for line in f:
        if line.startswith("##"):
            n_meta_lines += 1
        else:
            break

data = pd.read_csv(in_path, sep="\t", skiprows=n_meta_lines, header=0,
                    dtype=str, low_memory=False)
data = data.rename(columns={data.columns[0]: data.columns[0].lstrip("#")})
data = data.reset_index(drop=True)

# --- Filter 1: protein-altering / splice consequences only ---------------
CODING_CONSEQUENCES = {
    "missense_variant", "stop_gained", "stop_lost", "start_lost",
    "frameshift_variant", "inframe_insertion", "inframe_deletion",
    "splice_donor_variant", "splice_acceptor_variant",
    "protein_altering_variant",
}
def has_coding_consequence(consequence_field):
    if pd.isna(consequence_field):
        return False
    terms = consequence_field.split(",")
    return any(t in CODING_CONSEQUENCES for t in terms)

mask_coding = data["Consequence"].apply(has_coding_consequence)

# --- Filter 2: rare in the population (gnomAD MAX_AF below threshold) ----
def parse_af(val):
    if pd.isna(val) or val == "-":
        return 0.0
    try:
        return float(val)
    except ValueError:
        return 0.0

if "MAX_AF" in data.columns:
    data["MAX_AF_parsed"] = data["MAX_AF"].apply(parse_af)
    mask_rare = data["MAX_AF_parsed"] < gnomad_max
else:
    data["MAX_AF_parsed"] = float("nan")
    mask_rare = pd.Series([True] * len(data))

# --- Filter 3: cancer-gene relevance (melanoma + common driver panel) ----
CANCER_GENE_PANEL = {
    "BRAF", "NRAS", "NF1", "TP53", "CDKN2A", "PTEN", "KIT", "TERT",
    "ARID2", "PPP6C", "RAC1", "STK19", "IDH1", "MAP2K1", "RB1",
    "ATRX", "DDX3X", "GNAQ", "GNA11", "BAP1", "EZH2",
}
mask_cancer_gene = data["SYMBOL"].isin(CANCER_GENE_PANEL) if "SYMBOL" in data.columns else pd.Series([False] * len(data))

# --- Filter 4: ClinVar-flagged pathogenic/likely pathogenic (informational) ---
def is_clinvar_flagged(clin_sig):
    if pd.isna(clin_sig):
        return False
    return "pathogenic" in str(clin_sig).lower()

mask_clinvar = data["CLIN_SIG"].apply(is_clinvar_flagged) if "CLIN_SIG" in data.columns else pd.Series([False] * len(data))

# --- Assemble prioritized set ----------------------------------------------
prioritized = data[mask_coding & mask_rare].copy()

prioritized["in_cancer_gene_panel"] = mask_cancer_gene.loc[prioritized.index]
prioritized["clinvar_pathogenic_flag"] = mask_clinvar.loc[prioritized.index]

impact_rank = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
prioritized["_impact_rank"] = prioritized["IMPACT"].map(impact_rank).fillna(4)
prioritized = prioritized.sort_values(
    by=["in_cancer_gene_panel", "clinvar_pathogenic_flag", "_impact_rank"],
    ascending=[False, False, True]
).drop(columns=["_impact_rank"])

prioritized.to_csv(out_path, sep="\t", index=False)
