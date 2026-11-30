"""
Filters a VEP tab-delimited annotation file down to rare, protein-altering,
cancer-gene-relevant candidates.

Called by Snakemake's `script:` directive, which injects a `snakemake` object
with .input, .output, .params, .wildcards.

Note on VEP's compound consequence format: this pipeline uses VEP's --tab
output, which separates multiple consequence terms with a comma (verified
against our own output, e.g. "missense_variant,splice_region_variant") —
NOT with "&", which is specific to VEP's VCF/CSQ format instead.
"""

import pandas as pd
import os

in_path = snakemake.input[0]
out_path = snakemake.output[0]
gnomad_max = float(snakemake.params.gnomad_max)
cosmic_path = snakemake.params.cosmic_census

# --- Parse VEP's tab output, skipping its "##" metadata comment lines ----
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

# --- Filter 0: FILTER == PASS only ------------------------------------------
# Defensive double-check — the real PASS filtering now happens upstream via
# bcftools before VEP annotation, so this column likely won't even be
# present. Kept here in case that changes.
if "FILTER" in data.columns:
    mask_pass = data["FILTER"].isin(["PASS", "-", ""]) | data["FILTER"].isna()
else:
    mask_pass = pd.Series([True] * len(data))

# --- Filter 1: protein-altering / splice consequences, with TERT rescue ---
CODING_CONSEQUENCES = {
    "missense_variant", "stop_gained", "stop_lost", "start_lost",
    "frameshift_variant", "inframe_insertion", "inframe_deletion",
    "splice_donor_variant", "splice_acceptor_variant",
    "protein_altering_variant",
}
TERT_RESCUE_CONSEQUENCES = {"upstream_gene_variant", "5_prime_UTR_variant"}

def has_coding_consequence(row):
    consequence_field = row["Consequence"]
    if pd.isna(consequence_field):
        return False
    terms = consequence_field.split(",")
    if any(t in CODING_CONSEQUENCES for t in terms):
        return True
    if row.get("SYMBOL") == "TERT" and any(t in TERT_RESCUE_CONSEQUENCES for t in terms):
        return True
    return False

mask_coding = data.apply(has_coding_consequence, axis=1)

# --- Filter 2: rare in the population, with ClinVar pathogenic rescue ----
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

PATHOGENIC_TOKENS = {"pathogenic", "likely_pathogenic", "pathogenic/likely_pathogenic"}

def is_clinvar_flagged(clin_sig):
    if pd.isna(clin_sig):
        return False
    tokens = str(clin_sig).lower().replace("&", ",").split(",")
    return any(t.strip() in PATHOGENIC_TOKENS for t in tokens)

mask_clinvar = data["CLIN_SIG"].apply(is_clinvar_flagged) if "CLIN_SIG" in data.columns else pd.Series([False] * len(data))
CLINVAR_RESCUE_MAX_AF = 0.01  # never rescue above 1% — real pathogenic founder mutations rarely exceed this
mask_clinvar_rescue_capped = mask_clinvar & (data["MAX_AF_parsed"] < CLINVAR_RESCUE_MAX_AF)
mask_rare_or_clinvar_rescue = mask_rare | mask_clinvar_rescue_capped

# --- Filter 3: cancer-gene relevance (flag, not filter) -------------------
# Sourced from COSMIC's Cancer Gene Census — an independently curated,
# externally maintained authority (https://cancer.sanger.ac.uk/census) —
# rather than a hand-picked list, so gene membership isn't influenced by
# which mutations we already expected to find in this patient.
if not os.path.exists(cosmic_path):
    raise FileNotFoundError(
        f"COSMIC Cancer Gene Census file not found at {cosmic_path}. "
        "Download cancer_gene_census.csv from https://cancer.sanger.ac.uk/cosmic "
        "(free registration required) and place it at this path before running "
        "this step."
    )

cosmic_df = pd.read_csv(cosmic_path, sep="\t", dtype=str, low_memory=False)
# COSMICs CGC TSV export uses "GENE_SYMBOL" as the gene-name column.
CANCER_GENE_PANEL = set(cosmic_df["GENE_SYMBOL"].dropna().str.strip())

mask_cancer_gene = data["SYMBOL"].isin(CANCER_GENE_PANEL) if "SYMBOL" in data.columns else pd.Series([False] * len(data))

# --- Assemble prioritized set ----------------------------------------------
prioritized = data[mask_pass & mask_coding & mask_rare_or_clinvar_rescue].copy()

prioritized["in_cancer_gene_panel"] = mask_cancer_gene.loc[prioritized.index]
prioritized["clinvar_pathogenic_flag"] = mask_clinvar.loc[prioritized.index]

impact_rank = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
prioritized["_impact_rank"] = prioritized["IMPACT"].map(impact_rank).fillna(4)
prioritized = prioritized.sort_values(
    by=["in_cancer_gene_panel", "clinvar_pathogenic_flag", "_impact_rank"],
    ascending=[False, False, True]
).drop(columns=["_impact_rank"])

prioritized.to_csv(out_path, sep="\t", index=False)
