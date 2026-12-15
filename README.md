# Matched Tumor-Normal WES Variant-Calling Pipeline

A reproducible Snakemake pipeline for whole-exome sequencing (WES) variant calling,
annotation, and prioritization, built and validated on a real patient-derived
melanoma dataset. Developed end-to-end on AWS EC2, from raw SRA reads through
QC-validated, literature-corroborated somatic and germline candidate findings.

**Dataset:** BioProject [PRJNA307199](https://www.ncbi.nlm.nih.gov/bioproject/307199)
(Hugo et al. 2016, *Cell*, [PMID: 26997480](https://pubmed.ncbi.nlm.nih.gov/26997480/)),
patient Pt3 — a 58-year-old male with BRAF V600K-mutant, M1c metastatic melanoma,
partial responder to pembrolizumab. Matched tumor (SRR3083841) and normal/PBMC
(SRR3083842) samples.

---

## Pipeline architecture

```
SRA download (prefetch/fasterq-dump)
        │
        ▼
FastQC / MultiQC  (raw-read QC)
        │
        ▼
BWA-MEM alignment + samtools sort
        │
        ▼
MarkDuplicates → BaseRecalibrator → ApplyBQSR
        │
        ├──────────────────────────────┐
        ▼ (normal only)                ▼ (tumor vs. normal)
  HaplotypeCaller              Mutect2 + GetPileupSummaries
  (germline)                   + CalculateContamination
        │                      + LearnReadOrientationModel
        ▼                      + FilterMutectCalls
  VariantFiltration                    │
        │                              ▼
        ▼                      bcftools PASS-only filter
  bcftools PASS-only filter            │
        │                              ▼
        ▼                      VEP annotation (--pick, gnomAD, ClinVar)
  VEP annotation                       │
        │                              ▼
        ▼                      Prioritization (protein-altering + rare +
  Prioritization                COSMIC CGC flag + ClinVar flag)
        │                              │
        ▼                              ▼
  Germline candidates          Somatic candidates
  (199)                        (1,292 prioritized / 1,132 depth-confident)
                                        │
                                        ▼
                               TMB calculation (reproducible rule,
                               full provenance in JSON report)
```

**Infrastructure:** AWS EC2 (`r5.xlarge`, Ubuntu 24.04, native x86_64), Docker
containers for each tool, Snakemake 9.x for workflow orchestration, version
controlled on GitHub.

---

## Results summary

| Metric | Value |
|---|---|
| Germline candidates | 199 (from 352,603 VEP-annotated entries, post-`--pick`; 357,640 PASS-only VCF records exist upstream — the ~5,000 gap reflects variants on unplaceable contigs, e.g. HLA alleles and decoy sequences, dropped during VEP annotation, not by our own filtering) |
| Somatic candidates (prioritized) | 1,292 (from 8,297 PASS variants) |
| Somatic candidates (depth/VAF-confident) | 1,132 |
| TMB (prioritized candidates, pre depth/VAF filter) | 10.31 mutations/Mb |
| TMB (depth/VAF-confident) | 9.03 mutations/Mb |
| On-target coverage (normal / tumor) | 31.5x / 30.1x (measured, conservative — see Limitations) |
| Cross-sample contamination | 1.55% (within normal range) |
| Germline Ti/Tv (exon-restricted) | 2.42 |
| Somatic mutational signature | 65.7% C>T substitutions, 71.5% in dipyrimidine context (SigProfilerMatrixGenerator) |

---

## Key findings

### Patient-specific confirmation

**NF1 p.E572K** (chr17:31,221,922, missense) — independently recovered by this
pipeline, matching the patient-specific alteration reported for Pt3 in Hugo et
al.'s published supplementary data (Table S1A). IGV-reviewed: 30% tumor VAF
(26/86 reads), 0% normal VAF (0/86 reads).

### Candidate somatic variants (tumor-specific)

All variants below passed: PASS-only filtering → protein-altering consequence →
population rarity (gnomAD) → orientation-bias artifact filtering
(`LearnReadOrientationModel`) → depth/VAF confidence thresholds (tumor VAF >5%,
tumor depth ≥20x, normal depth ≥10x, per Zhu et al. 2023) → manual IGV
read-level review.

| Gene | Position (GRCh38) | Consequence | Tumor VAF (alt/total) | Normal VAF | COSMIC CGC | ClinVar | IGV confidence |
|---|---|---|---|---|---|---|---|
| PTEN | chr10:87,961,051 | missense | 80% (63/79) | 0% (0/49) | ✓ | Pathogenic | **Strong** |
| MAP2K1 | chr15:66,436,824 | missense | 73% (72/99) | 1% (1/145) | ✓ | Pathogenic | **Strong** |
| DDX3X | chrX:41,346,520 | missense | 78% (50/64) | 0% (0/79) | ✓ | Likely pathogenic | **Strong** |
| NF1 | chr17:31,221,922 | missense | 30% (26/86) | 0% (0/86) | ✓ | — | **Strong** |
| TSC2 | chr16:2,061,961 | stop_gained | 47% (71/151) | 4% (5/124) | ✓ | Pathogenic | **Moderate** — see note below |
| PTPN11 | chr12:112,486,482 | missense | 6% (5/89) | 0% (0/75) | ✓ | Pathogenic | **Weak** — near filter threshold |

**TSC2 note:** the matched normal sample showed a low-level, non-zero alternate
signal (4%, 5/124 reads) — below what true germline inheritance would show
(~50%), but non-zero, unlike the other candidates. This surfaces a real gap
in the automated confidence filter, which checks normal-sample *depth* but
does not threshold normal-sample *VAF*.

**PTPN11 note:** only 5 alternate reads support this call, right at the edge
of the filter's minimum threshold. Visually the weakest-supported finding;
reported with correspondingly lower confidence than the others.

### Candidate germline variant

| Gene | Position (GRCh38) | Consequence | Tumor VAF | Normal VAF | gnomAD AF | COSMIC CGC | IGV pattern |
|---|---|---|---|---|---|---|---|
| POT1 | chr7:124,841,156 | missense | 54% (34/63) | 53% (25/47) | 0.000185 | ✓ | **Consistent with heterozygous constitutional variant** |

POT1 is an established familial melanoma susceptibility gene (shelterin
telomere-protection complex; Robles-Espinoza et al. 2014). The near-50%/50%
VAF split in **both** tumor and normal samples is the expected signature of a
heterozygous germline (inherited) variant — clearly distinguishing it from
the somatic findings above. This confirms the genotype pattern; it does
**not** by itself establish that this specific missense allele is pathogenic.

### Biological interpretation (gene-level, literature-referenced)

- **PTEN loss** has documented gene-level relevance as a mechanism of
  resistance to anti-PD-1 therapy in melanoma (Peng et al. 2016), of interest
  given this patient was a partial (not complete) responder to pembrolizumab.
- **NF1 + MAP2K1 + PTPN11** are all components of the same MAPK signaling
  pathway — three candidate alterations converging on one pathway, which is
  biologically coherent and relevant to melanoma's known MAPK-driven biology.
  This pattern is suggestive, not a formal molecular subtype classification,
  which would require a validated classifier applied to this patient's data.
- These are **gene-level literature associations**, not variant-specific
  functional validation. No claim is made that any single mutation was proven
  to drive this patient's clinical course.

---

## Figures

| Figure | Description | Generation script |
|---|---|---|
| `figures/01_filtering_and_qc.png` | Variant filtering funnel + Ti/Tv ratio comparison | `figures/filtering_funnel_titv.py` |
| `figures/02a_vaf_histogram.png` | Somatic tumor VAF distribution, annotated with IGV-confirmed candidates | `figures/vaf_histogram.py` |
| `figures/02b_tmb_context.png` | Patient TMB vs. FDA pembrolizumab thresholds | `figures/tmb_context.py` |
| `figures/03_trinucleotide_signature_SBS_96.pdf` | 96-channel mutational signature (SigProfilerMatrixGenerator) | `figures/generate_signature.py` |
| `figures/IGV_Evidence/` | Manual read-pileup review, all 7 reviewed variants (positions listed in Key Findings tables above) | [View folder](figures/IGV_Evidence/) |

Each plotting script reads only already-verified pipeline output — no figure
in this repository was hand-drawn or manually adjusted to fit a conclusion.

**Figure 2b caption note:** historical and updated FDA TMB-H thresholds are
shown for regulatory context only. The TMB estimates in this project use a
nonstandard, GENCODE-based denominator (see TMB Methodology below) and are
not directly comparable to FDA-authorized companion diagnostic measurements.

---

## Methodology notes

### Why the "pass.vcf.gz" naming is misleading

GATK's `FilterMutectCalls`/`VariantFiltration` label variants with a `FILTER`
value but do **not** remove failing records from the output file — a file
named `.pass.vcf.gz` can still contain non-PASS calls. This pipeline adds an
explicit `bcftools view -f PASS` step **before** VEP annotation, so only
genuinely passing variants are ever annotated or prioritized. (This is also
why a BRAF V600K call — present in the raw Mutect2 output but flagged
`multiallelic`, not `PASS` — is correctly absent from the final candidate
list, despite BRAF being an independently known driver for this patient.)

### Variant prioritization logic

1. **Hard filter:** protein-altering/splice consequence (with a targeted
   rescue for TERT promoter variants, since TERT's actual melanoma driver
   mutations are non-coding)
2. **Hard filter:** rare in gnomAD (<0.1%), with a capped rescue (<1%) for
   ClinVar-pathogenic variants — preventing common polymorphisms (e.g., ALK,
   TP53 p.Pro72Arg, ACTN3 p.R577X) from bypassing the rarity filter via stale
   or conflicting single-submitter ClinVar entries. These are excluded from
   the ClinVar rescue specifically because of their high population
   frequency; pathogenicity itself requires allele- and condition-specific
   evidence beyond what this filter evaluates.
3. **Flag, not filter:** COSMIC Cancer Gene Census membership (~700+ genes,
   an externally maintained authority, chosen over a hand-curated gene list
   to avoid any appearance of circular reasoning)
4. **Flag, not filter:** ClinVar pathogenic/likely-pathogenic status, using
   exact-token matching (not substring matching, which would incorrectly
   flag entries like "conflicting_interpretations_of_pathogenicity")

Consequence classification and filtering logic were **cross-referenced**
against Illumina DRAGEN's documented TMB methodology and Institut Curie's
`pyTMB` tool — both use near-identical nonsynonymous consequence definitions.
This confirms methodological alignment with established practice; it is not
equivalent to independently reproducing either tool's output on this dataset.

### TMB calculation

TMB is computed as a reproducible Snakemake rule (`workflow/rules/tmb.smk`,
`workflow/scripts/compute_tmb.py`) — every run produces a JSON report
documenting the exact numerator, denominator, and filter thresholds used.

- **Numerators:** 1,292 prioritized candidates (unfiltered) / 1,132 candidates
  additionally passing depth/VAF confidence thresholds (tumor VAF >5%, tumor
  depth ≥20x, normal depth ≥10x — per Zhu et al. 2023)
- **Denominator (both values):** 125.34 Mb, measured from a merged GENCODE
  v44 basic exon annotation — **both TMB values share this identical
  denominator; only the numerator differs.**
- **Unfiltered TMB:** 1,292 ÷ 125.34 Mb = 10.31 mut/Mb
- **Depth/VAF-confident TMB:** 1,132 ÷ 125.34 Mb = 9.03 mut/Mb

**On the denominator's provenance — stated plainly, not softened:** the cited
methodologies (pyTMB, DRAGEN, Zhu et al.) all specify using the *actual*
sequenced/capture-kit target region as the denominator, not a generic exon
annotation. The original 2016 capture-kit BED for this historical dataset is
unavailable, so a GENCODE-based exon footprint was used as a pragmatic
substitution — **this has no direct precedent in the cited methodologies**,
and the direction of bias is uncertain — restricting to the true, smaller
capture-kit region would shrink the denominator (raising TMB), but likely
also reduce the variant numerator (fewer off-target candidates counted),
pulling TMB in the opposite direction. The net effect of using the correct
denominator cannot be determined without the original capture-kit BED.

This TMB estimate spans both sides of the FDA's original 2020 TMB-High
threshold for pembrolizumab (≥10 mut/Mb, KEYNOTE-158) and sits below the
current, revised full-approval threshold (≥13 mut/Mb). This is a **WES-derived
estimate using a non-standard denominator, not equivalent to a clinically
validated FoundationOne CDx TMB result.**

### Copy-Number Analysis (CNVkit)

To investigate whether copy-number alterations could contribute to the
elevated variant allele fractions observed in prioritized somatic candidates,
CNVkit (v0.9.14) was applied to the matched tumor–normal WES data, using the
same GENCODE-derived exon BED as the TMB calculation.

**[📁 View CNV analysis results](cnv_analysis/)** — genome-wide scatter plot,
chromosome diagram, and segment call table.

| Gene | Copy number | log2 ratio | Interpretation |
|---|---|---|---|
| TSC2 | 3 (gain) | +0.24 | Candidate copy-number gain. The observed 47% VAF exceeds the ~33% predicted under a simple one-mutated-copy, pure-tumor model — this excess suggests a different allele multiplicity (e.g., 2 of 3 copies mutated), tumor purity effects, or copy-number estimation uncertainty requiring further investigation. |
| PTEN | 2 (neutral) | −0.08 | No total copy-number alteration. Under a simple diploid heterozygous model, tumor purity alone would not generally produce the observed 80% VAF — copy-neutral LOH or allelic imbalance remain more likely explanations, not independently tested here. |
| MAP2K1 | 2 (neutral) | −0.03 | No total copy-number alteration; the observed 73% VAF carries the same unresolved caveats as PTEN. |
| PTPN11 | 2 (neutral) | −0.03 | No total copy-number alteration. |
| NF1 | 2 (neutral) | +0.05 | No total copy-number alteration; subclonality remains possible, not established. |
| DDX3X | 1 | −0.94 | Inferred single-copy state, potentially consistent with normal male hemizygosity for chrX — not independently confirmed, pending verification of CNVkit's sex-chromosome reference configuration. |

**Limitations:** The analysis used a GENCODE-derived exon BED instead of the
original capture-kit intervals, which were unavailable for this historical
dataset. Copy-number estimates are therefore exploratory. Total copy-number
analysis cannot establish allele-specific copy-number states, exclude
copy-neutral loss of heterozygosity, or independently determine mutation
clonality. These results provide additional genomic context rather than
definitive explanations of the observed VAFs.

---

## Documented limitations

- **No original exome capture kit BED available.** All on-target coverage and
  TMB-denominator figures use a general GENCODE exon annotation as a
  documented, non-standard substitution (see TMB section above). The
  direction of bias this introduces is uncertain, not simply "higher" — see
  TMB Methodology for why.
- **Large/repetitive genes (TTN, MUC16, etc.) are not explicitly excluded.**
  These naturally accumulate rare passenger variants in WES due to sheer
  size; COSMIC panel membership alone does not indicate driver relevance.
- **Possible germline carryover, passenger mutations, or technical artifacts
  in somatic calls.** A handful of ClinVar-flagged somatic candidates
  correspond to genes for unrelated conditions (e.g., cystic fibrosis,
  hemophilia). Plausible explanations include germline variants not fully
  resolved in the matched normal due to coverage limitations, unrelated
  passenger mutations, or technical artifacts — not definitively
  distinguished here.
- **`AnalyzeCovariates` (BQSR before/after convergence) was not performed.**
  The required "before" recalibration table was an intentionally-deleted
  temporary file; regenerating it would require re-running alignment through
  BQSR from scratch for a single confirmatory QC chart — a deliberate
  scoping decision.
- **Manual IGV review is not orthogonal experimental validation.** It
  provides read-level visual/statistical support for automated calls; it is
  not equivalent to an independent sequencing platform or wet-lab assay.
- **This is a single-patient analysis**, not a cohort study. No claim is made
  about recurrence, statistical significance, or generalizability.
- **Gene-level literature associations do not establish variant-level
  functional impact.** A documented gene-disease/resistance association does
  not confirm that this patient's specific allele is functionally damaging —
  that would require a framework such as ClinGen/CGC/VICC somatic
  oncogenicity classification, not applied here.

---

## Conclusion

This project demonstrates an end-to-end, reproducible tumor–normal WES
pipeline developed and executed on AWS, integrating sequencing QC, alignment,
germline and somatic variant calling, functional annotation, and
cancer-focused variant prioritization.

The analysis independently recovered NF1 E572K, matching the patient-specific
alteration reported in Hugo et al. (2016), and identified additional
candidate alterations in PTEN, MAP2K1, PTPN11, TSC2, and DDX3X, with
established gene-level relevance to melanoma biology and associated
signaling pathways. Selected findings were evaluated through manual IGV
review to assess tumor–normal read support, rather than relying exclusively
on automated variant filtering.

Variant-prioritization criteria and mutation-burden calculations were
cross-referenced against published methodologies and established tools.
Technical challenges, filtering decisions, and analytical limitations —
including unavailable capture-kit information, uncertainty in variant-level
functional interpretation, and the single-patient study design — were
documented transparently.

The resulting workflow connects reproducible cancer-genomics analysis with
biologically informed interpretation, demonstrating both computational
pipeline development and the critical evaluation of genomic findings.

---

## Citations

1. Hugo, W. et al. (2016). *Genomic and Transcriptomic Features of Response
   to Anti-PD-1 Therapy in Metastatic Melanoma.* **Cell**, 165(1), 35–44.
2. Peng, W. et al. (2016). *Loss of PTEN Promotes Resistance to T
   Cell–Mediated Immunotherapy.* **Cancer Discovery**, 6(2), 202–216.
3. Robles-Espinoza, C.D. et al. (2014). *Rare, germline variants in POT1
   predispose to familial melanoma.* **Nature Genetics**, 46(5), 478–481.
4. Marabelle, A. et al. (2020). FDA Approval Summary: Pembrolizumab for the Treatment of Tumor Mutational 
   Burden-High Solid Tumors. Clinical Cancer Research, 26(10), 2284–2288
5. Sun, W. et al. (2023). *Whole-exome sequencing reveals mutational profiles
   of anorectal and gynecological melanoma.* **Medical Oncology**, 40(11), 330. 
6. Tate, J.G. et al. (2019). *COSMIC: the Catalogue Of Somatic Mutations In
   Cancer.* **Nucleic Acids Research**, 47(D1), D941–D947.
7. Bergstrom, E.N. et al. (2019). *SigProfilerMatrixGenerator: a tool for
   visualizing and exploring patterns of small mutational events.* **BMC
   Genomics**, 20, 685.

---

## Tech stack

Snakemake · Docker · AWS EC2 · BWA-MEM · GATK4 (MarkDuplicates, BQSR,
HaplotypeCaller, Mutect2, FilterMutectCalls, LearnReadOrientationModel) ·
VEP · bcftools · samtools · mosdepth · COSMIC Cancer Gene Census · ClinVar ·
gnomAD · FastQC/MultiQC · SigProfilerMatrixGenerator · Git/GitHub ·
Python (pandas, matplotlib) · IGV
