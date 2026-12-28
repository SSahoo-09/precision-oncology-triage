# Precision Oncology Resistance & PGx Triage Pipeline

A reproducible translational-genomics pipeline for processing targeted-panel somatic variants from a lung adenocarcinoma cohort, assigning research-oriented variant evidence tiers, identifying pharmacogenomic (PGx) safety flags, and exploring associations with overall survival.

The project integrates variant parsing, genome-build validation, functional annotation, quality control, evidence-based classification rules, patient-level aggregation, and Kaplan–Meier survival analysis using Python and R.

It uses the cBioPortal **MSK-IMPACT Lung Adenocarcinoma (2021)** cohort and incorporates explicitly labelled synthetic data to test rare resistance and pharmacogenomic scenarios.

> **Research prototype, not a medical device.** Variant classification uses a simplified, AMP/ASCO/CAP-inspired allowlist rather than a complete implementation of clinical evidence-tiering guidelines. The pipeline has not been clinically validated and must not be used for patient-care decisions.

---

## What this project demonstrates

- **Translational bioinformatics:** Processing targeted-panel cancer sequencing data and connecting somatic variants to potential therapeutic relevance.
- **Variant annotation:** Integrating MyVariant.info annotations, including ClinVar, CIViC, COSMIC, CADD, gnomAD and functional prediction resources.
- **Genome-build integrity:** Enforcing GRCh37/hg19 consistency, checking returned alleles and preventing silent genome-build mismatches.
- **Clinical reasoning through computational rules:** Implementing explicit variant QC, evidence tiers, resistance-marker classification and PGx safety flags.
- **Patient-level analysis:** Collapsing multi-sample variant findings into patient-level classifications.
- **Survival analysis:** Investigating overall survival across variant evidence strata using Kaplan–Meier estimates and log-rank testing.
- **Reproducible engineering:** SQLite API caching, deterministic outputs, automated tests and an auditable record of computational assumptions.

## Pipeline architecture
```mermaid
flowchart LR
    RAW["cBioPortal files<br/>data/raw"] --> P01
    TOY["Synthetic fixture<br/>25 patients"] --> P01
    P01["01 Parse<br/>Normalisation, hg19 checks,<br/>depth / VAF, HGVS"] --> P02["02 Annotate<br/>MyVariant.info<br/>SQLite cache"]
    P01 --> P03
    P02 --> P03["03 Tier<br/>QC, evidence tiers,<br/>PGx flags, patient collapse"]
    P03 --> P04["04 Survival analysis<br/>Kaplan–Meier, log-rank"]
    P03 -.-> P05["05 Hybrid cohort<br/>Synthetic resistance<br/>and PGx spike-ins"]
    RAW --> P05
    P05 --> P01
```

| Step | Script | Purpose |
|---|---|---|
| 00 | `00_make_toy_data.py` | Generate a synthetic test cohort with known expected outcomes |
| 01 | `01_parse_cbioportal.py` | Parse, normalise and quality-check sequencing data |
| 02 | `02_annotate_myvariant.py` | Annotate variants using MyVariant.info |
| 03 | `03_tier_variants.py` | Apply QC, evidence-tiering rules and PGx flags |
| 04 | `04_km_survival.R` | Perform Kaplan–Meier survival analysis |
| 05 | `05_make_hybrid_cohort.py` | Generate a hybrid cohort containing synthetic spike-ins |

`run_all.py` orchestrates the pipeline, while `tier_rules.py` contains the central classification rules.

## Dataset and data sources

The primary dataset is the cBioPortal study:

**MSK-IMPACT Lung Adenocarcinoma (2021)**

- Study ID: `luad_mskimpact_2021`
- Source: [cBioPortal](https://www.cbioportal.org/study/summary?id=luad_mskimpact_2021)
- Sequencing platform: MSK-IMPACT targeted sequencing
- Reference genome: GRCh37/hg19

The pipeline uses:

| Input file | Purpose |
|---|---|
| `data_mutations.txt` | Somatic SNVs and indels |
| `data_clinical_patient.txt` | Patient-level clinical and survival information |
| `data_clinical_sample.txt` | Sample-to-patient mapping |
| `data_sv.txt` | Structural variants and gene fusions (optional) |

Raw cohort files are not redistributed in this repository. Download the study from cBioPortal and place the required files in `data/raw/luad_mskimpact_2021/`.

A separate synthetic fixture containing 25 patients provides known expected outcomes for testing. A hybrid cohort combines the real study with explicitly labelled synthetic resistance and PGx records to exercise computational branches that are absent from the original dataset.

## Methodology

### 1. Variant parsing and quality control

The parsing stage extracts and normalises somatic mutation records, structural variants, sample identifiers and clinical metadata.

Key operations include:

- Chromosome and coordinate normalisation.
- GRCh37/hg19 reference-build validation.
- Read-depth and variant allele frequency (VAF) calculation.
- HGVS representation construction.
- Duplicate handling and sample-to-patient mapping.
- Fusion record processing.

Calls are classified as `LOW_CONFIDENCE_FILTERED` when:

- VAF is below 0.005 (0.5%), or
- Total sequencing depth is below 100×.

The passing boundaries are inclusive: VAF = 0.005 and depth = 100× pass QC.

### 2. Variant annotation

Variants are annotated using [MyVariant.info](https://myvariant.info), with hg19-based queries.

Annotation fields include information from:

- ClinVar
- CIViC
- COSMIC
- CADD
- gnomAD
- SIFT
- PolyPhen-2

API responses are cached locally using SQLite to support reproducible reruns and offline execution.

A genome-build and allele-consistency check prevents annotation mismatches from silently entering downstream analyses.

### 3. Variant evidence tiering

A simplified, predefined classification framework inspired by AMP/ASCO/CAP guidelines is implemented in `scripts/tier_rules.py`.

| Tier | Interpretation | Example variants |
|---|---|---|
| I | Established therapeutic biomarkers | EGFR exon-19 deletion, EGFR L858R, KRAS G12C, BRAF V600E, ALK/ROS1 fusions |
| II | Acquired resistance or emerging biomarkers | EGFR T790M, EGFR C797S, KRAS G12D |
| III | Other QC-passing nonsynonymous variants | Variants without an assigned Tier I or II classification |
| NONE | No qualifying evidence | Filtered, synonymous or absent variants |

The classification is allowlist-based. External annotation evidence is retained for interpretation but is not independently used to determine the assigned tier.

### 4. Pharmacogenomic safety flags

The pipeline incorporates a PGx component to demonstrate how germline pharmacogenomic information can complement somatic variant interpretation.

It evaluates:

- `DPYD`
- `UGT1A1`

A `CHEMO_TOXICITY_HIGH_RISK` flag is raised for Poor Metabolizer calls.

Intermediate and normal metabolizers are not flagged by the current implementation.

**Important:** The original MSK-IMPACT cohort does not provide the germline PGx data required by this workflow. PGx calls are therefore synthetic and are used only to test the computational logic.

### 5. Patient-level aggregation

Variant findings are consolidated at the patient level across available samples.

- The highest assigned tier determines the patient's overall classification.
- Identical variants observed across multiple samples or transcripts are counted once.
- Fusion records without allele-count information are handled separately from VAF/depth-based QC.

This produces patient-level tier assignments for downstream analysis.

### 6. Survival analysis

Overall survival is explored using Kaplan–Meier estimates and log-rank testing in R.

Patients are grouped into:

- Tier I
- Tier II
- Tier III/None

Tier III and NONE are combined because neither represents an assigned actionable biomarker in the implemented classification framework.

Survival records with missing status, missing months or negative survival times are excluded. Zero-month observations are retained and flagged.

The pipeline reports:

- Stratum-level patient counts.
- Number of observed events.
- Median overall survival.
- Log-rank test statistics and p-values.
- Excluded patient records.

The analysis is descriptive and does not establish the prognostic validity of the classification system.

## Results

### 1. Real cohort: MSK-IMPACT LUAD

| Metric | Result |
|---|---:|
| Patients | 93 |
| Variant/fusion records parsed | 1,071 |
| Unique nonsynonymous variants annotated | 527 |
| Variants passing annotation build checks | 527 |

**Patient-level evidence classification**

| Classification | Patients |
|---|---:|
| Tier I | 86 |
| Tier II | 0 |
| Tier III | 7 |
| NONE | 0 |

**Overall survival analysis**

| Stratum | Patients | Events | Median OS |
|---|---:|---:|---:|
| Tier I | 85 | 55 | 38.9 months |
| Tier II | 0 | – | – |
| Tier III/None | 7 | 4 | 36.2 months |

- Patients included in survival analysis: 92 of 93.
- One patient was excluded due to missing survival status.
- Log-rank test: χ² = 0.0099, 1 degree of freedom.
- p-value = 0.92.

**Interpretation**

No statistically significant difference in overall survival was detected between the Tier I and Tier III/None groups.

However, the comparison is severely underpowered because the Tier III/None group contains only seven patients and four observed events. The large p-value should not be interpreted as evidence of equivalent survival.

The Tier II stratum is empty because no patient has a Tier II variant as their highest-tier finding under the current patient-level aggregation rule.

These findings are descriptive results from a single cohort, not a clinical validation or prognostic assessment of the tiering framework.

### 2. Synthetic fixture

A 25-patient synthetic fixture was created to test every classification branch against independently specified expected outcomes.

| Highest tier | Patients |
|---|---:|
| Tier I | 12 |
| Tier II | 6 |
| Tier III | 3 |
| NONE | 4 |

Two patients carry PGx high-risk flags: one involving DPYD and one involving UGT1A1.

The fixture also exercises survival exclusions, zero-month observations and a populated Tier II survival stratum.

All classification outcomes are checked against the fixture's `expected_*` oracle columns.

Synthetic survival values are illustrative and carry no biological meaning.

### 3. Hybrid cohort

The hybrid cohort combines the real MSK-IMPACT dataset with synthetic records designed to exercise otherwise unobserved computational scenarios.

It introduces:

- Low-VAF synthetic ctDNA resistance calls for eligible non-Tier-I patients.
- Synthetic DPYD and UGT1A1 diplotypes.
- Explicit `data_origin=SYNTHETIC` labels.
- A spike-in manifest documenting introduced records.

The hybrid cohort allows the complete pipeline to be tested with a populated Tier II stratum and PGx safety flags.

Real patient survival information is not modified, and original cohort files remain untouched.

**Hybrid survival results are not biological findings.** The synthetic resistance mutations are deliberately introduced to test pipeline behaviour, not to represent observed patient biology.

## Reproducibility and testing

The pipeline is designed to produce deterministic outputs and support offline reruns.

Key engineering features include:

- SQLite caching of MyVariant.info responses.
- Offline annotation using previously cached responses.
- Deterministic output tables without timestamps.
- Explicit handling of missing values and duplicate records.
- Idempotent assumption logging in `DECISIONS.md`.
- SHA-256-based deterministic synthetic cohort generation.
- Automated Python and R test suites.

### Test coverage

| Test suite | Tests | Focus |
|---|---:|---|
| `test_toy_fixture.py` | 101 | Fixture integrity, QC boundaries and tier rules |
| `test_parser.py` | 125 | Parsing, normalisation, duplicates and fusions |
| `test_annotator.py` | 77 | API responses, annotation fields and caching |
| `test_tiering.py` | 70 | Tier assignments and patient-level aggregation |
| `test_hybrid.py` | 54 | Synthetic spike-ins and hybrid cohort integrity |
| `test_run_all.py` | 26 | Pipeline orchestration and end-to-end execution |
| `test_survival.R` | 42 | Survival calculations, exclusions and figures |

**Total: 495 tests** (453 Python and 42 R).

Run the test suites using:

```bash
python -m pytest
Rscript tests/test_survival.R
```

Tests do not access the network. Tests requiring R or optional R packages skip themselves when dependencies are unavailable.

## Quick start

### Requirements

- Python ≥ 3.10
- R ≥ 4.2
- R package: `survival`
- Optional R packages: `survminer`, `ggplot2`
- `pytest` for Python testing

The Python pipeline uses the standard library and does not require third-party packages for normal execution.

### Run the pipeline

```bash
# Generate and process the synthetic fixture without network access
python scripts/run_all.py --cohorts toy --skip-annotate

# Run the synthetic fixture with MyVariant.info annotation
python scripts/run_all.py --cohorts toy

# Run the real and hybrid cohorts after adding raw data
python scripts/run_all.py

# Run using cached annotations only
python scripts/run_all.py --offline

# Execute Python steps without R survival analysis
python scripts/run_all.py --skip-r

# Preview execution without running scripts
python scripts/run_all.py --dry-run
```

Individual pipeline stages can also be executed independently. See `PLAN.md` for detailed commands, arguments and input/output schemas.

## Known limitations

- **Single cohort:** Analysis is currently restricted to one lung adenocarcinoma cohort.
- **Genome build:** Only GRCh37/hg19 is supported; no liftover is implemented.
- **Simplified tiering:** Classification uses predefined variant allowlists rather than a complete clinical evidence interpretation framework.
- **EGFR exon-19 deletion definition:** The implemented codon range (729–761) is an approximation and has not yet been confirmed against Ensembl exon coordinates.
- **PGx data:** Germline PGx records are synthetic and are not derived from the real cohort.
- **Survival analysis:** The dataset's survival time origin has not been independently verified. Potential left-truncation and immortal-time effects have not been assessed.
- **Statistical power:** The real cohort has a very small Tier III/None comparison group and no Tier II patients under the current aggregation rule.
- **Annotation dependencies:** MyVariant.info schema changes may affect annotation extraction. A probe mechanism and logged response schema provide safeguards.

The complete implementation assumptions and unresolved questions are documented in `DECISIONS.md`.

## Repository structure

```text
precision-oncology-triage/
│
├── data/
│   ├── raw/              # Original cBioPortal data (git-ignored)
│   ├── toy/              # Synthetic 25-patient fixture
│   ├── hybrid/           # Generated hybrid cohort
│   └── cache/            # MyVariant.info SQLite cache
│
├── scripts/
│   ├── 00_make_toy_data.py
│   ├── 01_parse_cbioportal.py
│   ├── 02_annotate_myvariant.py
│   ├── 03_tier_variants.py
│   ├── 04_km_survival.R
│   ├── 05_make_hybrid_cohort.py
│   ├── tier_rules.py
│   └── run_all.py
│
├── tests/
│   ├── test_toy_fixture.py
│   ├── test_parser.py
│   ├── test_annotator.py
│   ├── test_tiering.py
│   ├── test_hybrid.py
│   ├── test_run_all.py
│   └── test_survival.R
│
├── results/
│   ├── tables/
│   └── figures/
│
├── PLAN.md
├── DECISIONS.md
└── README.md
```

## Development and AI usage

This project was developed as a translational genomics learning exercise using AI-assisted pair programming (Claude and Gemini).

AI tools were used to assist with Python/R pipeline architecture, automated test development and troubleshooting cross-platform implementation issues.

Biological classification rules, clinical assumptions, genome-build constraints, survival exclusions and computational decisions were reviewed and documented throughout development.

## Acknowledgements and references

**Data source**

- [cBioPortal for Cancer Genomics](https://www.cbioportal.org/) — MSK-IMPACT Lung Adenocarcinoma (2021), study ID `luad_mskimpact_2021`.
- Cerami et al. (2012). *The cBio Cancer Genomics Portal: An Open Platform for Exploring Multidimensional Cancer Genomics Data.* Cancer Discovery.
- Gao et al. (2013). *Integrative Analysis of Complex Cancer Genomics and Clinical Profiles Using the cBioPortal.* Science Signaling.
- Cheng et al. (2015). *Systematic Analysis of Genetic Mutations in Cancer.* Journal of Molecular Diagnostics. (Optional)

**Variant annotation**

- [MyVariant.info](https://myvariant.info/) — Aggregated variant annotation resource.
- ClinVar, CIViC, COSMIC, CADD, gnomAD and dbNSFP.

**Survival analysis**

- R package: `survival`
- Optional visualisation packages: `survminer`, `ggplot2`

---

*This repository is intended for educational and research purposes, demonstrating a reproducible computational workflow at the intersection of cancer genomics, pharmacogenomics and precision oncology.*
