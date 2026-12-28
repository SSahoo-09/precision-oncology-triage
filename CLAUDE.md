# Project: Precision Oncology Resistance & PGx Triage Pipeline

## Domain & Mission
We are building a translational genomics clinical decision-support prototype modeled on clinical precision-oncology and liquid-biopsy workflows (e.g., MSK-IMPACT, FoundationOne CDx, Guardant360). The pipeline ingests somatic targeted-panel mutations (MAF/VCF) and simulated germline PGx markers, annotates clinical actionability, and stratifies patient survival.

## Strict Bioinformatics & Engineering Rules
1. **Genome Build Integrity:** All coordinates must be explicitly verified as `GRCh37/hg19` (default for MSK-IMPACT `luad_mskimpact_2021`) or lifted over cleanly. Never mix `hg19` and `hg38` annotations without logging the conversion.
2. **Language Separation:**
   - Use **Python (`>=3.10`)** in `scripts/` for data ingestion, API batch queries, variant tiering, and `pytest` unit tests.
   - Use **R (`>=4.2`)** in `scripts/` for Kaplan-Meier survival modeling (`survival`, `survminer`) and publication-grade figures (`ggplot2`).
3. **API Hygiene & Caching:** When querying MyVariant.info or CIViC REST APIs, always cache responses locally in `data/cache/` (SQLite or JSON) so offline reruns are instant and deterministic. Never hardcode API keys or absolute local file paths.
4. **Clinical Tiering Logic (AMP/ASCO/CAP-inspired):**
   - **Tier I (FDA-Approved / Guideline Biomarker):** e.g., *EGFR* Exon 19 del / L858R, *KRAS* G12C, *BRAF* V600E, *ALK*/*ROS1* drivers.
   - **Tier II (Acquired Resistance / Emerging Trial Biomarker):** Low-VAF (`0.005 <= VAF < 0.05`) resistance calls such as *EGFR* T790M / C797S or *KRAS* G12D.
   - **Tier III (VUS / Passenger):** Nonsynonymous variants lacking strong clinical evidence.
   - **Noise / Artifact Filter:** Flag calls with `VAF < 0.005` or total depth `< 100x` as `LOW_CONFIDENCE_FILTERED`.
   - **PGx Safety Alert:** Separately flag *DPYD* or *UGT1A1* poor-metabolizer alleles as `CHEMO_TOXICITY_HIGH_RISK`.
5. **Human-in-the-Loop Audit Trail:** Whenever making an assumption about missing clinical values, multi-sample patient deduplication, transcript selection, or survival censoring, append a concise entry to `DECISIONS.md`.

## Directory Structure
- `data/raw/` (gitignored raw cBioPortal files)
- `data/toy/` (synthetic test cohort)
- `data/hybrid/` (real cohort + synthetic ctDNA/PGx spike-ins)
- `data/cache/` (cached API annotations)
- `scripts/` (`00_`, `01_`, `02_`, `03_` numbered pipeline scripts)
- `tests/` (`pytest` suite covering edge cases)
- `results/tables/` and `results/figures/`
