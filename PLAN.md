# PLAN.md: Precision Oncology Resistance & PGx Triage Pipeline

Status: DRAFT, awaiting confirmation. No code is written until this plan is approved.

## 0. Global conventions (apply to every schema below)

| Topic | Convention |
|---|---|
| Genome build | Everything is GRCh37/hg19. v1 has **no liftover**: any `NCBI_Build` other than `GRCh37`/`hg19` (case-insensitive; normalized to `GRCh37`) is a hard error. If liftover is added later, every conversion must be logged to `DECISIONS.md`. |
| Chromosomes | Stored without the `chr` prefix (`1`..`22`, `X`, `Y`, `MT`) in all tables. The `chr` prefix is added only when building HGVS IDs for MyVariant.info. |
| File format | UTF-8, tab-separated, header row, LF line endings, `NA` for missing. No pandas index column. |
| Booleans | Written as `True`/`False`. |
| Determinism | Output rows are sorted by explicit keys. Wall-clock timestamps never appear in result tables (they live only in the SQLite cache). |
| Paths and secrets | No absolute paths and no API keys in code. Paths are CLI args with project-root-relative defaults. |
| Cohort tag | `--cohort {toy,luad_mskimpact_2021,hybrid}` prefixes all outputs in `results/tables/`. No new top-level directories are added. |
| Audit trail | Every assumption (missing clinical values, patient collapse, transcript selection, censoring) appends a concise line to `DECISIONS.md`. |
| Fixture oracle columns | Columns prefixed `expected_` exist only in `data/toy/`. Pipeline code must never read them. Only `pytest` does. |

### Script and test layout (proposed)

| Path | Role |
|---|---|
| `scripts/00_make_toy_data.py` | Writes `data/toy/toy_mutations.tsv` and `data/toy/toy_clinical.tsv` from a hand-curated table. No RNG. |
| `scripts/01_parse_cbioportal.py` | Parses a cBioPortal study folder (or the toy files) into canonical tables. |
| `scripts/02_annotate_myvariant.py` | Batch MyVariant.info (hg19) annotator with a local cache. |
| `scripts/03_tier_variants.py` | QC filter, tiering, PGx flag, patient-level collapse. Interface only in this plan (§4.1). |
| `scripts/04_km_survival.R` | Kaplan-Meier stratification and figures. |
| `scripts/tier_rules.py` | Single source of truth for allowlists and thresholds (Tier I/II gene-variant lists, VAF/depth cutoffs, nonsynonymous classes). |
| `tests/` | `test_toy_fixture.py`, `test_parser.py`, `test_annotator.py` (HTTP mocked), `test_tiering.py`. |

Note: `CLAUDE.md` names `00_`–`03_`. Splitting tiering out and putting R at `04_` extends that numbering (see Q7).

---

## 1. Synthetic fixture: 25 patients

Purpose: a tiny, offline, fully deterministic cohort covering every tier, every threshold boundary, every PGx branch, and the survival edge cases. Two files only. Build-agnostic PGx rows and fusions live in the mutations file via `record_type`.

### 1.1 `data/toy/toy_mutations.tsv`: one row per variant/PGx record

| # | Column | Type | Allowed / notes |
|---|---|---|---|
| 1 | `Hugo_Symbol` | str | Gene symbol. |
| 2 | `Chromosome` | str | `1`–`22`,`X`,`Y`. `NA` for PGx rows (star alleles are not coordinates). |
| 3 | `Start_Position` | int | 1-based hg19. `NA` for PGx rows and fusions. |
| 4 | `End_Position` | int | 1-based hg19, inclusive. |
| 5 | `Reference_Allele` | str | `-` for insertions. Real hg19 sequence, never hand-typed. The generator pulls or validates it via the MyVariant hg19 ref check (§3.5). |
| 6 | `Tumor_Seq_Allele2` | str | `-` for deletions. |
| 7 | `Variant_Type` | enum | `SNP`,`DEL`,`INS`,`DNP`,`FUSION`,`NA`. |
| 8 | `Variant_Classification` | enum | `Missense_Mutation`,`Nonsense_Mutation`,`Frame_Shift_Del`,`In_Frame_Del`,`Splice_Site`,`Silent`,`Fusion`,`NA`. |
| 9 | `HGVSp_Short` | str | e.g. `p.L858R`. `NA` if not applicable. |
| 10 | `Transcript_ID` | str | Ensembl transcript, one canonical per gene (the MSK isoform choice is logged). |
| 11 | `NCBI_Build` | str | Always `GRCh37` for real-coordinate rows. `NA` for PGx rows. |
| 12 | `Tumor_Sample_Barcode` | str | Joins to `toy_clinical.SAMPLE_ID`. |
| 13 | `t_ref_count` | int | `NA` for PGx rows and fusions. |
| 14 | `t_alt_count` | int | `NA` for PGx rows and fusions. |
| 15 | `record_type` | enum | `SOMATIC_SNV_INDEL`, `SOMATIC_FUSION`, `GERMLINE_PGX`. |
| 16 | `sv_partner_gene` | str | Fusions only (e.g. `EML4`). |
| 17 | `pgx_diplotype` | str | PGx rows only (e.g. `*2A/*2A`, `*28/*28`). |
| 18 | `pgx_phenotype` | enum | `Poor Metabolizer`,`Intermediate Metabolizer`,`Normal Metabolizer`. PGx rows only. |
| 19 | `expected_qc_flag` | enum | `PASS`,`LOW_CONFIDENCE_FILTERED`,`NA`. Oracle. |
| 20 | `expected_variant_tier` | enum | `I`,`II`,`III`,`NONE`,`NA`. Oracle. |
| 21 | `expected_pgx_flag` | enum | `CHEMO_TOXICITY_HIGH_RISK`,`NONE`,`NA`. Oracle. |

Derived by code, never stored in the fixture: `depth = t_ref_count + t_alt_count`, `VAF = t_alt_count / depth`.

### 1.2 `data/toy/toy_clinical.tsv`: one row per **sample** (patient columns repeated and consistent)

| # | Column | Type | Allowed / notes |
|---|---|---|---|
| 1 | `PATIENT_ID` | str | `TOY_P001`..`TOY_P025`. |
| 2 | `SAMPLE_ID` | str | `TOY_P001_T01` etc. P025 has `_T01` and `_T02`. |
| 3 | `SAMPLE_TYPE` | enum | `Primary`,`Metastasis`. |
| 4 | `ONCOTREE_CODE` | str | `LUAD`. |
| 5 | `SEX` | enum | `Male`,`Female`. |
| 6 | `OS_STATUS` | str | cBioPortal style: `0:LIVING` (censored) or `1:DECEASED` (event). |
| 7 | `OS_MONTHS` | float | `NA` and invalid values are present on purpose (see 1.4). |
| 8 | `GENE_PANEL` | str | `IMPACT468` (informational). |
| 9 | `expected_highest_tier` | enum | `I`,`II`,`III`,`NONE`. Patient-level oracle. |
| 10 | `expected_pgx_flag` | enum | `CHEMO_TOXICITY_HIGH_RISK`,`NONE`. Patient-level oracle. |
| 11 | `expected_in_km` | bool | Whether the patient survives survival-data QC. Oracle. |

### 1.3 Case matrix (intent of each patient)

Coordinates below are the commonly cited hg19 positions. **Every one is re-verified against MyVariant.info hg19 (ref/alt match) at fixture-build time, and any mismatch fails `00_make_toy_data.py`.** "n/a" means the depth/VAF filter does not apply (see Q3).

| Patient | Record(s) | Depth / VAF | Expected QC | Expected variant tier | Patient tier / PGx |
|---|---|---|---|---|---|
| P001 | EGFR L858R (chr7:55259515 T>G) | 1000 / 0.32 | PASS | I | I |
| P002 | EGFR exon-19 in-frame del (E746_A750del, chr7:55242465–55242479) | 1000 / 0.21 | PASS | I | I |
| P003 | KRAS G12C (chr12:25398285 C>A) | 1000 / 0.28 | PASS | I | I |
| P004 | BRAF V600E (chr7:140453136 A>T) | 1000 / 0.15 | PASS | I | I |
| P005 | ALK fusion (EML4–ALK) | n/a | PASS | I | I |
| P006 | ROS1 fusion (CD74–ROS1) | n/a | PASS | I | I |
| P007 | EGFR L858R, low VAF | 2000 / 0.02 | PASS | I (not demoted by low VAF, Q2) | I |
| P008 | EGFR L858R + EGFR T790M (chr7:55249071 C>T) | 1000 / 0.30 and 2500 / 0.012 | PASS, PASS | I, II | I (highest) |
| P009 | EGFR C797S (chr7:55249092 G>C) | 2500 / 0.008 | PASS | II | II |
| P010 | KRAS G12D (chr12:25398284 C>T) | 1000 / 0.03 | PASS | II | II |
| P011 | EGFR T790M | 1000 / 0.049 | PASS | II | II |
| P012 | EGFR T790M, **boundary VAF = 0.05 exactly** (50/950) | 1000 / 0.050 | PASS | II (default, Q1) | II |
| P013 | EGFR L858R, **VAF < 0.005** | 5000 / 0.004 | LOW_CONFIDENCE_FILTERED | NONE | NONE |
| P014 | KRAS G12C, **depth 99** (alt 30, ref 69) | 99 / 0.303 | LOW_CONFIDENCE_FILTERED | NONE | NONE |
| P015 | EGFR T790M, **VAF = 0.005 exactly and depth 200** (alt 1, ref 199) | 200 / 0.005 | PASS (lower bound is inclusive) | II | II |
| P016 | KRAS G12C, **depth = 100 exactly** (alt 30, ref 70) | 100 / 0.30 | PASS (depth bound is inclusive) | I | I |
| P017 | TP53 R175H (chr17:7578406 C>T) | 1000 / 0.40 | PASS | III | III |
| P018 | STK11 truncating variant (coordinates chosen at build) | 1000 / 0.35 | PASS | III | III (**OS_MONTHS = NA**, excluded from KM) |
| P019 | EGFR synonymous variant (`Silent`) | 1000 / 0.30 | PASS | NONE (not nonsynonymous) | NONE (**OS_MONTHS = -1**, excluded from KM) |
| P020 | *No mutation rows* | n/a | n/a | n/a | NONE |
| P021 | EGFR L858R + DPYD `*2A/*2A` Poor Metabolizer | 1000 / 0.35 | PASS | I | I + `CHEMO_TOXICITY_HIGH_RISK` |
| P022 | KRAS G12D + UGT1A1 `*28/*28` Poor Metabolizer | 1000 / 0.02 | PASS | II | II + `CHEMO_TOXICITY_HIGH_RISK` |
| P023 | TP53 missense + DPYD `*1/*2A` **Intermediate** Metabolizer | 1000 / 0.45 | PASS | III | III, **no flag** (Q4) |
| P024 | BRAF V600E + DPYD `*1/*1` + UGT1A1 `*1/*1` Normal | 1000 / 0.18 | PASS | I | I, no flag (**OS_MONTHS = 0.0**, kept, see 1.4) |
| P025 | Two samples. T01 (Primary): EGFR exon-19 del 1000 / 0.20. T02 (Metastasis): same exon-19 del 1000 / 0.18 plus T790M 1000 / 0.02 | as listed | PASS | I, I, II | I (multi-sample collapse test) |

Resulting patient-level distribution:

| Highest tier | Patients | n |
|---|---|---|
| I | P001–P008, P016, P021, P024, P025 | 12 |
| II | P009, P010, P011, P012, P015, P022 | 6 |
| III | P017, P018, P023 | 3 |
| NONE | P013, P014, P019, P020 | 4 |

Total: 25. `CHEMO_TOXICITY_HIGH_RISK`: P021, P022.

### 1.4 Survival edge cases in `toy_clinical.tsv`

| Patient | Condition | Expected handling (logged to `DECISIONS.md`) |
|---|---|---|
| P018 | `OS_MONTHS = NA` | Excluded from KM. Count logged. Retained in tier tables. |
| P019 | `OS_MONTHS = -1` | Invalid. Excluded from KM and logged. |
| P024 | `OS_MONTHS = 0.0` | Kept as a time-0 observation, flagged, logged (Q8). |
| others | Hand-curated mix of `0:LIVING` / `1:DECEASED` and months (illustrative only, no biological claim) | Included. |

After exclusions, the KM population is **n = 23**. KM groups are Tier I (12), Tier II (6), and Tier III/None (5), which equals the default `--min-group-n 5` and exercises that threshold.

### 1.5 Negative tests (generated in `tmp_path`, not stored in `data/toy/`)

- A mutation row with `NCBI_Build = GRCh38`: parser must hard-fail.
- Missing required column: hard-fail naming the column.
- Exact duplicate MAF row: dropped and logged.
- `Tumor_Sample_Barcode` absent from clinical: variant row kept but flagged `ORPHAN_SAMPLE`, logged.

---

## 2. cBioPortal `luad_mskimpact_2021` parser (`01_parse_cbioportal.py`)

### 2.1 Inputs (from `data/raw/luad_mskimpact_2021/`, gitignored)

| File | Used for |
|---|---|
| `data_mutations.txt` | Somatic SNV/indel MAF. |
| `data_clinical_patient.txt` | Patient-level OS. |
| `data_clinical_sample.txt` | Sample-level metadata. |
| `data_sv.txt` (optional) | ALK/ROS1 and other fusions, normalized to `SOMATIC_FUSION` rows. |

Reader rules:
- Skip leading `#` metadata lines. Header is the first non-`#` line.
- **Fail loudly** (naming the file and column) if any required column is missing. Required and optional lists below are confirmed against the real headers on first read, and any mismatch is logged to `DECISIONS.md` before proceeding.
- `--toy` mode reads `data/toy/toy_*.tsv` through the same normalization code, dropping `expected_*` columns.

### 2.2 Required input columns

MAF: `Hugo_Symbol, Chromosome, Start_Position, End_Position, Reference_Allele, Tumor_Seq_Allele2, Variant_Classification, Variant_Type, NCBI_Build, Tumor_Sample_Barcode, t_ref_count, t_alt_count`.
Optional but used when present: `HGVSp_Short, Transcript_ID, Protein_position`.
Clinical (patient): `PATIENT_ID, OS_STATUS, OS_MONTHS`.
Clinical (sample): `PATIENT_ID, SAMPLE_ID`. Optional: `SAMPLE_TYPE, ONCOTREE_CODE, GENE_PANEL`.

### 2.3 Output A: `results/tables/{cohort}_variants_parsed.tsv`

Sort keys: `patient_id, sample_id, chrom, start, ref, alt, gene`.

| Column | Type | Definition |
|---|---|---|
| `cohort` | str | CLI cohort tag. |
| `data_origin` | enum | `REAL` or `SYNTHETIC` (toy and hybrid spike-ins). |
| `patient_id` | str | From the clinical sample table (the MAF carries only the sample barcode). |
| `sample_id` | str | `Tumor_Sample_Barcode`. |
| `record_type` | enum | `SOMATIC_SNV_INDEL`, `SOMATIC_FUSION`, `GERMLINE_PGX`. |
| `gene` | str | `Hugo_Symbol`. |
| `chrom` | str | `chr` prefix stripped. |
| `start`, `end` | int | hg19, 1-based. |
| `ref`, `alt` | str | `-` retained as in MAF. |
| `variant_type` | enum | As in the MAF. |
| `variant_classification` | enum | As in the MAF. |
| `hgvsp_short` | str | May be `NA`. |
| `transcript_id` | str | As in the MAF. No re-selection (Q-decision D3). |
| `ncbi_build` | str | Normalized to `GRCh37`. |
| `t_ref_count`, `t_alt_count` | int | `NA` if absent. |
| `t_depth` | int | `t_ref_count + t_alt_count`. |
| `vaf` | float | `t_alt_count / t_depth`. `NA` if depth is 0 or missing. |
| `is_nonsynonymous` | bool | `variant_classification` ∈ {`Missense_Mutation`, `Nonsense_Mutation`, `Frame_Shift_Del`, `Frame_Shift_Ins`, `In_Frame_Del`, `In_Frame_Ins`, `Splice_Site`, `Nonstop_Mutation`, `Translation_Start_Site`}. `Fusion` is `True` for fusions. Defined in `tier_rules.py`. |
| `hgvs_g_hg19` | str | MyVariant ID, e.g. `chr7:g.55259515T>G` (see 2.5). `NA` for fusion and PGx rows. |
| `pgx_diplotype`, `pgx_phenotype` | str | PGx rows only (hybrid/toy). |
| `sv_partner_gene` | str | Fusion rows only. |

The parser does **not** apply the QC filter or assign tiers. It only computes depth and VAF.

### 2.4 Output B: `results/tables/{cohort}_clinical_parsed.tsv` (one row per patient)

| Column | Type | Definition |
|---|---|---|
| `patient_id` | str | Primary key. |
| `n_samples` | int | Distinct samples in the clinical file for this patient. |
| `sample_ids` | str | `;`-joined, sorted. |
| `sample_types` | str | `;`-joined, sorted, `NA` allowed. |
| `os_months` | float | Parsed. `NA` if missing, non-numeric, or negative (with `os_qc`). |
| `os_status_raw` | str | Original string (e.g. `1:DECEASED`). |
| `os_event` | int | `1` if `1:DECEASED`, `0` if `0:LIVING`, `NA` otherwise. |
| `os_qc` | enum | `OK`, `MISSING_MONTHS`, `NEGATIVE_MONTHS`, `ZERO_MONTHS`, `MISSING_STATUS`. |
| `sex` | str | Optional passthrough. |

### 2.5 HGVS construction (hg19, for MyVariant.info)

| Variant | `hgvs_g_hg19` |
|---|---|
| SNP | `chr{c}:g.{pos}{ref}>{alt}` |
| DEL (`alt = -`) | `chr{c}:g.{start}_{end}del`, or `chr{c}:g.{start}del` if single base |
| INS (`ref = -`) | `chr{c}:g.{start}_{start+1}ins{alt}` |
| DNP/ONP/delins | `chr{c}:g.{start}_{end}delins{alt}` |

### 2.6 Parsing and QC rules (each logged in `DECISIONS.md` the first time it fires)

1. Build check: hard-fail on non-GRCh37.
2. Exact duplicate rows (same sample, chrom, start, ref, alt, transcript) are dropped. The count is logged.
3. Patient mapping: MAF rows whose sample is absent from the sample file are kept with `patient_id = NA` and logged.
4. Transcript: the MAF-provided `Transcript_ID` is carried as-is, with no re-selection. Different transcripts for one genomic variant are kept as rows, and the annotator dedupes on `hgvs_g_hg19`.
5. Survival censoring: `0:LIVING` → censored (0), `1:DECEASED` → event (1). Anything else → `NA` + `os_qc`.
6. Multi-sample patients are **not** collapsed here. Collapse happens in 03.

---

## 3. MyVariant.info hg19 batch annotator (`02_annotate_myvariant.py`)

### 3.1 Input

`results/tables/{cohort}_variants_parsed.tsv`. The set sent to the API is the unique non-NA `hgvs_g_hg19` among `SOMATIC_SNV_INDEL` rows with `is_nonsynonymous = True`. QC-filtered variants are still annotated, so changing thresholds never requires re-fetching.

### 3.2 API contract

- Endpoint: `POST https://myvariant.info/v1/variant` with `ids=<comma-joined HGVS>`, `assembly=hg19` passed explicitly, and a fixed `fields=` list (3.4).
- Batch size: 500 (below the service's 1000-ID cap).
- Retries with exponential backoff. No API key, and nothing in code or logs that could hold one.
- `--offline` flag: cache-only. A miss is a hard error listing the missing IDs (so reruns are instant and deterministic).

### 3.3 Cache: `data/cache/myvariant_hg19.sqlite`

Table `myvariant_cache`:

| Column | Type | Definition |
|---|---|---|
| `cache_key` | TEXT PK | sha256 of `hgvs_id\|assembly\|fields\|api_base`. |
| `hgvs_id` | TEXT | Query ID. |
| `assembly` | TEXT | Always `hg19`. |
| `fields` | TEXT | Requested field list. |
| `http_status` | INT | 200 for hit, 200 with `notfound` for no record. |
| `notfound` | INT (0/1) | Negative results are cached too. |
| `response_json` | TEXT | Raw hit JSON, keys sorted. |
| `fetched_at_utc` | TEXT | Provenance only. Never copied to result tables. |

Table `cache_meta`: `schema_version`, `api_base`, `client_version`.

### 3.4 Output: `results/tables/{cohort}_annotations_hg19.tsv` (one row per unique `hgvs_g_hg19`)

Sorted by `hgvs_g_hg19`.

| Column | Type | Definition |
|---|---|---|
| `hgvs_g_hg19` | str | Primary key (query ID). |
| `query_assembly` | str | `hg19`. |
| `mv_found` | bool | MyVariant returned a record. |
| `mv_id` | str | Returned `_id`. |
| `build_check` | enum | `OK`, `REF_MISMATCH`, `ID_MISMATCH`, `NOT_FOUND`. See 3.5. |
| `dbsnp_rsid` | str | If present. |
| `clinvar_variation_id` | str | If present. |
| `clinvar_clinsig` | str | Distinct significances, sorted, `;`-joined. |
| `clinvar_review_status` | str | If present. |
| `civic_evidence_n` | int | Count of CIViC evidence items (0 if none). |
| `civic_evidence_json` | str | Compact, sorted JSON list of `{drug, disease, evidence_level, evidence_direction, clinical_significance}`. |
| `cosmic_id` | str | If present. |
| `cadd_phred` | float | If present. |
| `gnomad_af` | float | Population AF if present. |
| `sift_pred`, `polyphen2_pred` | str | If present. |

**Field paths are confirmed by a one-time live probe** on known variants (EGFR L858R, KRAS G12C). The probe results and final `fields=` list are logged to `DECISIONS.md`. Fields that are absent for a variant come out as `NA`, never as an error.

### 3.5 Genome-build guard

For each hit, compare returned `_id` (and `vcf.ref`/`vcf.alt` if requested) to the query. Mismatch → `build_check = REF_MISMATCH` or `ID_MISMATCH`. If more than 1% of queried variants mismatch, the script stops with a "likely wrong genome build" error, per the "never mix hg19/hg38" rule. This same check validates the toy fixture coordinates.

---

## 4. R Kaplan-Meier stratification (`04_km_survival.R`)

Packages: `survival`, `survminer`, `ggplot2`, `optparse`. R ≥ 4.2.

### 4.1 Input contract: `results/tables/{cohort}_patient_tiers.tsv` (produced by `03_tier_variants.py`)

One row per patient. Sorted by `patient_id`.

| Column | Type | Definition |
|---|---|---|
| `patient_id` | str | Primary key. |
| `os_months` | float | From clinical parser. |
| `os_event` | int | 1 = deceased, 0 = censored. |
| `os_qc` | enum | As in 2.4. |
| `highest_tier` | enum | `I`, `II`, `III`, `NONE`, computed over passing variants across all of the patient's samples (Q5). |
| `n_variants_pass` | int | Nonsynonymous variants with `qc_flag = PASS`. |
| `n_variants_filtered` | int | Variants flagged `LOW_CONFIDENCE_FILTERED`. |
| `top_variant` | str | e.g. `EGFR p.L858R`, the highest-tier variant. |
| `pgx_flag` | enum | `CHEMO_TOXICITY_HIGH_RISK` or `NONE`. |
| `pgx_genes` | str | `;`-joined genes triggering the flag, or `NA`. |

(The variant-level companion `{cohort}_variants_tiered.tsv` carries `qc_flag`, `qc_reason`, `variant_tier`, `vaf_band` (`LOW` < 0.05 ≤ `HIGH`), and `n_samples_with_variant`. That schema is specified when `03` is planned.)

### 4.2 CLI

| Arg | Default | Meaning |
|---|---|---|
| `--cohort` | required | Selects the input file. |
| `--results-dir` | `results` | Relative to the project root. No absolute paths. |
| `--min-group-n` | `5` | Minimum group size. Smaller groups are dropped from the test and logged. |
| `--stratify-by` | `tier` | `tier` or `pgx`. |
| `--time-unit` | `months` | Axis label. |

### 4.3 Analysis rules

1. Drop rows with `os_qc` ∈ {`MISSING_MONTHS`, `NEGATIVE_MONTHS`, `MISSING_STATUS`}, with counts printed and recorded in the summary table. `ZERO_MONTHS` is kept (Q8).
2. `--stratify-by tier` groups are an ordered factor: **Tier I**, **Tier II**, **Tier III / None** (`III` and `NONE` are merged because patients with no passing nonsynonymous variant and Tier III patients are both "no actionable biomarker").
3. `--stratify-by pgx` groups: `CHEMO_TOXICITY_HIGH_RISK` vs `NONE`.
4. Model: `Surv(os_months, os_event) ~ group`. KM via `survfit`, global log-rank via `survdiff`, and pairwise log-rank (`pairwise_survdiff`, BH-adjusted).
5. Figure: `ggsurvplot` with confidence bands, risk table, censor ticks, log-rank p-value. `ggplot2` theme set explicitly (publication style, colorblind-safe palette, fixed width/height/dpi).

### 4.4 Outputs

| File | Columns / content |
|---|---|
| `results/tables/{cohort}_km_summary.tsv` | `stratify_by, group, n, n_events, n_censored, median_os, median_lcl, median_ucl, dropped_reason` |
| `results/tables/{cohort}_km_logrank.tsv` | `stratify_by, comparison, chisq, df, p_value, p_adj_BH` (global + pairwise rows) |
| `results/tables/{cohort}_km_exclusions.tsv` | `patient_id, os_qc, reason` |
| `results/figures/{cohort}_km_by_{tier\|pgx}.pdf` and `.png` | The KM plot (PDF vector, PNG at 300 dpi) |

Toy expectation: n = 23 analysed (I = 12, II = 6, III/None = 5), 2 exclusions (P018, P019), and 2 PGx-flagged patients.

---

## 5. Open questions (defaults assumed unless you object)

| # | Ambiguity | Proposed default |
|---|---|---|
| Q1 | Tier II is defined for "low-VAF 0.005 ≤ VAF < 0.05", but what happens to a resistance variant (e.g. T790M) at VAF ≥ 0.05? Read literally it would fall through to Tier III. | Resistance-allowlist variants (EGFR T790M, C797S, KRAS G12D) are Tier II for any VAF ≥ 0.005. `vaf_band` records LOW/HIGH. The 0.05 cut is descriptive, not a gate. Tested by P011/P012. |
| Q2 | Does a Tier I biomarker at low VAF (P007, 0.02) stay Tier I? | Yes. Tier I is identity-based, not VAF-based. |
| Q3 | ALK/ROS1 fusions have no ref/alt counts, so the depth/VAF filter cannot apply. Real data would come from `data_sv.txt`. | The filter applies only when counts exist. Fusions without counts are `PASS`, with a logged decision. |
| Q4 | "Poor-metabolizer alleles": do intermediate metabolizers (DPYD `*1/*2A`) flag? | Only `Poor Metabolizer` phenotype flags. Intermediate does not (P023 tests this). Easy to widen. |
| Q5 | Multi-sample patients: how to collapse? | Patient tier = highest tier among passing variants across all samples. Identical variants across samples stay as separate variant rows and are counted once via `n_samples_with_variant`. |
| Q6 | Missing counts or depth 0: filter or pass? | `LOW_CONFIDENCE_FILTERED` with `qc_reason = MISSING_COUNTS` (conservative), logged. |
| Q7 | Script numbering: `CLAUDE.md` lists `00_`–`03_`. | Use `00_` toy, `01_` parser, `02_` annotator, `03_` tiering, `04_` KM. Please confirm. |
| Q8 | Survival origin and zero-time. cBioPortal `OS_MONTHS` origin differs by study (diagnosis vs. sequencing), which can cause left-truncation/immortal-time bias. | Record the dataset's documented time origin in `DECISIONS.md` on first read. Keep `OS_MONTHS = 0` rows and flag them. |
| Q9 | Exon-19 deletion definition for Tier I. | In-frame del/delins within EGFR exon 19 (approx. codons 729–761 of the canonical transcript), confirmed against Ensembl exon coordinates and logged. |
| Q10 | Fixture `expected_*` oracle columns live inside the two toy files. | Accepted. They are ignored by the pipeline and consumed only by tests. |

## 6. DECISIONS.md seed entries (to be written during implementation)

- D1: No liftover in v1; non-GRCh37 is a hard error.
- D2: Fusions bypass VAF/depth filtering when counts are absent (Q3).
- D3: Transcript taken as provided in the MAF, with no re-selection.
- D4: Patient-level collapse rule (Q5).
- D5: Missing counts are treated as LOW_CONFIDENCE_FILTERED (Q6).
- D6: PGx "poor metabolizer only" rule (Q4).
- D7: Survival QC exclusions and the `ZERO_MONTHS` policy (Q8).
- D8: Final MyVariant `fields=` list after the live probe.

## 7. Acceptance criteria for approving implementation

1. `00_make_toy_data.py` regenerates both toy files byte-identically, and all 25 coordinates pass the hg19 ref check.
2. The parser round-trips the toy data and rejects every negative case in §1.5.
3. The annotator makes zero network calls on a second run and in `--offline` mode.
4. Tiering reproduces every `expected_*` oracle value.
5. The R script yields exactly the n = 23 (12/6/5) KM population and writes all outputs in §4.4.