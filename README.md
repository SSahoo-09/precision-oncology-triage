# Precision Oncology Resistance & PGx Triage Pipeline

A small, fully tested translational-genomics pipeline that turns targeted-panel somatic mutations from a lung
adenocarcinoma cohort into **tiered clinical actionability calls**, **pharmacogenomic (PGx) safety flags** and a
**Kaplan–Meier survival analysis**, with every assumption written to an audit trail.

It is modelled on the workflow of clinical precision-oncology and liquid-biopsy reports (MSK-IMPACT,
FoundationOne CDx, Guardant360): ingest somatic variants and germline PGx markers, annotate them, assign
AMP/ASCO/CAP-*inspired* evidence tiers, flag chemotherapy-toxicity risk, and relate the result to overall survival.

> **Research prototype, not a medical device.** The tiering is an inspired simplification of the AMP/ASCO/CAP
> guidelines, not a conformant implementation, and nothing here has been clinically validated. Do not use it to
> make patient-care decisions.

## What this project demonstrates

- **Reproducible data engineering:** deterministic outputs (sorted rows, no timestamps in result tables, LF line
  endings), a local SQLite cache for every API response, and byte-identical reruns, checked by tests.
- **Bioinformatics correctness:** a hard genome-build guard (GRCh37/hg19 only, no silent liftover), an
  automatic ">1 % of variants mismatch hg19" stop, exact-arithmetic QC thresholds, and independent oracle
  data for every tier boundary.
- **Clinical reasoning made explicit:** the tiering rules live in one module (`tier_rules.py`), every ambiguity in
  the specification was resolved as a numbered decision (Q1–Q10), and every data-dependent assumption is appended to
  `DECISIONS.md` idempotently.
- **Two languages, one pipeline:** Python (≥ 3.10, standard library only) for ingestion, annotation, tiering and
  tests; R (≥ 4.2) for survival modelling and publication-style figures, with graceful fallbacks when optional
  packages are missing.
- **Honest synthetic data:** a hybrid cohort mixes the real data with clearly labelled synthetic spike-ins
  (`data_origin=SYNTHETIC`) so that rare branches (Tier II resistance, PGx flags) can be exercised end to end
  without pretending they are findings.

## Pipeline

```mermaid
flowchart LR
    RAW["cBioPortal files<br/>data/raw"] --> P01
    TOY["00 toy fixture<br/>25 synthetic patients"] --> P01
    P01["01 parse<br/>normalise, hg19 check,<br/>depth / VAF, HGVS"] --> P02["02 annotate<br/>MyVariant.info hg19<br/>+ SQLite cache"]
    P01 --> P03
    P02 --> P03["03 tier<br/>QC, Tier I-III, PGx flag,<br/>patient collapse"]
    P03 --> P04["04 Kaplan-Meier (R)<br/>strata, log-rank, figure"]
    P03 -. "real patient tiers" .-> P05["05 hybrid builder<br/>synthetic ctDNA + PGx<br/>spike-ins"]
    RAW --> P05
    P05 --> P01
```

| Step | Script | Reads | Writes |
|---|---|---|---|
| 00 | `scripts/00_make_toy_data.py` | – (hand-curated table) | `data/toy/toy_mutations.tsv`, `toy_clinical.tsv` (25 patients, with `expected_*` oracle columns) |
| 01 | `scripts/01_parse_cbioportal.py` | cBioPortal files (or the toy files) | `{cohort}_variants_parsed.tsv` (25 columns), `{cohort}_clinical_parsed.tsv` (9) |
| 02 | `scripts/02_annotate_myvariant.py` | parsed variants | `{cohort}_annotations_hg19.tsv` (16), `data/cache/myvariant_hg19.sqlite` |
| 03 | `scripts/03_tier_variants.py` | parsed variants + annotations + clinical | `{cohort}_variants_tiered.tsv` (44), `{cohort}_patient_tiers.tsv` (10) |
| 04 | `scripts/04_km_survival.R` | patient tiers | `{cohort}_km_summary.tsv`, `_km_logrank.tsv`, `_km_exclusions.tsv`, `results/figures/{cohort}_km_os.png` (+ `.pdf`) |
| 05 | `scripts/05_make_hybrid_cohort.py` | real files + real patient tiers | `data/hybrid/` (cBioPortal layout) + `spikein_manifest.tsv` |
| – | `scripts/run_all.py` | – | runs the steps above in order |
| – | `scripts/tier_rules.py` | – | the single source of truth for thresholds and allowlists |

All tables are tab-separated, UTF-8, LF-terminated, with `NA` for missing values. Cohorts are `toy`,
`luad_mskimpact_2021` and `hybrid`; table names are prefixed with the cohort.

## Quick start

**Requirements:** Python ≥ 3.10 (no third-party packages needed to run; `pytest` to test), R ≥ 4.2 with the
`survival` package (ships with R). `survminer` and `ggplot2` are optional and only change how the figure is drawn.

```bash
# 1. Synthetic fixture only: no network and no raw data needed
python scripts/run_all.py --cohorts toy --skip-annotate

# 2. Same, with MyVariant.info annotation (network on the first run, cached afterwards)
python scripts/run_all.py --cohorts toy

# 3. Real cohort + hybrid cohort (after placing the raw files, see "Data")
python scripts/run_all.py

# Re-run later without any network access
python scripts/run_all.py --offline

# See what would run
python scripts/run_all.py --dry-run
```

`run_all.py` options: `--cohorts` (any of the three, default = toy plus the real and hybrid cohorts when the raw
files are present), `--offline` (step 02 reads only the cache), `--skip-r` (stop after the Python steps),
`--skip-annotate`, `--no-decisions`, `--dry-run`. The first failing step stops the run (exit code 1); a run that cannot
start, for example because the raw files or `Rscript` are missing, exits with code 2.

Every step is also an ordinary command:

```bash
python scripts/00_make_toy_data.py [--verify-hg19]        # regenerate the fixture; optionally verify coordinates online
python scripts/01_parse_cbioportal.py --cohort luad_mskimpact_2021
python scripts/02_annotate_myvariant.py --cohort luad_mskimpact_2021 [--offline] [--probe]
python scripts/03_tier_variants.py --cohort luad_mskimpact_2021
Rscript scripts/04_km_survival.R --cohort luad_mskimpact_2021
python scripts/05_make_hybrid_cohort.py [--n-resistance 4] [--pgx-fraction 0.5] [--seed 42]
```

`02_annotate_myvariant.py --probe` queries two known variants (EGFR L858R, KRAS G12C) and logs the response paths
actually returned, which is how the CIViC schema change in MyVariant.info v2 was caught.

## Data

The real cohort is the cBioPortal study **`luad_mskimpact_2021`** (MSK-IMPACT targeted sequencing, GRCh37).
The data are not redistributed here; download the study from the
[cBioPortal datasets page](https://www.cbioportal.org/datasets), follow its citation and usage terms, and place
these files in `data/raw/luad_mskimpact_2021/` (or directly in `data/raw/`):

| File | Required | Used for |
|---|---|---|
| `data_mutations.txt` | yes | somatic SNVs / indels (`t_ref_count`, `t_alt_count`, `NCBI_Build`, …) |
| `data_clinical_patient.txt` | yes | `PATIENT_ID`, `OS_STATUS`, `OS_MONTHS` |
| `data_clinical_sample.txt` | yes | sample → patient mapping, `SAMPLE_TYPE` |
| `data_sv.txt` | no | fusions (ALK / ROS1 drivers) |

`data/raw/` is git-ignored. `data/cache/` (MyVariant.info responses) can be committed to make offline reruns work
for everyone.

## Clinical logic

Everything below is implemented once, in `scripts/tier_rules.py`, and tested against an independent oracle.

### QC filter

A somatic call is `LOW_CONFIDENCE_FILTERED` when **VAF < 0.005 or total depth < 100×**. Both bounds are inclusive on
the passing side (VAF = 0.005 and depth = 100 pass) and are evaluated with exact rational arithmetic, never floats.

### Tiers (AMP/ASCO/CAP-inspired)

| Tier | Meaning | Rule |
|---|---|---|
| **I** | FDA-approved / guideline biomarker | EGFR exon-19 deletion or L858R, KRAS G12C, BRAF V600E, ALK or ROS1 fusion; identity-based, never demoted by low VAF |
| **II** | Acquired resistance / emerging biomarker | EGFR T790M, EGFR C797S, KRAS G12D with a QC-passing call |
| **III** | VUS / passenger | any other QC-passing nonsynonymous variant |
| **NONE** | no actionable evidence | filtered, synonymous, or no variants |

### PGx safety alert

`CHEMO_TOXICITY_HIGH_RISK` is raised only for **Poor Metabolizer** *DPYD* or *UGT1A1* calls. Intermediate and normal
metabolizers are not flagged.

### Patient-level collapse

A patient's tier is the **highest tier across all samples** that carry a QC-passing variant; the same variant seen in
several samples or on several transcripts is counted once. Fusions without read counts pass QC (their read support is
not an allele count).

### Survival strata

Kaplan–Meier groups are **Tier I**, **Tier II** and **Tier III/None** (Tier III and NONE are merged because both mean
"no actionable biomarker"). Patients are analysed when `os_qc` is `OK` or `ZERO_MONTHS` (a time of 0 is kept);
`MISSING_STATUS`, `MISSING_MONTHS` and `NEGATIVE_MONTHS` are excluded and listed. Empty strata stay in the summary with
n = 0 and are left out of the model; the log-rank test is skipped when fewer than two strata are populated.

### Decisions that resolved ambiguities in the specification

| # | Question | Decision |
|---|---|---|
| Q1 | Tier II is defined for 0.005 ≤ VAF < 0.05; what at VAF ≥ 0.05? | Allowlist variants stay Tier II for any passing VAF; the 0.05 cut only labels `vaf_band` (LOW/HIGH) |
| Q2 | Does a low-VAF Tier I biomarker stay Tier I? | Yes |
| Q3 | Fusions have no allele counts | The VAF/depth filter applies only when counts exist; otherwise PASS |
| Q4 | Do intermediate metabolizers flag? | No, only Poor Metabolizer |
| Q5 | Multi-sample patients | Highest tier across samples; identical variants counted once |
| Q6 | Missing counts / depth 0 | `LOW_CONFIDENCE_FILTERED` (`MISSING_COUNTS`) |
| Q7 | Script numbering | `00`–`05`, plus `run_all.py` |
| Q8 | Survival time origin and zero-time rows | Origin is dataset-defined and **not verified here**; `OS_MONTHS = 0` rows are kept and flagged |
| Q9 | EGFR exon-19 deletion definition | In-frame del/delins starting in codons 729–761; **an approximation, not yet confirmed against Ensembl exon coordinates** |
| Q10 | Oracle columns in the toy files | Allowed (`expected_*`); only tests read them |

## Engineering rules

- **Genome build integrity:** every coordinate is GRCh37/hg19. `01` hard-fails on any other `NCBI_Build`; `02`
  compares MyVariant.info's returned alleles with the input and stops (exit code 3, no table written) if more than
  1 % mismatch.
- **API hygiene:** responses are cached in `data/cache/myvariant_hg19.sqlite` (including "not found"), so reruns are
  instant and deterministic. `--offline` fails loudly, listing the missing IDs. No API keys, no absolute paths.
- **Language separation:** Python in `scripts/` for ingestion, API work, tiering and `pytest`; R in `scripts/` for
  survival modelling and figures.
- **Audit trail:** every assumption about missing values, duplicates, transcripts, orphan samples, survival
  censoring, synthetic data and the final MyVariant field schema is appended to `DECISIONS.md`. Appends are idempotent
  (a rerun adds nothing) and each entry names the script that wrote it.
- **Determinism:** result tables never contain timestamps. The hybrid builder selects patients and draws read counts
  from SHA-256 hashes of `(seed, stream, patient)` instead of the `random` module, whose sampling algorithms may change
  between Python versions.

## The hybrid cohort

`05_make_hybrid_cohort.py` copies the real study into `data/hybrid/` (same file names, so the usual steps read it) and
adds, tagged `data_origin=SYNTHETIC` and listed in `spikein_manifest.tsv`:

1. **ctDNA resistance calls:** for patients who are *not* Tier I in the real cohort, have usable survival data and at
   least one sample, a new plasma sample `<PATIENT>-ctDNA-SYN` carries one low-VAF call (EGFR T790M, EGFR C797S or
   KRAS G12D; 1,500–4,000× depth, VAF about 0.6–4.5 %, always inside [0.005, 0.05)). Spiked patients therefore move from Tier III/None to Tier II.
2. **Germline PGx calls:** *DPYD* and *UGT1A1* diplotypes for half of the patients, with fixed phenotype shares and at
   least one poor-metabolizer call per gene.

Real `OS_STATUS` / `OS_MONTHS` are never altered, the real files are never modified, and real rows are explicitly
tagged `REAL`. **Survival results from the hybrid cohort are not findings:** they exist to prove that the Tier II
stratum, the PGx flag and the multi-sample collapse work end to end. A resistance mutation in a patient without a
Tier I driver is biologically artificial by design.

## Tests

```bash
python -m pytest                    # 453 Python tests
Rscript tests/test_survival.R       # 42 R tests (377 assertions); no testthat needed
```

| Suite | Tests | What it covers |
|---|---|---|
| `tests/test_toy_fixture.py` | 101 | fixture schema and determinism, every QC/tier boundary (VAF 0.005 and 0.05, depth 99/100), PGx branches, survival edge cases, `tier_rules` unit tests, hg19 verification logic (network mocked) |
| `tests/test_parser.py` | 125 | `#` comment lines, required columns, `chr` stripping, hg19/GRCh38 handling, depth/VAF, HGVS construction, duplicates, orphan samples, SV fusions, hybrid columns, CLI |
| `tests/test_annotator.py` | 77 | batching (≤ 500), request shape and retries, SQLite cache schema and offline mode, field extraction (ClinVar, CIViC incl. the v2 layout, COSMIC, CADD, gnomAD, SIFT, PolyPhen-2), build guard at the 1 % boundary |
| `tests/test_tiering.py` | 70 | oracle agreement for all 25 toy patients, multi-sample collapse, `top_variant` tie-breaks, annotation join audit, idempotent `DECISIONS.md` |
| `tests/test_hybrid.py` | 54 | deterministic selection, eligibility rules, exact file layout, real inputs untouched, tagging of every synthetic row, full flow through steps 01–04 |
| `tests/test_run_all.py` | 26 | planning, pre-flight checks, failure handling, two genuine end-to-end runs of every script in an isolated project copy |
| `tests/test_survival.R` | 42 | CLI parsing, exclusions, hand-checked medians, an independent log-rank implementation cross-checked against `survdiff`, all three plot engines, 300 dpi PNG header and single-page PDF checks, LF-only output |

No test touches the network. Tests that need R or optional R packages skip themselves when those are absent.
The R suite exercises the Windows line-ending case by asserting that every file is written through a binary-mode
connection.

## Results

### Synthetic fixture (25 patients)

Built so that every branch has a known answer (checked row by row against the `expected_*` oracle).

| Highest tier | Patients |
|---|---|
| I | 12 |
| II | 6 |
| III | 3 |
| NONE | 4 |

Two patients carry `CHEMO_TOXICITY_HIGH_RISK` (one *DPYD*, one *UGT1A1*). Kaplan–Meier analysis uses 23 patients
(two excluded: one missing and one negative `OS_MONTHS`; one patient with `OS_MONTHS = 0` is kept):

| Stratum | n | Events | Median OS (months) |
|---|---|---|---|
| Tier I | 12 | 6 | 31.0 |
| Tier II | 6 | 4 | 13.4 |
| Tier III/None | 5 | 3 | 11.9 |

Global log-rank test, 2 df: p = 0.092. These survival times are illustrative values written into the fixture; they
carry no biological meaning.

### Real cohort: `luad_mskimpact_2021`

| Item | Result |
|---|---|
| Patients | 93 |
| Variant / fusion rows parsed | 1,071 |
| Unique nonsynonymous variants annotated (MyVariant.info, hg19) | 527, all with `build_check = OK` |
| Highest tier per patient | Tier I = 86, Tier II = 0, Tier III = 7, NONE = 0 |
| Patients analysed for survival | 92 of 93 (1 excluded: `MISSING_STATUS`) |
| Tier I | n = 85, 55 events, median OS 38.9 months |
| Tier II | n = 0 (empty stratum, left out of the model) |
| Tier III/None | n = 7, 4 events, median OS 36.2 months |
| Global log-rank (Tier I vs Tier III/None) | χ² = 0.0099, 1 df, p = 0.92 |

How to read this:

- **No difference is detectable, and none could be:** with 7 patients (4 events) in the comparison group the test has
  very little power. A large p-value here is absence of evidence, not evidence of equivalence.
- **Tier II is empty** because no patient has a Tier II variant as their *highest*-tier finding; a patient carrying both
  a Tier I driver and a Tier II variant is, by definition, Tier I.
- **Every patient has at least one QC-passing nonsynonymous variant or fusion** (NONE = 0).
- Survival times follow the dataset's own `OS_MONTHS` definition; its time origin was not verified, so
  left-truncation or immortal-time effects were not assessed.
- These are descriptive results from a single cohort, not a validation of the tiering as a prognostic marker.

### Hybrid cohort

The hybrid cohort is verified in the test suite on a small synthetic study: the spiked patients (and only they)
move to Tier II, Tier I patients and all survival fields are unchanged, poor-metabolizer calls produce exactly the
expected `CHEMO_TOXICITY_HIGH_RISK` flags, and the Kaplan–Meier step reports a populated Tier II stratum while the
real cohort alone reports it as empty. Run it on the real data with `python scripts/run_all.py`; with the default
settings, up to four of the seven non-Tier-I patients receive a resistance call, so both resulting strata are small
and are flagged as such in `DECISIONS.md`.

## Known limitations

- **Single cohort, hg19 only.** There is no liftover; a non-GRCh37 file is rejected.
- **Exon-19 deletion range** (codons 729–761) is an approximation that has not been confirmed against Ensembl exon
  coordinates.
- **Tiering is allowlist-based.** It does not read CIViC or ClinVar evidence levels to assign tiers; the annotations
  are carried alongside for review.
- **PGx calls are synthetic.** The real study has no germline PGx data, so the PGx logic is exercised only by the toy
  and hybrid cohorts, and the hybrid phenotype shares are illustrative, not population-calibrated.
- **MyVariant.info schema drift** is possible (it already happened once for CIViC); `--probe` and the logged field
  schema are the safeguards.
- **Line endings:** steps 04 and 05 write `DECISIONS.md` as pure LF on every platform; steps 00–03 use Python's
  text mode, so on Windows a `DECISIONS.md` written by them has CRLF endings until the next R or hybrid step
  normalises it.

## Repository layout

```
CLAUDE.md                project rules (genome build, tiering, language separation, audit trail)
PLAN.md                  design document and table schemas
DECISIONS.md             audit trail written by the pipeline
data/
  raw/                   real cBioPortal files (git-ignored)
  toy/                   synthetic 25-patient fixture
  hybrid/                real cohort + synthetic spike-ins (generated by step 05)
  cache/                 cached MyVariant.info responses (SQLite)
scripts/                 00_ … 05_ pipeline steps, run_all.py, tier_rules.py
tests/                   pytest suites and the R test script
results/
  tables/                all tab-separated outputs
  figures/               Kaplan–Meier plots (PNG 300 dpi + PDF)
```

## Development & AI Usage

This project was built as a translational genomics learning exercise using AI-assisted pair programming (Claude and Gemini) to scaffold the Python/R pipeline architecture, write `pytest` and R test suites, and troubleshoot cross-platform edge cases. All biological rules, clinical tier boundaries, genome-build checks, and survival exclusions were manually reviewed and recorded in `DECISIONS.md`.


## Acknowledgements

Data: [cBioPortal for Cancer Genomics](https://www.cbioportal.org) — *Lung Adenocarcinoma (MSK, 2021)* (`luad_mskimpact_2021`, [cBioPortal study page](https://www.cbioportal.org/study/summary?id=luad_mskimpact_2021); Cerami et al., *Cancer Discovery* 2012; Gao et al., *Science Signaling* 2013; Cheng et al., *J Mol Diagn* 2015). Annotation: [MyVariant.info](https://myvariant.info) (ClinVar, CIViC, COSMIC, CADD, gnomAD, dbNSFP, dbSNP). Survival analysis: the R packages `survival`, `survminer` and `ggplot2`.

