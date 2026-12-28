#!/usr/bin/env python3
"""Apply QC, tiering and PGx rules, then collapse to one row per patient.

Inputs (all in --tables-dir, default results/tables):
    {cohort}_variants_parsed.tsv      from 01_parse_cbioportal.py   (required)
    {cohort}_clinical_parsed.tsv      from 01_parse_cbioportal.py   (required)
    {cohort}_annotations_hg19.tsv     from 02_annotate_myvariant.py (optional, see below)

Outputs:
    {cohort}_variants_tiered.tsv   one row per parsed row, in the parsed order
    {cohort}_patient_tiers.tsv     one row per patient (the input contract of the R script, PLAN.md 4.1)

All thresholds and allowlists come from tier_rules.py; nothing is redefined here.

variants_tiered columns
-----------------------
The 25 parsed columns, then
    qc_flag, qc_reason          tier_rules.qc_assess (PASS / LOW_CONFIDENCE_FILTERED; NA for PGx rows)
    variant_tier                I / II / III / NONE (NA for PGx rows)
    vaf_band                    LOW (< 0.05) / HIGH (>= 0.05) / NA; descriptive only
    pgx_flag                    CHEMO_TOXICITY_HIGH_RISK / NONE on PGx rows, NA elsewhere
    n_samples_with_variant      distinct samples of the same patient carrying the same variant
                                (NA on PGx rows). Orphan rows (patient_id NA) count per sample.
then 13 annotation columns joined on hgvs_g_hg19 (NA where a row was not annotated).

Patient-level collapse (Q5)
---------------------------
* A variant identity is (gene, chrom, start, end, ref, alt) for SNV/indel rows, (gene, partner) for
  fusions. Rows for one identity across samples or transcripts are counted once.
* highest_tier: highest variant_tier over all of the patient's rows (QC-filtered rows are tier NONE).
* n_variants_pass: identities that are nonsynonymous and PASS QC in at least one sample.
* n_variants_filtered: identities (any classification) that never PASS QC in any sample.
* top_variant: among identities at the patient's highest tier, the one passing in the most samples,
  then the highest VAF, then label order. NA when highest_tier is NONE.
* pgx_flag / pgx_genes: CHEMO_TOXICITY_HIGH_RISK and the sorted genes when any PGx row is flagged.
* Patients with no variant rows get highest_tier NONE and zero counts. Rows with patient_id NA
  (orphan samples) stay in variants_tiered but cannot be assigned to a patient.

If the annotation table is missing the run continues with NA annotation columns, prints a warning
and logs the fact to DECISIONS.md. Tiering itself does not use annotations.

Exit codes: 0 ok, 1 error.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

import tier_rules as tr

PROJECT_ROOT = Path(__file__).resolve().parents[1]
NA = "NA"
COHORTS = ("toy", "luad_mskimpact_2021", "hybrid")

# Must stay identical to 01_parse_cbioportal.VARIANT_COLUMNS (checked by the tests).
PARSED_COLUMNS: List[str] = [
    "cohort", "data_origin", "patient_id", "sample_id", "record_type", "gene", "chrom", "start", "end",
    "ref", "alt", "variant_type", "variant_classification", "hgvsp_short", "transcript_id", "ncbi_build",
    "t_ref_count", "t_alt_count", "t_depth", "vaf", "is_nonsynonymous", "hgvs_g_hg19", "pgx_diplotype",
    "pgx_phenotype", "sv_partner_gene",
]
CLINICAL_REQUIRED: List[str] = ["patient_id", "os_months", "os_event", "os_qc"]
# Must be a subset of 02_annotate_myvariant.ANNOTATION_COLUMNS (checked by the tests).
ANNOTATION_CARRIED: List[str] = [
    "mv_found", "build_check", "dbsnp_rsid", "clinvar_variation_id", "clinvar_clinsig", "clinvar_review_status",
    "civic_evidence_n", "civic_evidence_json", "cosmic_id", "cadd_phred", "gnomad_af", "sift_pred", "polyphen2_pred",
]
ANNOTATION_REQUIRED: List[str] = ["hgvs_g_hg19", "query_assembly"] + ANNOTATION_CARRIED
TIER_COLUMNS: List[str] = [
    "qc_flag", "qc_reason", "variant_tier", "vaf_band", "pgx_flag", "n_samples_with_variant",
]
VARIANT_TIERED_COLUMNS: List[str] = PARSED_COLUMNS + TIER_COLUMNS + ANNOTATION_CARRIED
PATIENT_TIER_COLUMNS: List[str] = [
    "patient_id", "os_months", "os_event", "os_qc", "highest_tier", "n_variants_pass", "n_variants_filtered",
    "top_variant", "pgx_flag", "pgx_genes",
]
_TIERS = ("I", "II", "III", "NONE")
_MAX_LABELS_LOGGED = 20


class TieringError(Exception):
    """Fatal input problem (missing table, stale join, inconsistent cohort, ...)."""


# --------------------------------------------------------------------------- #
# Reading
# --------------------------------------------------------------------------- #
def read_table(path: Path, required: Sequence[str], hint: str) -> List[Dict[str, str]]:
    path = Path(path)
    if not path.is_file():
        raise TieringError(f"{path.name}: not found; run {hint} for this cohort first")
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = reader.fieldnames or []
        missing = [column for column in required if column not in header]
        if missing:
            raise TieringError(f"{path.name}: missing required column(s): {', '.join(missing)}")
        rows = []
        for line_no, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise TieringError(f"{path.name} line {line_no}: field count does not match the header")
            rows.append({key: value.strip() for key, value in row.items()})
    return rows


# --------------------------------------------------------------------------- #
# Row-level tiering
# --------------------------------------------------------------------------- #
def tier_row(row: Dict[str, str], annotation: Optional[Dict[str, str]]) -> Dict[str, str]:
    """Apply tier_rules to one parsed row (n_samples_with_variant is filled in later)."""
    rtype = row["record_type"]
    if rtype not in tr.RECORD_TYPES:
        raise TieringError(f"unknown record_type {rtype!r} for sample {row['sample_id']}")
    qc_flag, qc_reason = tr.qc_assess(row["t_ref_count"], row["t_alt_count"], rtype)
    out = dict(row)
    out.update(
        {
            "qc_flag": qc_flag,
            "qc_reason": qc_reason,
            "variant_tier": tr.variant_tier(
                row["gene"], row["hgvsp_short"], row["variant_classification"], rtype, qc_flag
            ),
            "vaf_band": tr.vaf_band(row["t_ref_count"], row["t_alt_count"]),
            "pgx_flag": tr.pgx_flag(row["gene"], row["pgx_phenotype"], rtype),
            "n_samples_with_variant": NA,
        }
    )
    for column in ANNOTATION_CARRIED:
        out[column] = annotation[column] if annotation is not None else NA
    return out


def variant_identity(row: Dict[str, str]) -> tuple:
    rtype = row["record_type"]
    if rtype == tr.RECORD_FUSION:
        return (rtype, row["gene"], row["sv_partner_gene"])
    if rtype == tr.RECORD_PGX:
        return (rtype, row["gene"], row["pgx_diplotype"])
    return (rtype, row["gene"], row["chrom"], row["start"], row["end"], row["ref"], row["alt"])


def _group_id(row: Dict[str, str]) -> str:
    return row["patient_id"] if row["patient_id"] != NA else f"ORPHAN:{row['sample_id']}"


def add_sample_counts(rows: List[Dict[str, str]]) -> None:
    samples: Dict[tuple, set] = defaultdict(set)
    for row in rows:
        if row["record_type"] != tr.RECORD_PGX:
            samples[(_group_id(row), variant_identity(row))].add(row["sample_id"])
    for row in rows:
        if row["record_type"] != tr.RECORD_PGX:
            row["n_samples_with_variant"] = str(len(samples[(_group_id(row), variant_identity(row))]))


# --------------------------------------------------------------------------- #
# Patient-level collapse
# --------------------------------------------------------------------------- #
def _float(text: str) -> Optional[float]:
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def variant_label(row: Dict[str, str]) -> str:
    if row["record_type"] == tr.RECORD_FUSION:
        return f"{row['gene']}-{row['sv_partner_gene']} fusion"
    if row["hgvsp_short"] != NA:
        return f"{row['gene']} {row['hgvsp_short']}"
    if row["hgvs_g_hg19"] != NA:
        return f"{row['gene']} {row['hgvs_g_hg19']}"
    return f"{row['gene']} chr{row['chrom']}:{row['start']}"


class Identity(NamedTuple):
    tier: str
    label: str
    any_pass: bool
    nonsynonymous: bool
    pass_samples: int
    max_vaf: Optional[float]
    n_samples: int


def summarize_identities(rows: List[Dict[str, str]]) -> List[Identity]:
    """One Identity per distinct non-PGx variant of a patient."""
    groups: Dict[tuple, List[Dict[str, str]]] = defaultdict(list)
    for row in rows:
        if row["record_type"] != tr.RECORD_PGX:
            groups[variant_identity(row)].append(row)
    identities = []
    for ident in sorted(groups):
        members = groups[ident]
        best = sorted(members, key=lambda r: (-tr.TIER_RANK[r["variant_tier"]], r["hgvsp_short"], r["transcript_id"]))[0]
        passing = [r for r in members if r["qc_flag"] == tr.QC_PASS]
        vafs = [v for v in (_float(r["vaf"]) for r in passing) if v is not None]
        identities.append(
            Identity(
                tier=best["variant_tier"],
                label=variant_label(best),
                any_pass=bool(passing),
                nonsynonymous=any(r["is_nonsynonymous"] == "True" for r in members),
                pass_samples=len({r["sample_id"] for r in passing}),
                max_vaf=max(vafs) if vafs else None,
                n_samples=len({r["sample_id"] for r in members}),
            )
        )
    return identities


def patient_row(clinical: Dict[str, str], rows: List[Dict[str, str]]) -> Tuple[Dict[str, str], List[Identity]]:
    identities = summarize_identities(rows)
    highest = tr.highest_tier(r["variant_tier"] for r in rows)
    top = NA
    if highest != tr.TIER_NONE:
        candidates = [i for i in identities if i.tier == highest]
        candidates.sort(key=lambda i: (-i.pass_samples, -(i.max_vaf if i.max_vaf is not None else -1.0), i.label))
        top = candidates[0].label
    pgx_genes = sorted({r["gene"] for r in rows if r["record_type"] == tr.RECORD_PGX
                        and r["pgx_flag"] == tr.PGX_FLAG_HIGH_RISK})
    out = {
        "patient_id": clinical["patient_id"],
        "os_months": clinical["os_months"],
        "os_event": clinical["os_event"],
        "os_qc": clinical["os_qc"],
        "highest_tier": highest,
        "n_variants_pass": str(sum(1 for i in identities if i.any_pass and i.nonsynonymous)),
        "n_variants_filtered": str(sum(1 for i in identities if not i.any_pass)),
        "top_variant": top,
        "pgx_flag": tr.PGX_FLAG_HIGH_RISK if pgx_genes else tr.PGX_FLAG_NONE,
        "pgx_genes": ";".join(pgx_genes) if pgx_genes else NA,
    }
    return out, identities


# --------------------------------------------------------------------------- #
# Orchestration
# --------------------------------------------------------------------------- #
class TieringResult(NamedTuple):
    variants: List[Dict[str, str]]
    patients: List[Dict[str, str]]
    decisions: List[Tuple[str, str]]
    warnings: List[str]


def _fmt(counter: Counter, order: Optional[Sequence[str]] = None) -> str:
    keys = list(order) if order else sorted(counter)
    return ", ".join(f"{key}={counter.get(key, 0)}" for key in keys)


def _label_counts(label_by_patient: List[Tuple[str, str]], limit: int = _MAX_LABELS_LOGGED) -> str:
    counts = Counter(label for _patient, label in set(label_by_patient))
    if not counts:
        return "none"
    ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    shown = ", ".join(f"{label}={n}" for label, n in ranked[:limit])
    return shown + (f", ... (+{len(ranked) - limit} more)" if len(ranked) > limit else "")


def run_tiering(cohort: str, tables_dir: Path) -> TieringResult:
    if cohort not in COHORTS:
        raise TieringError(f"unknown cohort {cohort!r} (choose from {', '.join(COHORTS)})")
    tables_dir = Path(tables_dir)
    parsed = read_table(tables_dir / f"{cohort}_variants_parsed.tsv", PARSED_COLUMNS, "01_parse_cbioportal.py")
    clinical_rows = read_table(tables_dir / f"{cohort}_clinical_parsed.tsv", CLINICAL_REQUIRED, "01_parse_cbioportal.py")
    for row in parsed:
        if row["cohort"] != cohort:
            raise TieringError(
                f"{cohort}_variants_parsed.tsv contains cohort {row['cohort']!r}: the tables do not belong to {cohort}"
            )

    clinical: Dict[str, Dict[str, str]] = {}
    for row in clinical_rows:
        if row["patient_id"] in clinical:
            raise TieringError(f"{cohort}_clinical_parsed.tsv: duplicate patient_id {row['patient_id']}")
        clinical[row["patient_id"]] = row

    warnings: List[str] = []
    decisions: List[Tuple[str, str]] = []
    prefix = f"03-{cohort}-"

    # ---- annotations (optional)
    annotations: Optional[Dict[str, Dict[str, str]]] = None
    ann_path = tables_dir / f"{cohort}_annotations_hg19.tsv"
    if ann_path.is_file():
        annotations = {}
        for row in read_table(ann_path, ANNOTATION_REQUIRED, "02_annotate_myvariant.py"):
            if row["query_assembly"] != "hg19":
                raise TieringError(f"{ann_path.name}: query_assembly {row['query_assembly']!r} is not hg19")
            if row["hgvs_g_hg19"] in annotations:
                raise TieringError(f"{ann_path.name}: duplicate hgvs_g_hg19 {row['hgvs_g_hg19']}")
            annotations[row["hgvs_g_hg19"]] = row

    # ---- row-level tiering
    tiered: List[Dict[str, str]] = []
    for row in parsed:
        annotation = None
        if annotations is not None and row["record_type"] == tr.RECORD_SNV_INDEL and row["hgvs_g_hg19"] != NA:
            annotation = annotations.get(row["hgvs_g_hg19"])
        tiered.append(tier_row(row, annotation))
    add_sample_counts(tiered)

    # ---- annotation join audit
    queried = {r["hgvs_g_hg19"] for r in parsed
               if r["record_type"] == tr.RECORD_SNV_INDEL and r["is_nonsynonymous"] == "True" and r["hgvs_g_hg19"] != NA}
    if annotations is None:
        message = (f"{ann_path.name} not found: annotation columns are NA "
                   "(run 02_annotate_myvariant.py to populate them)")
        warnings.append(message)
        decisions.append((prefix + "annotation-join", f"{cohort}: {message}; tiering does not use annotations."))
    else:
        all_ids = {r["hgvs_g_hg19"] for r in parsed if r["hgvs_g_hg19"] != NA}
        missing = sorted(queried - set(annotations))
        extra = sorted(set(annotations) - all_ids)
        text = (f"{cohort}: joined {len(annotations)} annotation row(s) on hgvs_g_hg19 to "
                f"{sum(1 for r in tiered if r['mv_found'] != NA)} variant row(s)")
        if missing:
            text += f"; {len(missing)} queryable variant(s) have no annotation row (stale annotation table?), e.g. {missing[0]}"
            warnings.append(f"{len(missing)} queryable variant(s) have no row in {ann_path.name}")
        if extra:
            text += f"; {len(extra)} annotation row(s) match no variant in the parsed table, e.g. {extra[0]}"
            warnings.append(f"{len(extra)} row(s) in {ann_path.name} match no parsed variant")
        decisions.append((prefix + "annotation-join", text + "."))

    # ---- patient collapse
    by_patient: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    orphan_rows = 0
    for row in tiered:
        if row["patient_id"] == NA:
            orphan_rows += 1
        else:
            by_patient[row["patient_id"]].append(row)
    unknown = sorted(set(by_patient) - set(clinical))
    if unknown:
        raise TieringError(
            f"{len(unknown)} patient_id(s) in the variant table are absent from the clinical table "
            f"(stale tables?), e.g. {unknown[0]}"
        )

    patients: List[Dict[str, str]] = []
    tier_labels: Dict[str, List[Tuple[str, str]]] = {"I": [], "II": []}
    carried_by_many = 0
    multi_sample_patients = 0
    for patient_id in sorted(clinical):
        rows = by_patient.get(patient_id, [])
        out, identities = patient_row(clinical[patient_id], rows)
        patients.append(out)
        if len({r["sample_id"] for r in rows}) > 1:
            multi_sample_patients += 1
        carried_by_many += sum(1 for i in identities if i.n_samples > 1)
        for identity in identities:
            if identity.tier in tier_labels:
                tier_labels[identity.tier].append((patient_id, identity.label))

    # ---- audit entries
    somatic = [r for r in tiered if r["record_type"] != tr.RECORD_PGX]
    pgx_rows = [r for r in tiered if r["record_type"] == tr.RECORD_PGX]
    qc_reasons = Counter(r["qc_reason"] for r in somatic if r["qc_flag"] == tr.QC_LOW_CONFIDENCE)
    exon19 = sum(1 for r in somatic if r["variant_tier"] == "I" and tr.is_egfr_exon19_deletion(
        r["gene"], r["variant_classification"], r["hgvsp_short"]))
    low, high = tr.EGFR_EXON19_CODON_RANGE

    decisions.insert(0, (
        prefix + "rules",
        f"{cohort}: rules applied from tier_rules.py: QC LOW_CONFIDENCE_FILTERED when VAF < "
        f"{float(tr.MIN_VAF):g} or depth < {tr.MIN_DEPTH} (both bounds inclusive on the passing side, exact "
        "arithmetic); missing counts are filtered as MISSING_COUNTS (Q6) except fusions without counts, which PASS "
        "(Q3); Tier I is identity-based and not demoted by low VAF (Q2); Tier II allowlist variants need a passing "
        f"call, with the {float(tr.VAF_LOW_BAND_CEILING):g} VAF cut only describing vaf_band (Q1); only Poor "
        "Metabolizer DPYD/UGT1A1 calls raise CHEMO_TOXICITY_HIGH_RISK (Q4); EGFR exon-19 deletion = in-frame "
        f"del/delins starting in codons {low}-{high}, an approximation NOT yet confirmed against Ensembl exon "
        "coordinates (Q9).",
    ))
    decisions.append((
        prefix + "variant-summary",
        f"{cohort}: {len(tiered)} variant row(s) ({_fmt(Counter(r['record_type'] for r in tiered))}); somatic QC: "
        f"{_fmt(Counter(r['qc_flag'] for r in somatic), [tr.QC_PASS, tr.QC_LOW_CONFIDENCE])}"
        f" (filter reasons: {_fmt(qc_reasons) or 'none'}); somatic row tiers: "
        f"{_fmt(Counter(r['variant_tier'] for r in somatic), _TIERS)} (Tier I via EGFR exon-19 rule: {exon19}); "
        f"data_origin: {_fmt(Counter(r['data_origin'] for r in tiered))}; PGx rows: {len(pgx_rows)}, flagged "
        f"CHEMO_TOXICITY_HIGH_RISK: {sum(1 for r in pgx_rows if r['pgx_flag'] == tr.PGX_FLAG_HIGH_RISK)}.",
    ))
    flagged_genes: Counter = Counter()
    for out in patients:
        if out["pgx_genes"] != NA:
            flagged_genes.update(out["pgx_genes"].split(";"))
    decisions.append((
        prefix + "patient-summary",
        f"{cohort}: {len(patients)} patient(s); highest_tier: {_fmt(Counter(p['highest_tier'] for p in patients), _TIERS)}; "
        f"patients with CHEMO_TOXICITY_HIGH_RISK: {sum(1 for p in patients if p['pgx_flag'] == tr.PGX_FLAG_HIGH_RISK)} "
        f"({_fmt(flagged_genes) or 'none'}); patients without variant rows: "
        f"{sum(1 for p in patients if p['patient_id'] not in by_patient)}; patients with LOW_CONFIDENCE_FILTERED-only "
        f"variants: {sum(1 for p in patients if int(p['n_variants_filtered']) > 0 and int(p['n_variants_pass']) == 0)}. "
        f"Tier I variants (patients): {_label_counts(tier_labels['I'])}. "
        f"Tier II variants (patients): {_label_counts(tier_labels['II'])}.",
    ))
    decisions.append((
        prefix + "patient-collapse",
        f"{cohort}: patient-level collapse (Q5): highest_tier is the highest variant_tier across all of a patient's "
        "samples; identical variants across samples/transcripts stay separate rows and are counted once in "
        f"n_variants_pass / n_variants_filtered; {multi_sample_patients} patient(s) have more than one sample with "
        f"variants and {carried_by_many} variant identit(ies) are carried by more than one sample.",
    ))
    if orphan_rows:
        decisions.append((
            prefix + "orphan-rows",
            f"{cohort}: {orphan_rows} variant row(s) with patient_id NA (ORPHAN_SAMPLE) were tiered but excluded from "
            "patient_tiers.",
        ))
    return TieringResult(tiered, patients, decisions, warnings)


# --------------------------------------------------------------------------- #
# Output and audit trail
# --------------------------------------------------------------------------- #
def render_tsv(columns: List[str], rows: List[Dict[str, str]]) -> str:
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(str(row[c]).replace("\r", " ").replace("\n", " ").replace("\t", " ") for c in columns))
    return "\n".join(lines) + "\n"


_DECISIONS_HEADER = (
    "# DECISIONS.md\n\n"
    "Human-in-the-loop audit trail of assumptions (missing values, deduplication, "
    "transcript selection, survival censoring).\n\n"
)


def append_decisions(path: Path, entries: List[Tuple[str, str]]) -> int:
    """Append entries whose exact line is not already present; return the number appended."""
    path = Path(path)
    existing = path.read_text(encoding="utf-8") if path.exists() else ""
    new_lines: List[str] = []
    for key, text in entries:
        line = f"- [{key}] (03_tier_variants.py) {text}\n"
        if line not in existing and line not in new_lines:
            new_lines.append(line)
    if not new_lines:
        return 0
    if not existing:
        existing = _DECISIONS_HEADER
    elif not existing.endswith("\n"):
        existing += "\n"
    path.write_text(existing + "".join(new_lines), encoding="utf-8")
    return len(new_lines)


def _resolve(path_arg: str) -> Path:
    path = Path(path_arg)
    return path if path.is_absolute() else PROJECT_ROOT / path


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="QC-filter, tier and collapse variants to one row per patient.")
    parser.add_argument("--cohort", required=True, choices=COHORTS)
    parser.add_argument("--tables-dir", default="results/tables", help="Directory with input and output tables (project-relative).")
    parser.add_argument("--decisions", default="DECISIONS.md", help="Audit-trail file (project-relative).")
    parser.add_argument("--no-decisions", action="store_true", help="Do not touch DECISIONS.md.")
    args = parser.parse_args(argv)

    tables_dir = _resolve(args.tables_dir)
    try:
        result = run_tiering(args.cohort, tables_dir)
    except TieringError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1

    for warning in result.warnings:
        print(f"WARNING: {warning}", file=sys.stderr)
    variants_path = tables_dir / f"{args.cohort}_variants_tiered.tsv"
    patients_path = tables_dir / f"{args.cohort}_patient_tiers.tsv"
    variants_path.write_bytes(render_tsv(VARIANT_TIERED_COLUMNS, result.variants).encode("utf-8"))
    patients_path.write_bytes(render_tsv(PATIENT_TIER_COLUMNS, result.patients).encode("utf-8"))
    print(f"wrote {variants_path} ({len(result.variants)} rows)")
    print(f"wrote {patients_path} ({len(result.patients)} rows)")
    tiers = Counter(p["highest_tier"] for p in result.patients)
    print("highest_tier: " + ", ".join(f"{t}={tiers.get(t, 0)}" for t in _TIERS))
    if not args.no_decisions:
        appended = append_decisions(_resolve(args.decisions), result.decisions)
        print(f"DECISIONS.md: {appended} new entr{'y' if appended == 1 else 'ies'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
