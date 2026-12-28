#!/usr/bin/env python3
"""Generate the 25-patient synthetic fixture (PLAN.md section 1).

Writes:
    data/toy/toy_mutations.tsv   one row per somatic variant / fusion / PGx record
    data/toy/toy_clinical.tsv    one row per sample (26 samples, 25 patients)

Design rules
------------
* Fully deterministic: a hand-curated table, no RNG, no timestamps, LF endings.
* ``expected_*`` oracle columns are written out as literals here, independent of
  ``tier_rules.py``, so the tests genuinely cross-check the tiering logic.
  Pipeline code must never read ``expected_*`` columns.
* hg19 coordinates are recalled hotspot positions. They are NOT trusted until
  ``--verify-hg19`` has passed: that flag queries MyVariant.info (assembly=hg19),
  checks the returned ``_id`` and ``vcf`` ref/alt against each fixture row, and
  caches every response under data/cache/ so reruns are offline and identical.

Usage
-----
    python scripts/00_make_toy_data.py                    # write the fixture
    python scripts/00_make_toy_data.py --verify-hg19      # verify, then write
    python scripts/00_make_toy_data.py --check            # fail if files differ
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Callable, Dict, List, NamedTuple, Optional

import tier_rules as tr

PROJECT_ROOT = Path(__file__).resolve().parents[1]
NA = "NA"

MUTATION_COLUMNS: List[str] = [
    "Hugo_Symbol",
    "Chromosome",
    "Start_Position",
    "End_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "Variant_Type",
    "Variant_Classification",
    "HGVSp_Short",
    "Transcript_ID",
    "NCBI_Build",
    "Tumor_Sample_Barcode",
    "t_ref_count",
    "t_alt_count",
    "record_type",
    "sv_partner_gene",
    "pgx_diplotype",
    "pgx_phenotype",
    "expected_qc_flag",
    "expected_variant_tier",
    "expected_pgx_flag",
]

CLINICAL_COLUMNS: List[str] = [
    "PATIENT_ID",
    "SAMPLE_ID",
    "SAMPLE_TYPE",
    "ONCOTREE_CODE",
    "SEX",
    "OS_STATUS",
    "OS_MONTHS",
    "GENE_PANEL",
    "expected_highest_tier",
    "expected_pgx_flag",
    "expected_in_km",
]

# --------------------------------------------------------------------------- #
# Curated variant definitions (hg19, 1-based, '-' for the empty allele)
# --------------------------------------------------------------------------- #
# Canonical Ensembl transcripts are informational only (pipeline carries the
# MAF-provided transcript unchanged, decision D3).
TRANSCRIPTS: Dict[str, str] = {
    "EGFR": "ENST00000275493",
    "KRAS": "ENST00000256078",
    "BRAF": "ENST00000288602",
    "TP53": "ENST00000269305",
    "STK11": "ENST00000326873",
}


def _v(gene, chrom, start, end, ref, alt, vtype, vclass, hgvsp):
    return {
        "gene": gene,
        "chrom": chrom,
        "start": start,
        "end": end,
        "ref": ref,
        "alt": alt,
        "vtype": vtype,
        "vclass": vclass,
        "hgvsp": hgvsp,
    }


EGFR_L858R = _v("EGFR", "7", 55259515, 55259515, "T", "G", "SNP", "Missense_Mutation", "p.L858R")
EGFR_EX19DEL = _v(
    "EGFR", "7", 55242465, 55242479, "GGAATTAAGAGAAGC", "-", "DEL", "In_Frame_Del", "p.E746_A750del"
)
EGFR_T790M = _v("EGFR", "7", 55249071, 55249071, "C", "T", "SNP", "Missense_Mutation", "p.T790M")
EGFR_C797S = _v("EGFR", "7", 55249092, 55249092, "G", "C", "SNP", "Missense_Mutation", "p.C797S")
EGFR_Q787Q = _v("EGFR", "7", 55249063, 55249063, "G", "A", "SNP", "Silent", "p.Q787Q")
KRAS_G12C = _v("KRAS", "12", 25398285, 25398285, "C", "A", "SNP", "Missense_Mutation", "p.G12C")
KRAS_G12D = _v("KRAS", "12", 25398284, 25398284, "C", "T", "SNP", "Missense_Mutation", "p.G12D")
BRAF_V600E = _v("BRAF", "7", 140453136, 140453136, "A", "T", "SNP", "Missense_Mutation", "p.V600E")
TP53_R175H = _v("TP53", "17", 7578406, 7578406, "C", "T", "SNP", "Missense_Mutation", "p.R175H")
TP53_R248Q = _v("TP53", "17", 7577538, 7577538, "C", "T", "SNP", "Missense_Mutation", "p.R248Q")
STK11_Q37X = _v("STK11", "19", 1207020, 1207020, "C", "T", "SNP", "Nonsense_Mutation", "p.Q37*")


# --------------------------------------------------------------------------- #
# Row builders
# --------------------------------------------------------------------------- #
def _sample(patient_num: int, index: int = 1) -> str:
    return f"TOY_P{patient_num:03d}_T{index:02d}"


def _blank_mutation() -> Dict[str, str]:
    return {column: NA for column in MUTATION_COLUMNS}


def _somatic(patient_num, variant, depth, alt_count, qc, tier, sample_index=1) -> Dict[str, str]:
    row = _blank_mutation()
    row.update(
        {
            "Hugo_Symbol": variant["gene"],
            "Chromosome": variant["chrom"],
            "Start_Position": str(variant["start"]),
            "End_Position": str(variant["end"]),
            "Reference_Allele": variant["ref"],
            "Tumor_Seq_Allele2": variant["alt"],
            "Variant_Type": variant["vtype"],
            "Variant_Classification": variant["vclass"],
            "HGVSp_Short": variant["hgvsp"],
            "Transcript_ID": TRANSCRIPTS[variant["gene"]],
            "NCBI_Build": tr.GENOME_BUILD,
            "Tumor_Sample_Barcode": _sample(patient_num, sample_index),
            "t_ref_count": str(depth - alt_count),
            "t_alt_count": str(alt_count),
            "record_type": tr.RECORD_SNV_INDEL,
            "expected_qc_flag": qc,
            "expected_variant_tier": tier,
        }
    )
    return row


def _fusion(patient_num, gene, chrom, partner) -> Dict[str, str]:
    row = _blank_mutation()
    row.update(
        {
            "Hugo_Symbol": gene,
            "Chromosome": chrom,
            "Variant_Type": "FUSION",
            "Variant_Classification": "Fusion",
            "NCBI_Build": tr.GENOME_BUILD,
            "Tumor_Sample_Barcode": _sample(patient_num),
            "record_type": tr.RECORD_FUSION,
            "sv_partner_gene": partner,
            "expected_qc_flag": tr.QC_PASS,
            "expected_variant_tier": "I",
        }
    )
    return row


def _pgx(patient_num, gene, diplotype, phenotype, flag) -> Dict[str, str]:
    row = _blank_mutation()
    row.update(
        {
            "Hugo_Symbol": gene,
            "Tumor_Sample_Barcode": _sample(patient_num),
            "record_type": tr.RECORD_PGX,
            "pgx_diplotype": diplotype,
            "pgx_phenotype": phenotype,
            "expected_pgx_flag": flag,
        }
    )
    return row


_CHROM_ORDER = {**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24, "MT": 25}
_RECORD_ORDER = {tr.RECORD_SNV_INDEL: 0, tr.RECORD_FUSION: 1, tr.RECORD_PGX: 2}


def _mutation_sort_key(row: Dict[str, str]):
    start = int(row["Start_Position"]) if row["Start_Position"] != NA else 0
    return (
        row["Tumor_Sample_Barcode"],
        _RECORD_ORDER[row["record_type"]],
        _CHROM_ORDER.get(row["Chromosome"], 99),
        start,
        row["Hugo_Symbol"],
    )


PASS = tr.QC_PASS
LOW = tr.QC_LOW_CONFIDENCE
HIGH_RISK = tr.PGX_FLAG_HIGH_RISK
NO_FLAG = tr.PGX_FLAG_NONE
POOR = tr.PGX_POOR_METABOLIZER


def build_mutation_rows() -> List[Dict[str, str]]:
    """Case matrix from PLAN.md section 1.3 (depth, alt count, expected oracle)."""
    rows: List[Dict[str, str]] = [
        _somatic(1, EGFR_L858R, 1000, 320, PASS, "I"),
        _somatic(2, EGFR_EX19DEL, 1000, 210, PASS, "I"),
        _somatic(3, KRAS_G12C, 1000, 280, PASS, "I"),
        _somatic(4, BRAF_V600E, 1000, 150, PASS, "I"),
        _fusion(5, "ALK", "2", "EML4"),
        _fusion(6, "ROS1", "6", "CD74"),
        # P007: Tier I at low VAF (0.02) is not demoted (Q2).
        _somatic(7, EGFR_L858R, 2000, 40, PASS, "I"),
        # P008: Tier I driver plus Tier II acquired resistance (VAF 0.012).
        _somatic(8, EGFR_L858R, 1000, 300, PASS, "I"),
        _somatic(8, EGFR_T790M, 2500, 30, PASS, "II"),
        _somatic(9, EGFR_C797S, 2500, 20, PASS, "II"),  # VAF 0.008
        _somatic(10, KRAS_G12D, 1000, 30, PASS, "II"),  # VAF 0.03
        _somatic(11, EGFR_T790M, 1000, 49, PASS, "II"),  # VAF 0.049
        _somatic(12, EGFR_T790M, 1000, 50, PASS, "II"),  # VAF exactly 0.05 (Q1)
        _somatic(13, EGFR_L858R, 5000, 20, LOW, "NONE"),  # VAF 0.004 < 0.005
        _somatic(14, KRAS_G12C, 99, 30, LOW, "NONE"),  # depth 99 < 100
        _somatic(15, EGFR_T790M, 200, 1, PASS, "II"),  # VAF exactly 0.005, inclusive
        _somatic(16, KRAS_G12C, 100, 30, PASS, "I"),  # depth exactly 100, inclusive
        _somatic(17, TP53_R175H, 1000, 400, PASS, "III"),
        _somatic(18, STK11_Q37X, 1000, 350, PASS, "III"),
        _somatic(19, EGFR_Q787Q, 1000, 300, PASS, "NONE"),  # synonymous
        # P020: intentionally no mutation rows.
        _somatic(21, EGFR_L858R, 1000, 350, PASS, "I"),
        _pgx(21, "DPYD", "*2A/*2A", POOR, HIGH_RISK),
        _somatic(22, KRAS_G12D, 1000, 20, PASS, "II"),
        _pgx(22, "UGT1A1", "*28/*28", POOR, HIGH_RISK),
        _somatic(23, TP53_R248Q, 1000, 450, PASS, "III"),
        _pgx(23, "DPYD", "*1/*2A", "Intermediate Metabolizer", NO_FLAG),
        _somatic(24, BRAF_V600E, 1000, 180, PASS, "I"),
        _pgx(24, "DPYD", "*1/*1", "Normal Metabolizer", NO_FLAG),
        _pgx(24, "UGT1A1", "*1/*1", "Normal Metabolizer", NO_FLAG),
        # P025: multi-sample patient (primary + metastasis).
        _somatic(25, EGFR_EX19DEL, 1000, 200, PASS, "I", sample_index=1),
        _somatic(25, EGFR_EX19DEL, 1000, 180, PASS, "I", sample_index=2),
        _somatic(25, EGFR_T790M, 1000, 20, PASS, "II", sample_index=2),
    ]
    return sorted(rows, key=_mutation_sort_key)


# (patient number, sex, sample type(s), OS_STATUS, OS_MONTHS, highest tier, pgx flag, in KM)
# OS values are illustrative only; no biological claim is intended.
_PATIENTS = [
    (1, "Female", ("Primary",), "0:LIVING", "38.5", "I", NO_FLAG, True),
    (2, "Female", ("Primary",), "1:DECEASED", "29.1", "I", NO_FLAG, True),
    (3, "Male", ("Metastasis",), "1:DECEASED", "17.4", "I", NO_FLAG, True),
    (4, "Female", ("Primary",), "0:LIVING", "22.0", "I", NO_FLAG, True),
    (5, "Male", ("Primary",), "0:LIVING", "41.3", "I", NO_FLAG, True),
    (6, "Female", ("Metastasis",), "1:DECEASED", "33.8", "I", NO_FLAG, True),
    (7, "Female", ("Primary",), "0:LIVING", "27.6", "I", NO_FLAG, True),
    (8, "Male", ("Primary",), "1:DECEASED", "24.9", "I", NO_FLAG, True),
    (9, "Female", ("Metastasis",), "1:DECEASED", "12.3", "II", NO_FLAG, True),
    (10, "Male", ("Metastasis",), "1:DECEASED", "9.8", "II", NO_FLAG, True),
    (11, "Female", ("Primary",), "0:LIVING", "20.4", "II", NO_FLAG, True),
    (12, "Male", ("Primary",), "1:DECEASED", "14.6", "II", NO_FLAG, True),
    (13, "Female", ("Primary",), "1:DECEASED", "7.5", "NONE", NO_FLAG, True),
    (14, "Male", ("Metastasis",), "1:DECEASED", "10.2", "NONE", NO_FLAG, True),
    (15, "Female", ("Primary",), "0:LIVING", "16.1", "II", NO_FLAG, True),
    (16, "Male", ("Primary",), "0:LIVING", "19.7", "I", NO_FLAG, True),
    (17, "Male", ("Primary",), "1:DECEASED", "11.9", "III", NO_FLAG, True),
    (18, "Female", ("Primary",), "1:DECEASED", "NA", "III", NO_FLAG, False),  # OS_MONTHS missing
    (19, "Male", ("Metastasis",), "0:LIVING", "-1", "NONE", NO_FLAG, False),  # OS_MONTHS invalid
    (20, "Female", ("Primary",), "0:LIVING", "30.2", "NONE", NO_FLAG, True),
    (21, "Male", ("Primary",), "1:DECEASED", "15.2", "I", HIGH_RISK, True),
    (22, "Female", ("Metastasis",), "1:DECEASED", "8.7", "II", HIGH_RISK, True),
    (23, "Male", ("Primary",), "0:LIVING", "25.0", "III", NO_FLAG, True),
    (24, "Female", ("Primary",), "0:LIVING", "0.0", "I", NO_FLAG, True),  # time 0 kept (Q8)
    (25, "Male", ("Primary", "Metastasis"), "1:DECEASED", "31.0", "I", NO_FLAG, True),
]


def build_clinical_rows() -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    for num, sex, sample_types, status, months, tier, pgx, in_km in _PATIENTS:
        for index, sample_type in enumerate(sample_types, start=1):
            rows.append(
                {
                    "PATIENT_ID": f"TOY_P{num:03d}",
                    "SAMPLE_ID": _sample(num, index),
                    "SAMPLE_TYPE": sample_type,
                    "ONCOTREE_CODE": "LUAD",
                    "SEX": sex,
                    "OS_STATUS": status,
                    "OS_MONTHS": months,
                    "GENE_PANEL": "IMPACT468",
                    "expected_highest_tier": tier,
                    "expected_pgx_flag": pgx,
                    "expected_in_km": str(in_km),
                }
            )
    return sorted(rows, key=lambda r: (r["PATIENT_ID"], r["SAMPLE_ID"]))


# --------------------------------------------------------------------------- #
# Rendering / writing
# --------------------------------------------------------------------------- #
def render_tsv(columns: List[str], rows: List[Dict[str, str]]) -> str:
    """Tab-separated text, header row, LF endings, trailing newline."""
    lines = ["\t".join(columns)]
    for row in rows:
        values = []
        for column in columns:
            value = str(row[column])
            if "\t" in value or "\n" in value or "\r" in value:
                raise ValueError(f"Illegal whitespace in {column}={value!r}")
            values.append(value)
        lines.append("\t".join(values))
    return "\n".join(lines) + "\n"


def render_fixture() -> Dict[str, str]:
    return {
        "toy_mutations.tsv": render_tsv(MUTATION_COLUMNS, build_mutation_rows()),
        "toy_clinical.tsv": render_tsv(CLINICAL_COLUMNS, build_clinical_rows()),
    }


def write_fixture(out_dir: Path) -> List[Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for name, text in render_fixture().items():
        path = out_dir / name
        path.write_bytes(text.encode("utf-8"))
        written.append(path)
    return written


def check_fixture(out_dir: Path) -> List[str]:
    """Return a list of problems if on-disk files differ from the generator."""
    problems = []
    for name, text in render_fixture().items():
        path = Path(out_dir) / name
        if not path.exists():
            problems.append(f"missing: {path}")
        elif path.read_bytes() != text.encode("utf-8"):
            problems.append(f"differs from generator: {path}")
    return problems


# --------------------------------------------------------------------------- #
# hg19 verification against MyVariant.info (cached)
# --------------------------------------------------------------------------- #
MYVARIANT_BASE = "https://myvariant.info/v1/variant"
VERIFY_CACHE_NAME = "toy_hg19_verify.json"


class VerifyResult(NamedTuple):
    problems: List[str]
    warnings: List[str]
    n_ids: int
    n_fetched: int


def hgvs_id(row: Dict[str, str]) -> Optional[str]:
    """MyVariant.info hg19 ID for a somatic SNP/DEL row; None for fusion/PGx rows."""
    if row["record_type"] != tr.RECORD_SNV_INDEL:
        return None
    chrom, start, end = row["Chromosome"], int(row["Start_Position"]), int(row["End_Position"])
    ref, alt, vtype = row["Reference_Allele"], row["Tumor_Seq_Allele2"], row["Variant_Type"]
    if vtype == "SNP":
        return f"chr{chrom}:g.{start}{ref}>{alt}"
    if vtype == "DEL":
        return f"chr{chrom}:g.{start}del" if start == end else f"chr{chrom}:g.{start}_{end}del"
    raise ValueError(f"Unsupported Variant_Type for verification: {vtype}")


def fetch_myvariant(hgvs: str, retries: int = 3, timeout: int = 30) -> Optional[dict]:
    """GET one hg19 variant; None if MyVariant.info has no record (HTTP 404)."""
    url = f"{MYVARIANT_BASE}/{urllib.parse.quote(hgvs, safe='')}?assembly=hg19&fields=vcf"
    last_error: Optional[Exception] = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as response:
                payload = json.loads(response.read().decode("utf-8"))
            if isinstance(payload, list):
                payload = payload[0] if payload else None
            return payload
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return None
            last_error = error
        except (urllib.error.URLError, TimeoutError, ValueError) as error:
            last_error = error
        time.sleep(2**attempt)
    raise RuntimeError(f"MyVariant.info request failed for {hgvs}: {last_error}")


def check_hit(row: Dict[str, str], hit: dict) -> List[str]:
    """Compare one MyVariant hit with the fixture row; return mismatch messages."""
    expected_id = hgvs_id(row)
    if hit.get("_id") != expected_id:
        return [f"{expected_id}: ID_MISMATCH (MyVariant returned {hit.get('_id')!r})"]
    vcf = hit.get("vcf") or {}
    if not vcf:
        return [f"{expected_id}: VCF_FIELDS_MISSING in MyVariant response"]
    if row["Variant_Type"] == "SNP":
        if vcf.get("ref") != row["Reference_Allele"] or vcf.get("alt") != row["Tumor_Seq_Allele2"]:
            return [
                f"{expected_id}: REF_MISMATCH (fixture {row['Reference_Allele']}>"
                f"{row['Tumor_Seq_Allele2']}, hg19 {vcf.get('ref')}>{vcf.get('alt')})"
            ]
        return []
    # DEL: VCF representation is anchor base + deleted sequence -> anchor base.
    vcf_ref, vcf_alt = str(vcf.get("ref", "")), str(vcf.get("alt", ""))
    anchor_ok = str(vcf.get("position")) == str(int(row["Start_Position"]) - 1)
    deleted_ok = vcf_ref[1:] == row["Reference_Allele"] and vcf_alt == vcf_ref[:1]
    if not (anchor_ok and deleted_ok):
        return [
            f"{expected_id}: REF_MISMATCH (fixture deleted {row['Reference_Allele']}, "
            f"hg19 VCF pos={vcf.get('position')} ref={vcf_ref} alt={vcf_alt})"
        ]
    return []


def verify_hg19(
    rows: List[Dict[str, str]],
    cache_path: Path,
    allow_unverified: bool = False,
    fetch: Callable[[str], Optional[dict]] = fetch_myvariant,
) -> VerifyResult:
    """Verify every real-coordinate row against MyVariant.info (hg19), with a JSON cache."""
    cache_path = Path(cache_path)
    cache: Dict[str, dict] = {}
    if cache_path.exists():
        cache = json.loads(cache_path.read_text(encoding="utf-8"))

    ids_to_rows: Dict[str, Dict[str, str]] = {}
    for row in rows:
        identifier = hgvs_id(row)
        if identifier is not None:
            ids_to_rows.setdefault(identifier, row)

    problems: List[str] = []
    warnings: List[str] = []
    n_fetched = 0
    for identifier in sorted(ids_to_rows):
        key = f"hg19|{identifier}"
        if key not in cache:
            hit = fetch(identifier)
            n_fetched += 1
            cache[key] = {"notfound": True} if hit is None else {"notfound": False, "hit": hit}
        entry = cache[key]
        if entry.get("notfound"):
            message = f"{identifier}: NOT_FOUND in MyVariant.info hg19, ref allele unverified"
            (warnings if allow_unverified else problems).append(message)
            continue
        problems.extend(check_hit(ids_to_rows[identifier], entry["hit"]))

    if n_fetched:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(
            json.dumps(cache, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
    return VerifyResult(problems, warnings, len(ids_to_rows), n_fetched)


# --------------------------------------------------------------------------- #
# DECISIONS.md audit trail (idempotent by entry id)
# --------------------------------------------------------------------------- #
_DECISIONS_HEADER = (
    "# DECISIONS.md\n\n"
    "Human-in-the-loop audit trail of assumptions (missing values, deduplication, "
    "transcript selection, survival censoring).\n\n"
)

FIXTURE_DECISIONS: Dict[str, str] = {
    "00-1": "Toy fixture is a hand-curated table (no RNG). expected_* oracle columns are literals in "
    "00_make_toy_data.py, independent of tier_rules.py, and are consumed only by pytest.",
    "00-2": "Toy Transcript_ID values are recalled canonical Ensembl IDs, informational only; the parser "
    "carries MAF transcripts unchanged (D3).",
    "00-3": "Toy hg19 coordinates are recalled hotspot positions (STK11 p.Q37* is the least certain). "
    "They count as verified only after `00_make_toy_data.py --verify-hg19` passes.",
    "00-4": "Toy survival edge cases: P018 OS_MONTHS=NA and P019 OS_MONTHS=-1 are excluded from KM; "
    "P024 OS_MONTHS=0.0 is kept (Q8). Expected KM population n=23 (I=12, II=6, III/None=5).",
    "00-5": "Toy boundary cases encode Q1 (T790M at VAF 0.05 is Tier II), Q2 (low-VAF Tier I stays I), "
    "Q3 (fusions without counts PASS) and Q4 (intermediate metabolizer is not flagged).",
}


def append_decisions(path: Path, entries: Dict[str, str]) -> int:
    """Append entries whose '[id]' marker is not yet present; return number appended."""
    path = Path(path)
    existing = path.read_text(encoding="utf-8") if path.exists() else ""
    new_lines = [
        f"- [{key}] (00_make_toy_data.py) {text}\n"
        for key, text in sorted(entries.items())
        if f"[{key}]" not in existing
    ]
    if not new_lines:
        return 0
    if not existing:
        existing = _DECISIONS_HEADER
    elif not existing.endswith("\n"):
        existing += "\n"
    path.write_text(existing + "".join(new_lines), encoding="utf-8")
    return len(new_lines)


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _resolve(path_arg: str) -> Path:
    path = Path(path_arg)
    return path if path.is_absolute() else PROJECT_ROOT / path


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Generate the 25-patient toy fixture.")
    parser.add_argument("--out-dir", default="data/toy", help="Output directory (project-relative).")
    parser.add_argument("--cache-dir", default="data/cache", help="API cache directory (project-relative).")
    parser.add_argument("--decisions", default="DECISIONS.md", help="Audit-trail file (project-relative).")
    parser.add_argument("--no-decisions", action="store_true", help="Do not touch DECISIONS.md.")
    parser.add_argument("--verify-hg19", action="store_true", help="Verify coordinates via MyVariant.info.")
    parser.add_argument(
        "--allow-unverified",
        action="store_true",
        help="With --verify-hg19, downgrade 'not found in MyVariant.info' from error to warning.",
    )
    parser.add_argument("--check", action="store_true", help="Exit 1 if on-disk files differ from the generator.")
    args = parser.parse_args(argv)

    out_dir = _resolve(args.out_dir)

    if args.check:
        problems = check_fixture(out_dir)
        for problem in problems:
            print(f"CHECK FAILED: {problem}", file=sys.stderr)
        if not problems:
            print("Fixture files match the generator byte-for-byte.")
        return 1 if problems else 0

    decisions = dict(FIXTURE_DECISIONS)
    if args.verify_hg19:
        cache_path = _resolve(args.cache_dir) / VERIFY_CACHE_NAME
        result = verify_hg19(
            build_mutation_rows(), cache_path,
            allow_unverified=args.allow_unverified, fetch=fetch_myvariant,
        )
        for warning in result.warnings:
            print(f"WARNING: {warning}", file=sys.stderr)
        if result.problems:
            for problem in result.problems:
                print(f"hg19 VERIFICATION FAILED: {problem}", file=sys.stderr)
            print("Fixture not written.", file=sys.stderr)
            return 2
        print(f"hg19 verification passed for {result.n_ids} unique variant IDs ({result.n_fetched} fetched).")
        if not result.warnings:
            decisions["00-6"] = (
                f"hg19 verification via MyVariant.info passed for {result.n_ids} unique toy variant IDs "
                "(ref/alt and _id match)."
            )

    paths = write_fixture(out_dir)
    for path in paths:
        print(f"wrote {path}")
    if not args.no_decisions:
        appended = append_decisions(_resolve(args.decisions), decisions)
        print(f"DECISIONS.md: {appended} new entr{'y' if appended == 1 else 'ies'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
