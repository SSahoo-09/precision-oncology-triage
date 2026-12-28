#!/usr/bin/env python3
"""Parse a cBioPortal study (or the toy fixture) into canonical tables.

Outputs (PLAN.md sections 2.3 and 2.4):
    results/tables/{cohort}_variants_parsed.tsv   one row per variant / fusion / PGx record
    results/tables/{cohort}_clinical_parsed.tsv   one row per patient

The parser normalizes and validates only. It does NOT apply the QC filter,
assign tiers, collapse multi-sample patients, or re-select transcripts.

Input layouts
-------------
cohort ``toy``
    <input-dir>/toy_mutations.tsv and <input-dir>/toy_clinical.tsv
    (clinical is one row per sample with patient columns repeated). The
    ``expected_*`` oracle columns are never read.
cohort ``luad_mskimpact_2021`` and ``hybrid`` (cBioPortal file names)
    <input-dir>/data_mutations.txt          required
    <input-dir>/data_clinical_patient.txt   required (PATIENT_ID, OS_STATUS, OS_MONTHS)
    <input-dir>/data_clinical_sample.txt    required (PATIENT_ID, SAMPLE_ID)
    <input-dir>/data_sv.txt                 optional (fusions)
    The mutation file may also carry the optional extension columns
    ``record_type``, ``data_origin``, ``sv_partner_gene``, ``pgx_diplotype``
    and ``pgx_phenotype``; this is how the hybrid cohort (scripts/05_...) will
    deliver synthetic spike-ins and germline PGx rows.

Reading rules
-------------
* Leading ``#`` lines are skipped; the header is the first non-``#`` line.
  A ``#`` line after the header is a hard error.
* A missing required column is a hard error naming the file and column.
* Any ``NCBI_Build`` other than GRCh37/hg19 is a hard error (no liftover in v1).
* ``chr`` prefixes are stripped; ``chrM``/``M`` becomes ``MT``.

Conventions
-----------
* ``sample_types`` in the clinical table holds one value per sample (sorted,
  ``NA`` for a missing type), so its length equals ``n_samples``.
* Floats are written with Python ``repr`` (shortest round-trip form).
* ``vaf`` is informational. QC uses the integer counts in ``tier_rules``.
* Fusions: only SV rows naming two distinct genes become SOMATIC_FUSION rows.
  ``gene`` is the ALK/ROS1 side when exactly one side is ALK/ROS1, otherwise
  Site1/Gene1; ``sv_partner_gene`` is the other side. Downstream rules for
  non-ALK/ROS1 fusions must treat the pair as unordered.
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, Iterator, List, NamedTuple, Optional, Tuple

import tier_rules as tr

PROJECT_ROOT = Path(__file__).resolve().parents[1]
NA = "NA"
COHORTS = ("toy", "luad_mskimpact_2021", "hybrid")
ORIGINS = ("REAL", "SYNTHETIC")
DEFAULT_ORIGIN = {"toy": "SYNTHETIC", "luad_mskimpact_2021": "REAL", "hybrid": "REAL"}

VARIANT_COLUMNS: List[str] = [
    "cohort",
    "data_origin",
    "patient_id",
    "sample_id",
    "record_type",
    "gene",
    "chrom",
    "start",
    "end",
    "ref",
    "alt",
    "variant_type",
    "variant_classification",
    "hgvsp_short",
    "transcript_id",
    "ncbi_build",
    "t_ref_count",
    "t_alt_count",
    "t_depth",
    "vaf",
    "is_nonsynonymous",
    "hgvs_g_hg19",
    "pgx_diplotype",
    "pgx_phenotype",
    "sv_partner_gene",
]

CLINICAL_COLUMNS: List[str] = [
    "patient_id",
    "n_samples",
    "sample_ids",
    "sample_types",
    "os_months",
    "os_status_raw",
    "os_event",
    "os_qc",
    "sex",
]

MAF_REQUIRED = (
    "Hugo_Symbol",
    "Chromosome",
    "Start_Position",
    "End_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "Variant_Classification",
    "Variant_Type",
    "NCBI_Build",
    "Tumor_Sample_Barcode",
    "t_ref_count",
    "t_alt_count",
)
# Protein_position is listed in PLAN.md 2.2 but is not an output field in 2.3,
# so it is not read.
MAF_OPTIONAL = ("HGVSp_Short", "Transcript_ID")
PATIENT_REQUIRED = ("PATIENT_ID", "OS_STATUS", "OS_MONTHS")
PATIENT_OPTIONAL = ("SEX",)
SAMPLE_REQUIRED = ("PATIENT_ID", "SAMPLE_ID")
SAMPLE_OPTIONAL = ("SAMPLE_TYPE",)
TOY_CLINICAL_REQUIRED = ("PATIENT_ID", "SAMPLE_ID", "OS_STATUS", "OS_MONTHS")
TOY_CLINICAL_OPTIONAL = ("SAMPLE_TYPE", "SEX")

SV_SAMPLE_COLUMNS = ("Sample_Id", "Sample_ID", "Tumor_Sample_Barcode")
# (gene1, gene2, chrom1, chrom2, transcript1, transcript2)
SV_LAYOUTS = (
    (
        "Site1_Hugo_Symbol",
        "Site2_Hugo_Symbol",
        "Site1_Chromosome",
        "Site2_Chromosome",
        "Site1_Ensembl_Transcript_Id",
        "Site2_Ensembl_Transcript_Id",
    ),
    ("Gene1", "Gene2", None, None, None, None),
)

_CHROM_ORDER = {**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24, "MT": 25}
_VALID_CHROMS = frozenset(_CHROM_ORDER)
_RECORD_ORDER = {tr.RECORD_SNV_INDEL: 0, tr.RECORD_FUSION: 1, tr.RECORD_PGX: 2}
_BASES = frozenset("ACGT")
_MULTI_BASE_TYPES = frozenset({"DNP", "TNP", "ONP"})


class ParserError(Exception):
    """Fatal input problem (bad build, missing column, malformed row, ...)."""


# --------------------------------------------------------------------------- #
# Table reader
# --------------------------------------------------------------------------- #
class Table:
    """Header plus a lazy row iterator over a tab-separated cBioPortal file."""

    def __init__(self, name: str, header: List[str], handle, header_line_no: int):
        self.name = name
        self.header = header
        self._handle = handle
        self._line_no = header_line_no
        self.short_rows_padded = 0

    def rows(self) -> Iterator[Tuple[int, Dict[str, str]]]:
        width = len(self.header)
        for raw in self._handle:
            self._line_no += 1
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                raise ParserError(
                    f"{self.name} line {self._line_no}: '#' comment line after the header row"
                )
            fields = line.split("\t")
            if len(fields) > width:
                raise ParserError(
                    f"{self.name} line {self._line_no}: {len(fields)} fields but the header has {width}"
                )
            if len(fields) < width:
                fields.extend([""] * (width - len(fields)))
                self.short_rows_padded += 1
            yield self._line_no, dict(zip(self.header, fields))


@contextmanager
def open_table(path: Path, required: Tuple[str, ...] = ()) -> Iterator[Table]:
    """Open a table, skipping leading '#' lines; hard-fail on missing required columns."""
    path = Path(path)
    if not path.is_file():
        raise ParserError(f"{path.name}: file not found ({path})")
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        header: Optional[List[str]] = None
        line_no = 0
        for raw in handle:
            line_no += 1
            line = raw.rstrip("\r\n")
            if line.startswith("#") or not line.strip():
                continue
            header = [column.strip() for column in line.split("\t")]
            break
        if header is None:
            raise ParserError(f"{path.name}: no header row found (file is empty or only '#' lines)")
        duplicated = sorted(c for c, n in Counter(header).items() if n > 1)
        if duplicated:
            raise ParserError(f"{path.name}: duplicated header column(s): {', '.join(duplicated)}")
        missing = [column for column in required if column not in header]
        if missing:
            raise ParserError(f"{path.name}: missing required column(s): {', '.join(missing)}")
        yield Table(path.name, header, handle, line_no)


def cell(row: Dict[str, str], column: str) -> str:
    return row.get(column, "").strip()


def clean(value: str) -> str:
    """Stripped value, or 'NA' for any missing-value token."""
    return NA if tr.is_missing(value) else value.strip()


# --------------------------------------------------------------------------- #
# Normalizers
# --------------------------------------------------------------------------- #
def normalize_chrom(value: str) -> str:
    """Strip 'chr', upper-case, map M -> MT; ValueError if not 1-22/X/Y/MT."""
    text = str(value).strip()
    if text.lower().startswith("chr"):
        text = text[3:]
    text = text.upper()
    if text == "M":
        text = "MT"
    if text not in _VALID_CHROMS:
        raise ValueError(f"unrecognized chromosome {value!r}")
    return text


def build_hgvs_g_hg19(
    chrom: str, start: int, end: int, ref: str, alt: str, variant_type: str
) -> Optional[str]:
    """MyVariant.info-style hg19 genomic HGVS (PLAN.md 2.5); None if not constructible."""
    ref, alt, vtype = ref.upper(), alt.upper(), variant_type.upper()
    if vtype == "SNP":
        if len(ref) == len(alt) == 1 and ref in _BASES and alt in _BASES and ref != alt:
            return f"chr{chrom}:g.{start}{ref}>{alt}"
        return None
    if vtype == "DEL":
        if alt == "-" and ref and set(ref) <= _BASES and len(ref) == end - start + 1:
            return f"chr{chrom}:g.{start}del" if start == end else f"chr{chrom}:g.{start}_{end}del"
        return None
    if vtype == "INS":
        if ref == "-" and alt and set(alt) <= _BASES:
            return f"chr{chrom}:g.{start}_{start + 1}ins{alt}"
        return None
    if vtype in _MULTI_BASE_TYPES:
        if (
            len(ref) == len(alt) == end - start + 1
            and len(ref) >= 2
            and set(ref) <= _BASES
            and set(alt) <= _BASES
        ):
            return f"chr{chrom}:g.{start}_{end}delins{alt}"
        return None
    return None


def interpret_survival(status_raw: str, months_raw: str) -> Tuple[str, str, str]:
    """Return (os_months, os_event, os_qc) as output strings.

    os_qc precedence: MISSING_STATUS > MISSING_MONTHS > NEGATIVE_MONTHS >
    ZERO_MONTHS > OK. os_months is NA when missing, non-numeric, or negative.
    """
    status = None if tr.is_missing(status_raw) else status_raw.strip().upper()
    event = {"0:LIVING": 0, "LIVING": 0, "1:DECEASED": 1, "DECEASED": 1}.get(status) if status is not None else None

    months: Optional[float] = None
    if not tr.is_missing(months_raw):
        try:
            parsed = float(months_raw)
        except ValueError:
            parsed = float("nan")
        if math.isfinite(parsed):
            months = parsed

    months_out = NA
    if months is not None and months >= 0:
        months_out = repr(months + 0.0)  # + 0.0 turns -0.0 into 0.0

    if event is None:
        qc = "MISSING_STATUS"
    elif months is None:
        qc = "MISSING_MONTHS"
    elif months < 0:
        qc = "NEGATIVE_MONTHS"
    elif months == 0:
        qc = "ZERO_MONTHS"
    else:
        qc = "OK"
    return months_out, (NA if event is None else str(event)), qc


# --------------------------------------------------------------------------- #
# Decisions log
# --------------------------------------------------------------------------- #
_DECISIONS_HEADER = (
    "# DECISIONS.md\n\n"
    "Human-in-the-loop audit trail of assumptions (missing values, deduplication, "
    "transcript selection, survival censoring).\n\n"
)


class DecisionLog:
    def __init__(self, cohort: str):
        self.cohort = cohort
        self.entries: List[Tuple[str, str]] = []

    def add(self, topic: str, text: str) -> None:
        self.entries.append((f"01-{self.cohort}-{topic}", f"{self.cohort}: {text}"))


def append_decisions(path: Path, entries: List[Tuple[str, str]]) -> int:
    """Append entries whose exact line is not already present; return the number appended."""
    path = Path(path)
    existing = path.read_text(encoding="utf-8") if path.exists() else ""
    new_lines = []
    for key, text in entries:
        line = f"- [{key}] (01_parse_cbioportal.py) {text}\n"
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


def _fmt_counter(counter: Counter) -> str:
    return ", ".join(f"{key}={value}" for key, value in sorted(counter.items()))


# --------------------------------------------------------------------------- #
# Parse context
# --------------------------------------------------------------------------- #
class ParseResult(NamedTuple):
    variants: List[Dict[str, str]]
    clinical: List[Dict[str, str]]
    decisions: List[Tuple[str, str]]
    stats: Counter


class Ctx:
    def __init__(self, cohort: str):
        self.cohort = cohort
        self.log = DecisionLog(cohort)
        self.stats: Counter = Counter()
        self.build_counts: Counter = Counter()
        self.hgvs_missing_types: Counter = Counter()
        self.sample_to_patient: Dict[str, str] = {}
        self.orphan_samples: set = set()
        self.variants: List[Dict[str, str]] = []
        self._exact: set = set()
        self._keys: set = set()

    def check_build(self, raw: str, where: str) -> str:
        try:
            build = tr.normalize_build(raw)
        except ValueError as error:
            raise ParserError(f"{where}: {error}") from None
        self.build_counts[str(raw).strip()] += 1
        return build

    def add_variant(self, rtype: str, key: tuple, record: Dict[str, str]) -> bool:
        """Add a record unless it duplicates an earlier one (first occurrence wins)."""
        values = tuple(record[column] for column in VARIANT_COLUMNS)
        if values in self._exact:
            self.stats[f"dup_exact:{rtype}"] += 1
            return False
        full_key = (rtype, key)
        if full_key in self._keys:
            self.stats[f"dup_conflict:{rtype}"] += 1
            return False
        self._exact.add(values)
        self._keys.add(full_key)
        self.variants.append(record)
        return True

    def map_patient(self, sample_id: str) -> str:
        patient = self.sample_to_patient.get(sample_id)
        if patient is None:
            self.stats["orphan_rows"] += 1
            self.orphan_samples.add(sample_id)
            return NA
        return patient


def _log_header(ctx: Ctx, table: Table, optional: Tuple[str, ...]) -> None:
    absent = [column for column in optional if column not in table.header]
    if absent:
        ctx.log.add(
            f"{table.name}-optional-columns",
            f"{table.name} lacks optional column(s) {', '.join(absent)}; the matching output fields are NA.",
        )


# --------------------------------------------------------------------------- #
# Clinical
# --------------------------------------------------------------------------- #
Record = Tuple[str, Dict[str, str]]  # (where, cleaned values)


def _read_sample_row(table: Table, line_no: int, row: Dict[str, str]) -> Record:
    where = f"{table.name} line {line_no}"
    return where, {
        "PATIENT_ID": clean(cell(row, "PATIENT_ID")),
        "SAMPLE_ID": clean(cell(row, "SAMPLE_ID")),
        "SAMPLE_TYPE": clean(cell(row, "SAMPLE_TYPE")),
    }


def _read_patient_row(table: Table, line_no: int, row: Dict[str, str]) -> Record:
    where = f"{table.name} line {line_no}"
    return where, {
        "PATIENT_ID": clean(cell(row, "PATIENT_ID")),
        "OS_STATUS": clean(cell(row, "OS_STATUS")),
        "OS_MONTHS": clean(cell(row, "OS_MONTHS")),
        "SEX": clean(cell(row, "SEX")),
    }


def load_toy_clinical(ctx: Ctx, input_dir: Path) -> Tuple[List[Record], List[Record]]:
    samples: List[Record] = []
    patients: List[Record] = []
    with open_table(input_dir / "toy_clinical.tsv", TOY_CLINICAL_REQUIRED) as table:
        _log_header(ctx, table, TOY_CLINICAL_OPTIONAL)
        for line_no, row in table.rows():
            samples.append(_read_sample_row(table, line_no, row))
            patients.append(_read_patient_row(table, line_no, row))
        ctx.stats["short_rows"] += table.short_rows_padded
    return samples, patients


def load_cbioportal_clinical(ctx: Ctx, input_dir: Path) -> Tuple[List[Record], List[Record]]:
    patients: List[Record] = []
    samples: List[Record] = []
    with open_table(input_dir / "data_clinical_patient.txt", PATIENT_REQUIRED) as table:
        _log_header(ctx, table, PATIENT_OPTIONAL)
        for line_no, row in table.rows():
            patients.append(_read_patient_row(table, line_no, row))
        ctx.stats["short_rows"] += table.short_rows_padded
    with open_table(input_dir / "data_clinical_sample.txt", SAMPLE_REQUIRED) as table:
        _log_header(ctx, table, SAMPLE_OPTIONAL)
        for line_no, row in table.rows():
            samples.append(_read_sample_row(table, line_no, row))
        ctx.stats["short_rows"] += table.short_rows_padded
    return samples, patients


def build_clinical(
    ctx: Ctx, sample_records: List[Record], patient_records: List[Record]
) -> Tuple[List[Dict[str, str]], Dict[str, str]]:
    """Merge sample and patient records into one row per patient."""
    sample_info: Dict[str, Tuple[str, str]] = {}
    for where, rec in sample_records:
        patient_id, sample_id, sample_type = rec["PATIENT_ID"], rec["SAMPLE_ID"], rec["SAMPLE_TYPE"]
        if patient_id == NA or sample_id == NA:
            raise ParserError(f"{where}: PATIENT_ID and SAMPLE_ID must both be present")
        previous = sample_info.get(sample_id)
        if previous is None:
            sample_info[sample_id] = (patient_id, sample_type)
        elif previous != (patient_id, sample_type):
            raise ParserError(
                f"{where}: SAMPLE_ID {sample_id} repeated with conflicting PATIENT_ID/SAMPLE_TYPE "
                f"({previous} vs {(patient_id, sample_type)})"
            )

    patient_info: Dict[str, Tuple[str, str, str]] = {}
    for where, rec in patient_records:
        patient_id = rec["PATIENT_ID"]
        if patient_id == NA:
            raise ParserError(f"{where}: PATIENT_ID is missing")
        values = (rec["OS_STATUS"], rec["OS_MONTHS"], rec["SEX"])
        previous_values = patient_info.get(patient_id)
        if previous_values is None:
            patient_info[patient_id] = values
        elif previous_values != values:
            raise ParserError(
                f"{where}: PATIENT_ID {patient_id} repeated with conflicting OS_STATUS/OS_MONTHS/SEX "
                f"({previous_values} vs {values})"
            )

    samples_by_patient: Dict[str, List[Tuple[str, str]]] = {}
    for sample_id, (patient_id, sample_type) in sample_info.items():
        samples_by_patient.setdefault(patient_id, []).append((sample_id, sample_type))

    all_patients = sorted(set(patient_info) | set(samples_by_patient))
    rows: List[Dict[str, str]] = []
    qc_counts: Counter = Counter()
    no_clinical = 0
    no_samples = 0
    multi_sample = 0
    for patient_id in all_patients:
        status_raw, months_raw, sex = patient_info.get(patient_id, (NA, NA, NA))
        if patient_id not in patient_info:
            no_clinical += 1
        months_out, event_out, qc = interpret_survival(status_raw, months_raw)
        qc_counts[qc] += 1
        samples = samples_by_patient.get(patient_id, [])
        if not samples:
            no_samples += 1
        if len(samples) > 1:
            multi_sample += 1
        rows.append(
            {
                "patient_id": patient_id,
                "n_samples": str(len(samples)),
                "sample_ids": ";".join(sorted(s for s, _ in samples)) if samples else NA,
                "sample_types": ";".join(sorted(t for _, t in samples)) if samples else NA,
                "os_months": months_out,
                "os_status_raw": status_raw,
                "os_event": event_out,
                "os_qc": qc,
                "sex": sex,
            }
        )

    for qc, count in qc_counts.items():
        ctx.stats[f"os_qc:{qc}"] = count
    ctx.stats["patients"] = len(rows)
    ctx.log.add(
        "survival",
        "OS_STATUS 0:LIVING -> censored (os_event 0), 1:DECEASED -> event (1), anything else -> NA with "
        "os_qc; os_months is NA when missing, non-numeric or negative; ZERO_MONTHS rows are kept. "
        f"os_qc precedence MISSING_STATUS > MISSING_MONTHS > NEGATIVE_MONTHS > ZERO_MONTHS. "
        f"Counts: {_fmt_counter(qc_counts)}.",
    )
    if no_clinical:
        ctx.log.add(
            "patients-without-os-record",
            f"{no_clinical} patient(s) appear in the sample table but not in the patient table; "
            "OS fields are NA and os_qc is MISSING_STATUS.",
        )
    if no_samples:
        ctx.log.add(
            "patients-without-samples",
            f"{no_samples} patient(s) in the patient table have no sample row (n_samples=0).",
        )
    if multi_sample:
        ctx.log.add(
            "multi-sample-patients",
            f"{multi_sample} patient(s) have more than one sample; samples are not collapsed here "
            "(patient-level collapse happens in 03).",
        )
    return rows, {sample: info[0] for sample, info in sample_info.items()}


# --------------------------------------------------------------------------- #
# Variants
# --------------------------------------------------------------------------- #
def _blank_variant(ctx: Ctx, origin: str, patient_id: str, sample_id: str, rtype: str) -> Dict[str, str]:
    record = {column: NA for column in VARIANT_COLUMNS}
    record.update(
        {
            "cohort": ctx.cohort,
            "data_origin": origin,
            "patient_id": patient_id,
            "sample_id": sample_id,
            "record_type": rtype,
        }
    )
    return record


def _origin(ctx: Ctx, where: str, row: Dict[str, str], rtype: str) -> str:
    raw = cell(row, "data_origin")
    if rtype == tr.RECORD_PGX:
        if raw.upper() == "REAL":
            ctx.stats["pgx_origin_overridden"] += 1
        return "SYNTHETIC"
    if tr.is_missing(raw):
        return DEFAULT_ORIGIN[ctx.cohort]
    value = raw.upper()
    if value not in ORIGINS:
        raise ParserError(f"{where}: data_origin must be REAL or SYNTHETIC, got {raw!r}")
    return value


def _parse_position(raw: str, label: str, where: str) -> int:
    number = tr.to_int(raw)
    if number is None or number < 1:
        raise ParserError(f"{where}: invalid {label} {raw!r}")
    return number


def _chrom(raw: str, where: str) -> str:
    try:
        return normalize_chrom(raw)
    except ValueError as error:
        raise ParserError(f"{where}: {error}") from None


def _count_fields(ctx: Ctx, ref_raw: str, alt_raw: str) -> Tuple[str, str, str, str]:
    """(t_ref_count, t_alt_count, t_depth, vaf) as output strings."""
    ref_n, alt_n = tr.to_int(ref_raw), tr.to_int(alt_raw)
    if (ref_n is not None and ref_n < 0) or (alt_n is not None and alt_n < 0):
        ctx.stats["negative_counts"] += 1
        ref_n = None if ref_n is not None and ref_n < 0 else ref_n
        alt_n = None if alt_n is not None and alt_n < 0 else alt_n
    ref_out = NA if ref_n is None else str(ref_n)
    alt_out = NA if alt_n is None else str(alt_n)
    depth = tr.compute_depth(ref_n, alt_n)
    vaf = tr.compute_vaf(ref_n, alt_n)
    return ref_out, alt_out, NA if depth is None else str(depth), NA if vaf is None else repr(vaf)


def _snv_record(ctx: Ctx, where: str, row: Dict[str, str], origin: str, patient_id: str, sample_id: str):
    build = ctx.check_build(cell(row, "NCBI_Build"), where)
    chrom = _chrom(cell(row, "Chromosome"), where)
    start = _parse_position(cell(row, "Start_Position"), "Start_Position", where)
    end = _parse_position(cell(row, "End_Position"), "End_Position", where)
    ref = cell(row, "Reference_Allele").upper()
    alt = cell(row, "Tumor_Seq_Allele2").upper()
    if tr.is_missing(ref) or tr.is_missing(alt):
        raise ParserError(f"{where}: Reference_Allele and Tumor_Seq_Allele2 must both be present")
    vtype = clean(cell(row, "Variant_Type"))
    vclass = clean(cell(row, "Variant_Classification"))

    record = _blank_variant(ctx, origin, patient_id, sample_id, tr.RECORD_SNV_INDEL)
    t_ref, t_alt, depth, vaf = _count_fields(ctx, cell(row, "t_ref_count"), cell(row, "t_alt_count"))
    hgvs = build_hgvs_g_hg19(chrom, start, end, ref, alt, "" if vtype == NA else vtype)
    if hgvs is None:
        ctx.stats["hgvs_unavailable"] += 1
        ctx.hgvs_missing_types[vtype] += 1
    if t_ref == NA or t_alt == NA:
        ctx.stats["snv_missing_counts"] += 1
    record.update(
        {
            "gene": clean(cell(row, "Hugo_Symbol")),
            "chrom": chrom,
            "start": str(start),
            "end": str(end),
            "ref": ref,
            "alt": alt,
            "variant_type": vtype,
            "variant_classification": vclass,
            "hgvsp_short": clean(cell(row, "HGVSp_Short")),
            "transcript_id": clean(cell(row, "Transcript_ID")),
            "ncbi_build": build,
            "t_ref_count": t_ref,
            "t_alt_count": t_alt,
            "t_depth": depth,
            "vaf": vaf,
            "is_nonsynonymous": str(tr.is_nonsynonymous(vclass, tr.RECORD_SNV_INDEL)),
            "hgvs_g_hg19": hgvs if hgvs is not None else NA,
        }
    )
    key = (sample_id, chrom, start, ref, alt, record["transcript_id"])
    return record, key


def _fusion_record_from_maf(
    ctx: Ctx, where: str, row: Dict[str, str], origin: str, patient_id: str, sample_id: str
) -> Dict[str, str]:
    gene = clean(cell(row, "Hugo_Symbol"))
    partner = clean(cell(row, "sv_partner_gene"))
    if gene == NA or partner == NA:
        raise ParserError(f"{where}: SOMATIC_FUSION rows need Hugo_Symbol and sv_partner_gene")
    record = _blank_variant(ctx, origin, patient_id, sample_id, tr.RECORD_FUSION)
    build_raw = cell(row, "NCBI_Build")
    build = ctx.check_build(build_raw, where) if not tr.is_missing(build_raw) else NA
    chrom_raw = cell(row, "Chromosome")
    start_raw, end_raw = cell(row, "Start_Position"), cell(row, "End_Position")
    t_ref, t_alt, depth, vaf = _count_fields(ctx, cell(row, "t_ref_count"), cell(row, "t_alt_count"))
    record.update(
        {
            "gene": gene,
            "chrom": NA if tr.is_missing(chrom_raw) else _chrom(chrom_raw, where),
            "start": NA if tr.is_missing(start_raw) else str(_parse_position(start_raw, "Start_Position", where)),
            "end": NA if tr.is_missing(end_raw) else str(_parse_position(end_raw, "End_Position", where)),
            "ref": clean(cell(row, "Reference_Allele")).upper() if not tr.is_missing(cell(row, "Reference_Allele")) else NA,
            "alt": clean(cell(row, "Tumor_Seq_Allele2")).upper() if not tr.is_missing(cell(row, "Tumor_Seq_Allele2")) else NA,
            "variant_type": clean(cell(row, "Variant_Type")) if not tr.is_missing(cell(row, "Variant_Type")) else "FUSION",
            "variant_classification": "Fusion",
            "transcript_id": clean(cell(row, "Transcript_ID")),
            "ncbi_build": build,
            "t_ref_count": t_ref,
            "t_alt_count": t_alt,
            "t_depth": depth,
            "vaf": vaf,
            "is_nonsynonymous": str(True),
            "sv_partner_gene": partner,
        }
    )
    return record


def _pgx_record(
    ctx: Ctx, where: str, row: Dict[str, str], origin: str, patient_id: str, sample_id: str
) -> Dict[str, str]:
    gene = clean(cell(row, "Hugo_Symbol"))
    diplotype = clean(cell(row, "pgx_diplotype"))
    phenotype = clean(cell(row, "pgx_phenotype"))
    if gene == NA or diplotype == NA or phenotype == NA:
        raise ParserError(f"{where}: GERMLINE_PGX rows need Hugo_Symbol, pgx_diplotype and pgx_phenotype")
    record = _blank_variant(ctx, origin, patient_id, sample_id, tr.RECORD_PGX)
    record.update(
        {
            "gene": gene,
            "is_nonsynonymous": str(False),
            "pgx_diplotype": diplotype,
            "pgx_phenotype": phenotype,
        }
    )
    return record


def parse_mutation_file(ctx: Ctx, path: Path) -> None:
    with open_table(path, MAF_REQUIRED) as table:
        _log_header(ctx, table, MAF_OPTIONAL)
        has_record_type = "record_type" in table.header
        for line_no, row in table.rows():
            where = f"{table.name} line {line_no}"
            rtype = tr.RECORD_SNV_INDEL
            if has_record_type and not tr.is_missing(cell(row, "record_type")):
                rtype = cell(row, "record_type")
                if rtype not in tr.RECORD_TYPES:
                    raise ParserError(f"{where}: unknown record_type {rtype!r}")
            sample_id = cell(row, "Tumor_Sample_Barcode")
            if tr.is_missing(sample_id):
                raise ParserError(f"{where}: Tumor_Sample_Barcode is missing")
            origin = _origin(ctx, where, row, rtype)
            patient_id = ctx.map_patient(sample_id)

            if rtype == tr.RECORD_SNV_INDEL:
                record, key = _snv_record(ctx, where, row, origin, patient_id, sample_id)
            elif rtype == tr.RECORD_FUSION:
                record = _fusion_record_from_maf(ctx, where, row, origin, patient_id, sample_id)
                key = tuple(record[c] for c in VARIANT_COLUMNS)
            else:
                record = _pgx_record(ctx, where, row, origin, patient_id, sample_id)
                key = tuple(record[c] for c in VARIANT_COLUMNS)
            ctx.add_variant(rtype, key, record)
        ctx.stats["short_rows"] += table.short_rows_padded


def parse_sv_file(ctx: Ctx, path: Path) -> None:
    """Turn two-gene somatic SV rows into SOMATIC_FUSION records."""
    with open_table(path) as table:
        header = set(table.header)
        sample_col = next((c for c in SV_SAMPLE_COLUMNS if c in header), None)
        if sample_col is None:
            raise ParserError(
                f"{table.name}: missing sample column (expected one of {', '.join(SV_SAMPLE_COLUMNS)})"
            )
        layout = next((l for l in SV_LAYOUTS if l[0] in header and l[1] in header), None)
        if layout is None:
            raise ParserError(
                f"{table.name}: missing gene columns (expected Site1_Hugo_Symbol + Site2_Hugo_Symbol, "
                "or Gene1 + Gene2)"
            )
        gene1_col, gene2_col, chrom1_col, chrom2_col, tx1_col, tx2_col = layout
        has_status = "SV_Status" in header
        has_build = "NCBI_Build" in header
        ctx.log.add(
            "sv-layout",
            f"{table.name} parsed with gene columns {gene1_col}/{gene2_col} and sample column {sample_col}; "
            "SV read-support counts are not mapped to t_ref_count/t_alt_count (not allele counts), so "
            "fusions bypass the VAF/depth filter (Q3). Fusion rows carry no breakpoint coordinates.",
        )
        if not has_build:
            ctx.log.add(
                "sv-build",
                f"{table.name} has no NCBI_Build column: fusion rows carry no coordinates and "
                "ncbi_build is NA (genome build not asserted for SV rows).",
            )

        for line_no, row in table.rows():
            where = f"{table.name} line {line_no}"
            sample_id = cell(row, sample_col)
            if tr.is_missing(sample_id):
                raise ParserError(f"{where}: {sample_col} is missing")

            if has_status:
                status = cell(row, "SV_Status")
                if not tr.is_missing(status) and status.upper() != "SOMATIC":
                    ctx.stats[f"sv_dropped:status_{status.upper()}"] += 1
                    continue

            build = NA
            if has_build and not tr.is_missing(cell(row, "NCBI_Build")):
                build = ctx.check_build(cell(row, "NCBI_Build"), where)

            gene1 = None if tr.is_missing(cell(row, gene1_col)) else cell(row, gene1_col)
            gene2 = None if tr.is_missing(cell(row, gene2_col)) else cell(row, gene2_col)
            if gene1 is None or gene2 is None or gene1.upper() == gene2.upper():
                ctx.stats["sv_dropped:not_two_gene_fusion"] += 1
                continue

            drivers = [i for i, g in enumerate((gene1, gene2)) if g.upper() in tr.TIER_I_FUSION_GENES]
            first = drivers[0] if len(drivers) == 1 else 0
            genes = (gene1, gene2)
            chrom_cols = (chrom1_col, chrom2_col)
            tx_cols = (tx1_col, tx2_col)

            chrom = NA
            if chrom_cols[first] and not tr.is_missing(cell(row, chrom_cols[first])):
                try:
                    chrom = normalize_chrom(cell(row, chrom_cols[first]))
                except ValueError:
                    chrom = NA
            transcript = NA
            if tx_cols[first]:
                transcript = clean(cell(row, tx_cols[first]))

            patient_id = ctx.map_patient(sample_id)
            record = _blank_variant(ctx, DEFAULT_ORIGIN[ctx.cohort], patient_id, sample_id, tr.RECORD_FUSION)
            record.update(
                {
                    "gene": genes[first],
                    "chrom": chrom,
                    "variant_type": "FUSION",
                    "variant_classification": "Fusion",
                    "transcript_id": transcript,
                    "ncbi_build": build,
                    "is_nonsynonymous": str(True),
                    "sv_partner_gene": genes[1 - first],
                }
            )
            key = tuple(record[c] for c in VARIANT_COLUMNS)
            ctx.add_variant(tr.RECORD_FUSION, key, record)
            ctx.stats["sv_fusions_kept"] += 1
        ctx.stats["short_rows"] += table.short_rows_padded


# --------------------------------------------------------------------------- #
# Orchestration
# --------------------------------------------------------------------------- #
def _variant_sort_key(record: Dict[str, str]):
    chrom, start = record["chrom"], record["start"]
    return (
        record["patient_id"] == NA,
        record["patient_id"],
        record["sample_id"],
        chrom == NA,
        _CHROM_ORDER.get(chrom, 99),
        start == NA,
        int(start) if start != NA else 0,
        record["ref"],
        record["alt"],
        record["gene"],
        _RECORD_ORDER[record["record_type"]],
        record["transcript_id"],
        record["hgvsp_short"],
        record["sv_partner_gene"],
        record["pgx_diplotype"],
    )


_DUP_KEYS = {
    tr.RECORD_SNV_INDEL: "sample, chrom, start, ref, alt, transcript",
    tr.RECORD_FUSION: "all output fields",
    tr.RECORD_PGX: "all output fields",
}


def _finalize_log(ctx: Ctx, has_sv_file: bool) -> None:
    log, stats = ctx.log, ctx.stats
    by_type = Counter(r["record_type"] for r in ctx.variants)

    if ctx.build_counts:
        log.add(
            "genome-build",
            f"All coordinate-bearing rows verified as GRCh37/hg19 with no liftover; raw NCBI_Build "
            f"spellings seen (normalized to GRCh37): {_fmt_counter(ctx.build_counts)}.",
        )
    if by_type[tr.RECORD_SNV_INDEL]:
        log.add(
            "transcripts",
            "Transcript_ID is carried as provided in the MAF with no re-selection (D3); several "
            "transcripts for one genomic variant stay as separate rows.",
        )

    for rtype, label in (
        (tr.RECORD_SNV_INDEL, "somatic SNV/indel"),
        (tr.RECORD_FUSION, "fusion"),
        (tr.RECORD_PGX, "PGx"),
    ):
        exact, conflict = stats[f"dup_exact:{rtype}"], stats[f"dup_conflict:{rtype}"]
        if exact or conflict:
            log.add(
                f"duplicates-{rtype}",
                f"Dropped {exact} exact duplicate {label} row(s) and {conflict} conflicting duplicate(s) "
                f"(duplicate key: {_DUP_KEYS[rtype]}; conflicting = same key, different values; "
                "first occurrence in file order kept).",
            )
    if stats["orphan_rows"]:
        log.add(
            "orphan-samples",
            f"{stats['orphan_rows']} variant row(s) from {len(ctx.orphan_samples)} sample(s) absent from the "
            "clinical sample table were kept with patient_id=NA (ORPHAN_SAMPLE).",
        )
    if stats["hgvs_unavailable"]:
        log.add(
            "hgvs-unavailable",
            f"hgvs_g_hg19 is NA for {stats['hgvs_unavailable']} somatic row(s) whose Variant_Type/alleles "
            f"could not be expressed as SNP/DEL/INS/DNP-ONP (Variant_Type counts: "
            f"{_fmt_counter(ctx.hgvs_missing_types)}).",
        )
    if stats["snv_missing_counts"]:
        log.add(
            "missing-counts",
            f"{stats['snv_missing_counts']} somatic SNV/indel row(s) lack t_ref_count and/or t_alt_count; "
            "depth and VAF are NA (tiering treats these as MISSING_COUNTS, Q6).",
        )
    if stats["negative_counts"]:
        log.add(
            "negative-counts",
            f"{stats['negative_counts']} row(s) had a negative read count, which was set to NA.",
        )
    if stats["short_rows"]:
        log.add(
            "short-rows",
            f"{stats['short_rows']} data row(s) had fewer fields than the header and were padded with "
            "empty (missing) values.",
        )
    if stats["pgx_origin_overridden"]:
        log.add(
            "pgx-origin",
            f"{stats['pgx_origin_overridden']} PGx row(s) labelled REAL were forced to data_origin=SYNTHETIC.",
        )
    if by_type[tr.RECORD_PGX]:
        log.add(
            "pgx-synthetic",
            "GERMLINE_PGX rows are always labelled data_origin=SYNTHETIC; other rows use the data_origin "
            f"column if present, else the cohort default ({DEFAULT_ORIGIN[ctx.cohort]}).",
        )
    for key in sorted(k for k in stats if k.startswith("sv_dropped:")):
        reason = key.split(":", 1)[1]
        log.add(
            f"sv-dropped-{reason}",
            f"{stats[key]} SV row(s) dropped ({reason}); only somatic SV rows naming two distinct genes "
            "become fusion rows (intragenic and intergenic-partner events are not treated as fusions).",
        )
    if not has_sv_file and ctx.cohort != "toy":
        log.add(
            "sv-missing",
            "data_sv.txt not found: no fusions parsed from SV data, so ALK/ROS1 fusion drivers cannot be "
            "called from this input.",
        )


def parse_cohort(cohort: str, input_dir: Path) -> ParseResult:
    if cohort not in COHORTS:
        raise ParserError(f"unknown cohort {cohort!r} (choose from {', '.join(COHORTS)})")
    input_dir = Path(input_dir)
    if not input_dir.is_dir():
        raise ParserError(f"input directory not found: {input_dir}")

    ctx = Ctx(cohort)
    if cohort == "toy":
        samples, patients = load_toy_clinical(ctx, input_dir)
        mutation_path, sv_path = input_dir / "toy_mutations.tsv", None
    else:
        samples, patients = load_cbioportal_clinical(ctx, input_dir)
        mutation_path, sv_path = input_dir / "data_mutations.txt", input_dir / "data_sv.txt"

    clinical, ctx.sample_to_patient = build_clinical(ctx, samples, patients)
    parse_mutation_file(ctx, mutation_path)
    has_sv_file = sv_path is not None and sv_path.is_file()
    if has_sv_file:
        parse_sv_file(ctx, sv_path)
    _finalize_log(ctx, has_sv_file)

    variants = sorted(ctx.variants, key=_variant_sort_key)
    clinical = sorted(clinical, key=lambda r: r["patient_id"])
    return ParseResult(variants, clinical, ctx.log.entries, ctx.stats)


def render_tsv(columns: List[str], rows: List[Dict[str, str]]) -> str:
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(str(row[column]).replace("\r", "").replace("\t", " ") for column in columns))
    return "\n".join(lines) + "\n"


def write_outputs(result: ParseResult, cohort: str, output_dir: Path) -> Tuple[Path, Path]:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    variants_path = output_dir / f"{cohort}_variants_parsed.tsv"
    clinical_path = output_dir / f"{cohort}_clinical_parsed.tsv"
    variants_path.write_bytes(render_tsv(VARIANT_COLUMNS, result.variants).encode("utf-8"))
    clinical_path.write_bytes(render_tsv(CLINICAL_COLUMNS, result.clinical).encode("utf-8"))
    return variants_path, clinical_path


def default_input_dir(cohort: str, root: Path = PROJECT_ROOT) -> Tuple[Path, Optional[str]]:
    """Default input directory for a cohort, plus an audit note if a fallback was used."""
    if cohort == "toy":
        return root / "data" / "toy", None
    if cohort == "hybrid":
        return root / "data" / "hybrid", None
    study = root / "data" / "raw" / "luad_mskimpact_2021"
    raw = root / "data" / "raw"
    if (study / "data_mutations.txt").is_file():
        return study, None
    if (raw / "data_mutations.txt").is_file():
        return raw, "cBioPortal files were found directly in data/raw rather than data/raw/luad_mskimpact_2021."
    return study, None


def _resolve(path_arg: str) -> Path:
    path = Path(path_arg)
    return path if path.is_absolute() else PROJECT_ROOT / path


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Parse cBioPortal / toy files into canonical tables.")
    parser.add_argument("--cohort", required=True, choices=COHORTS)
    parser.add_argument("--input-dir", default=None, help="Input directory (project-relative); default depends on cohort.")
    parser.add_argument("--output-dir", default="results/tables", help="Output directory (project-relative).")
    parser.add_argument("--decisions", default="DECISIONS.md", help="Audit-trail file (project-relative).")
    parser.add_argument("--no-decisions", action="store_true", help="Do not touch DECISIONS.md.")
    args = parser.parse_args(argv)

    note = None
    if args.input_dir is None:
        input_dir, note = default_input_dir(args.cohort)
    else:
        input_dir = _resolve(args.input_dir)

    try:
        result = parse_cohort(args.cohort, input_dir)
    except ParserError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1

    decisions = list(result.decisions)
    if note:
        decisions.append((f"01-{args.cohort}-input-dir", f"{args.cohort}: {note}"))
    variants_path, clinical_path = write_outputs(result, args.cohort, _resolve(args.output_dir))
    print(f"wrote {variants_path} ({len(result.variants)} rows)")
    print(f"wrote {clinical_path} ({len(result.clinical)} rows)")
    if not args.no_decisions:
        appended = append_decisions(_resolve(args.decisions), decisions)
        print(f"DECISIONS.md: {appended} new entr{'y' if appended == 1 else 'ies'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
