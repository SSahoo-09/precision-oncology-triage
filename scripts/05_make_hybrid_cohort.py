#!/usr/bin/env python3
"""Build the hybrid cohort: the real luad_mskimpact_2021 files plus synthetic spike-ins.

The output directory (default data/hybrid) uses the same cBioPortal file names as the real study, so
01_parse_cbioportal.py --cohort hybrid reads it directly, and 02, 03 and 04 follow:

    data_mutations.txt          real rows (tagged REAL) + synthetic rows (tagged SYNTHETIC)
    data_clinical_sample.txt    real rows + one synthetic ctDNA sample per resistance spike-in patient
    data_clinical_patient.txt   verbatim copy
    data_sv.txt                 verbatim copy (only if the real study has one)
    spikein_manifest.tsv        every synthetic record, for audit

Synthetic content (everything carries data_origin=SYNTHETIC; nothing synthetic is ever labelled REAL)
-----------------------------------------------------------------------------------------------------
1. ctDNA resistance calls. For --n-resistance patients that are NOT Tier I in the real cohort (taken from
   {luad}_patient_tiers.tsv, restricted to patients with usable OS, os_qc OK/ZERO_MONTHS, and at least one
   real sample), one new synthetic plasma sample "<PATIENT>-ctDNA-SYN" is added with one low-VAF resistance
   call: EGFR T790M, EGFR C797S or KRAS G12D (hg19, assigned round-robin over the selected patients).
   Depth is 1500-4000x and VAF lies in [0.005, 0.05) by construction (exact integer check), so each call
   passes QC and is Tier II. Spiked patients therefore move from Tier III/None to Tier II.
2. Germline PGx calls. For round(--pgx-fraction * patients with a sample) patients, a DPYD and a UGT1A1
   call is placed on the patient's first real sample. Phenotype counts follow fixed shares (DPYD 5% poor /
   15% intermediate, UGT1A1 12% / 40%; at least one poor call per gene) and are illustrative, not
   population-calibrated.

Reproducibility: all selection and draws come from SHA-256 hashes of (seed, stream, patient), never from
the random module (whose sampling algorithms may differ between Python versions).

Honest limits: the synthetic calls exist to exercise the pipeline end to end. Real OS_STATUS/OS_MONTHS are
left untouched, so survival results on the hybrid cohort are NOT clinical findings, and a resistance
mutation in a patient without a Tier I driver is biologically artificial by design.

Exit codes: 0 ok, 1 error.
"""

from __future__ import annotations

import argparse
import hashlib
import shutil
import sys
from pathlib import Path
from typing import Callable, Dict, List, NamedTuple, Optional, Sequence, Tuple

import tier_rules as tr

PROJECT_ROOT = Path(__file__).resolve().parents[1]
NA = "NA"
SOURCE_COHORT = "luad_mskimpact_2021"
MUTATIONS_FILE = "data_mutations.txt"
PATIENT_FILE = "data_clinical_patient.txt"
SAMPLE_FILE = "data_clinical_sample.txt"
SV_FILE = "data_sv.txt"
MANIFEST_FILE = "spikein_manifest.tsv"
MANIFEST_COLUMNS = [
    "kind", "patient_id", "sample_id", "gene", "variant", "hgvs_g_hg19", "t_ref_count", "t_alt_count", "t_depth",
    "vaf", "pgx_diplotype", "pgx_phenotype", "data_origin", "seed",
]

# Must match the optional columns read by 01_parse_cbioportal.py (checked by the tests).
EXTENSION_COLUMNS = ("record_type", "data_origin", "sv_partner_gene", "pgx_diplotype", "pgx_phenotype")
REQUIRED_MAF_COLUMNS = (
    "Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Reference_Allele", "Tumor_Seq_Allele2",
    "Variant_Classification", "Variant_Type", "NCBI_Build", "Tumor_Sample_Barcode", "t_ref_count", "t_alt_count",
)

CTDNA_SUFFIX = "-ctDNA-SYN"
CTDNA_SAMPLE_TYPE = "Plasma ctDNA (SYNTHETIC)"
SYNTHETIC_CENTER = "SYNTHETIC_SPIKE_IN"
DEFAULT_SEED = 42
DEFAULT_N_RESISTANCE = 4
DEFAULT_PGX_FRACTION = 0.5
CTDNA_DEPTH_RANGE = (1500, 4000)
CTDNA_VAF_RANGE = (0.006, 0.045)
USABLE_OS_QC = ("OK", "ZERO_MONTHS")
MAX_IDS_LOGGED = 20


class HybridError(Exception):
    """Fatal input problem (missing files, unexpected layout, bad arguments)."""


class ResistanceVariant(NamedTuple):
    name: str
    gene: str
    entrez: str
    chrom: str
    start: int
    ref: str
    alt: str
    hgvsp: str
    transcript: str

    @property
    def hgvs_g_hg19(self) -> str:
        return f"chr{self.chrom}:g.{self.start}{self.ref}>{self.alt}"


# hg19 positions verified against MyVariant.info by 00_make_toy_data.py --verify-hg19.
RESISTANCE_VARIANTS: Tuple[ResistanceVariant, ...] = (
    ResistanceVariant("EGFR T790M", "EGFR", "1956", "7", 55249071, "C", "T", "p.T790M", "ENST00000275493"),
    ResistanceVariant("EGFR C797S", "EGFR", "1956", "7", 55249092, "G", "C", "p.C797S", "ENST00000275493"),
    ResistanceVariant("KRAS G12D", "KRAS", "3845", "12", 25398284, "C", "T", "p.G12D", "ENST00000256078"),
)

PGX_PROFILES: Dict[str, Dict[str, Tuple[str, str]]] = {
    "DPYD": {
        "poor": ("*2A/*2A", "Poor Metabolizer"),
        "intermediate": ("*1/*2A", "Intermediate Metabolizer"),
        "normal": ("*1/*1", "Normal Metabolizer"),
    },
    "UGT1A1": {
        "poor": ("*28/*28", "Poor Metabolizer"),
        "intermediate": ("*1/*28", "Intermediate Metabolizer"),
        "normal": ("*1/*1", "Normal Metabolizer"),
    },
}
PGX_SHARES: Dict[str, Tuple[float, float]] = {"DPYD": (0.05, 0.15), "UGT1A1": (0.12, 0.40)}  # (poor, intermediate)


class CtdnaSpike(NamedTuple):
    patient_id: str
    sample_id: str
    variant: ResistanceVariant
    depth: int
    alt_count: int


class PgxCall(NamedTuple):
    patient_id: str
    sample_id: str
    gene: str
    diplotype: str
    phenotype: str


class HybridPlan(NamedTuple):
    ctdna: List[CtdnaSpike]
    pgx: List[PgxCall]
    eligible: List[str]
    counts: Dict[str, int]


class HybridResult(NamedTuple):
    plan: HybridPlan
    stats: Dict[str, int]
    decisions: List[Tuple[str, str]]
    paths: List[Path]


# --------------------------------------------------------------------------- #
# Deterministic selection (hash based; no random module)
# --------------------------------------------------------------------------- #
def unit(seed: int, *parts: object) -> float:
    """A reproducible number in [0, 1) derived from SHA-256 of (seed, parts)."""
    digest = hashlib.sha256("|".join([str(seed)] + [str(p) for p in parts]).encode("utf-8")).hexdigest()
    return int(digest[:13], 16) / float(16**13)


def ranked(items: Sequence[str], seed: int, stream: str) -> List[str]:
    """Items in a reproducible pseudo-random order."""
    return sorted(items, key=lambda item: (unit(seed, stream, item), item))


def clamp_low_vaf(depth: int, alt: int) -> int:
    """Force 0.005 <= alt/depth < 0.05 using exact integer arithmetic (depth >= 200)."""
    lowest = -(-depth // 200)  # ceil(depth / 200): alt * 200 >= depth
    highest = (depth - 1) // 20  # floor((depth - 1) / 20): alt * 20 < depth
    return min(max(alt, lowest), highest)


def draw_ctdna_counts(seed: int, patient_id: str) -> Tuple[int, int]:
    low_depth, high_depth = CTDNA_DEPTH_RANGE
    depth = low_depth + int(unit(seed, "ctdna-depth", patient_id) * (high_depth - low_depth + 1))
    vaf = CTDNA_VAF_RANGE[0] + unit(seed, "ctdna-vaf", patient_id) * (CTDNA_VAF_RANGE[1] - CTDNA_VAF_RANGE[0])
    return depth, clamp_low_vaf(depth, round(depth * vaf))


def allocate_phenotypes(n: int, shares: Tuple[float, float], seed: int, stream: str) -> List[str]:
    """n phenotype labels with fixed counts (poor, intermediate, normal) in a reproducible order."""
    if n <= 0:
        return []
    poor = min(n, max(1, round(n * shares[0])))
    intermediate = min(n - poor, round(n * shares[1]))
    labels = ["poor"] * poor + ["intermediate"] * intermediate + ["normal"] * (n - poor - intermediate)
    order = ranked([str(i) for i in range(n)], seed, stream)
    return [labels[int(i)] for i in order]


def plan_spikeins(
    tiers: Dict[str, Tuple[str, str]],
    samples_by_patient: Dict[str, List[str]],
    n_resistance: int,
    pgx_fraction: float,
    seed: int,
) -> HybridPlan:
    """Decide every synthetic record. tiers: patient_id -> (highest_tier, os_qc)."""
    with_samples = sorted(p for p, s in samples_by_patient.items() if s)
    non_tier_i = [p for p in with_samples if p in tiers and tiers[p][0] != "I"]
    eligible = [p for p in non_tier_i if tiers[p][1] in USABLE_OS_QC]

    chosen = ranked(eligible, seed, "ctdna-select")[: max(0, n_resistance)]
    ctdna = []
    for index, patient in enumerate(chosen):
        depth, alt = draw_ctdna_counts(seed, patient)
        ctdna.append(CtdnaSpike(patient, patient + CTDNA_SUFFIX, RESISTANCE_VARIANTS[index % len(RESISTANCE_VARIANTS)],
                                depth, alt))
    ctdna.sort(key=lambda spike: spike.patient_id)

    n_pgx = round(pgx_fraction * len(with_samples))
    pgx_patients = sorted(ranked(with_samples, seed, "pgx-select")[:n_pgx])
    pgx = []
    for gene in ("DPYD", "UGT1A1"):
        labels = allocate_phenotypes(len(pgx_patients), PGX_SHARES[gene], seed, f"pgx-{gene}")
        for patient, label in zip(pgx_patients, labels):
            diplotype, phenotype = PGX_PROFILES[gene][label]
            pgx.append(PgxCall(patient, sorted(samples_by_patient[patient])[0], gene, diplotype, phenotype))
    pgx.sort(key=lambda call: (call.patient_id, call.gene))

    counts = {
        "patients_with_samples": len(with_samples),
        "non_tier_i": len(non_tier_i),
        "eligible": len(eligible),
        "requested": max(0, n_resistance),
        "ctdna": len(ctdna),
        "pgx_patients": len(pgx_patients),
    }
    return HybridPlan(ctdna, pgx, eligible, counts)


# --------------------------------------------------------------------------- #
# Input
# --------------------------------------------------------------------------- #
def read_patient_tiers(path: Path) -> Dict[str, Tuple[str, str]]:
    path = Path(path)
    if not path.is_file():
        raise HybridError(
            f"{path.name}: not found; run {SOURCE_COHORT} through 01_parse_cbioportal.py and 03_tier_variants.py first"
        )
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        raise HybridError(f"{path.name}: file is empty")
    header = lines[0].split("\t")
    missing = [c for c in ("patient_id", "highest_tier", "os_qc") if c not in header]
    if missing:
        raise HybridError(f"{path.name}: missing required column(s): {', '.join(missing)}")
    index = {c: header.index(c) for c in ("patient_id", "highest_tier", "os_qc")}
    tiers: Dict[str, Tuple[str, str]] = {}
    for number, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != len(header):
            raise HybridError(f"{path.name} line {number}: field count does not match the header")
        tiers[fields[index["patient_id"]]] = (fields[index["highest_tier"]], fields[index["os_qc"]])
    return tiers


class TextTable(NamedTuple):
    comments: List[str]
    header: List[str]
    rows: List[List[str]]


def read_text_table(path: Path, required: Sequence[str]) -> TextTable:
    """A small cBioPortal table: leading '#' lines, a header, then rows (padded to the header width)."""
    path = Path(path)
    if not path.is_file():
        raise HybridError(f"{path.name}: file not found ({path})")
    comments: List[str] = []
    header: Optional[List[str]] = None
    rows: List[List[str]] = []
    with open(path, encoding="utf-8-sig", newline="") as handle:
        for number, raw in enumerate(handle, start=1):
            line = raw.rstrip("\r\n")
            if header is None:
                if line.startswith("#"):
                    comments.append(line)
                elif line.strip():
                    header = [c.strip() for c in line.split("\t")]
                continue
            if not line.strip():
                continue
            if line.startswith("#"):
                raise HybridError(f"{path.name} line {number}: '#' comment line after the header row")
            fields = line.split("\t")
            if len(fields) > len(header):
                raise HybridError(f"{path.name} line {number}: {len(fields)} fields but the header has {len(header)}")
            rows.append(fields + [""] * (len(header) - len(fields)))
    if header is None:
        raise HybridError(f"{path.name}: no header row found")
    missing = [c for c in required if c not in header]
    if missing:
        raise HybridError(f"{path.name}: missing required column(s): {', '.join(missing)}")
    return TextTable(comments, header, rows)


def samples_by_patient(sample_table: TextTable) -> Dict[str, List[str]]:
    p_idx = sample_table.header.index("PATIENT_ID")
    s_idx = sample_table.header.index("SAMPLE_ID")
    out: Dict[str, List[str]] = {}
    for row in sample_table.rows:
        patient, sample = row[p_idx].strip(), row[s_idx].strip()
        if patient and sample and sample not in out.setdefault(patient, []):
            out[patient].append(sample)
    return out


# --------------------------------------------------------------------------- #
# Output rows
# --------------------------------------------------------------------------- #
def _cells(header: Sequence[str], values: Dict[str, str]) -> List[str]:
    return [values.get(column, "") for column in header]


def ctdna_maf_values(spike: CtdnaSpike) -> Dict[str, str]:
    v = spike.variant
    return {
        "Hugo_Symbol": v.gene, "Entrez_Gene_Id": v.entrez, "Center": SYNTHETIC_CENTER, "NCBI_Build": tr.GENOME_BUILD,
        "Chromosome": v.chrom, "Start_Position": str(v.start), "End_Position": str(v.start), "Strand": "+",
        "Variant_Classification": "Missense_Mutation", "Variant_Type": "SNP", "Reference_Allele": v.ref,
        "Tumor_Seq_Allele1": v.ref, "Tumor_Seq_Allele2": v.alt, "Tumor_Sample_Barcode": spike.sample_id,
        "Mutation_Status": "SOMATIC", "HGVSp_Short": v.hgvsp, "Transcript_ID": v.transcript,
        "t_ref_count": str(spike.depth - spike.alt_count), "t_alt_count": str(spike.alt_count),
        "record_type": tr.RECORD_SNV_INDEL, "data_origin": "SYNTHETIC",
    }


def pgx_maf_values(call: PgxCall) -> Dict[str, str]:
    return {
        "Hugo_Symbol": call.gene, "Center": SYNTHETIC_CENTER, "Tumor_Sample_Barcode": call.sample_id,
        "record_type": tr.RECORD_PGX, "data_origin": "SYNTHETIC", "pgx_diplotype": call.diplotype,
        "pgx_phenotype": call.phenotype,
    }


def rewrite_mutations(src: Path, dst: Path, plan: HybridPlan) -> Tuple[List[str], int, int]:
    """Stream the real MAF to dst (tagging every real row REAL) and append the synthetic rows."""
    header: Optional[List[str]] = None
    n_real = n_padded = 0
    with open(src, encoding="utf-8-sig", newline="") as fin, open(dst, "w", encoding="utf-8", newline="\n") as fout:
        for number, raw in enumerate(fin, start=1):
            line = raw.rstrip("\r\n")
            if header is None:
                if line.startswith("#"):
                    fout.write(line + "\n")
                elif line.strip():
                    header = [c.strip() for c in line.split("\t")]
                    missing = [c for c in REQUIRED_MAF_COLUMNS if c not in header]
                    if missing:
                        raise HybridError(f"{src.name}: missing required column(s): {', '.join(missing)}")
                    clash = [c for c in EXTENSION_COLUMNS if c in header]
                    if clash:
                        raise HybridError(
                            f"{src.name}: already contains hybrid column(s) {', '.join(clash)}; "
                            "point --input-dir at the real cohort, not at a hybrid directory"
                        )
                    fout.write("\t".join(header + list(EXTENSION_COLUMNS)) + "\n")
                continue
            if not line.strip():
                continue
            if line.startswith("#"):
                raise HybridError(f"{src.name} line {number}: '#' comment line after the header row")
            fields = line.split("\t")
            if len(fields) > len(header):
                raise HybridError(f"{src.name} line {number}: {len(fields)} fields but the header has {len(header)}")
            if len(fields) < len(header):
                n_padded += 1
                fields.extend([""] * (len(header) - len(fields)))
            fout.write("\t".join(fields + [tr.RECORD_SNV_INDEL, "REAL", "", "", ""]) + "\n")
            n_real += 1
        if header is None:
            raise HybridError(f"{src.name}: no header row found")
        full_header = header + list(EXTENSION_COLUMNS)
        synthetic = [ctdna_maf_values(s) for s in plan.ctdna] + [pgx_maf_values(c) for c in plan.pgx]
        for values in synthetic:
            fout.write("\t".join(_cells(full_header, values)) + "\n")
    return header, n_real, n_padded


def rewrite_samples(table: TextTable, dst: Path, plan: HybridPlan) -> None:
    existing = {row[table.header.index("SAMPLE_ID")].strip() for row in table.rows}
    collisions = sorted(s.sample_id for s in plan.ctdna if s.sample_id in existing)
    if collisions:
        raise HybridError(f"synthetic ctDNA sample id(s) already exist in the real sample table, e.g. {collisions[0]}")
    onco_idx = table.header.index("ONCOTREE_CODE") if "ONCOTREE_CODE" in table.header else None
    p_idx = table.header.index("PATIENT_ID")
    first_row: Dict[str, List[str]] = {}
    for row in table.rows:
        first_row.setdefault(row[p_idx].strip(), row)
    with open(dst, "w", encoding="utf-8", newline="\n") as fout:
        for comment in table.comments:
            fout.write(comment + "\n")
        fout.write("\t".join(table.header) + "\n")
        for row in table.rows:
            fout.write("\t".join(row) + "\n")
        for spike in plan.ctdna:
            values = {"PATIENT_ID": spike.patient_id, "SAMPLE_ID": spike.sample_id, "SAMPLE_TYPE": CTDNA_SAMPLE_TYPE}
            if onco_idx is not None:
                values["ONCOTREE_CODE"] = first_row[spike.patient_id][onco_idx]
            fout.write("\t".join(_cells(table.header, values)) + "\n")


def manifest_rows(plan: HybridPlan, seed: int) -> List[Dict[str, str]]:
    rows = []
    for spike in plan.ctdna:
        rows.append({
            "kind": "CTDNA_RESISTANCE", "patient_id": spike.patient_id, "sample_id": spike.sample_id,
            "gene": spike.variant.gene, "variant": spike.variant.hgvsp, "hgvs_g_hg19": spike.variant.hgvs_g_hg19,
            "t_ref_count": str(spike.depth - spike.alt_count), "t_alt_count": str(spike.alt_count),
            "t_depth": str(spike.depth), "vaf": repr(spike.alt_count / spike.depth), "pgx_diplotype": NA,
            "pgx_phenotype": NA, "data_origin": "SYNTHETIC", "seed": str(seed),
        })
    for call in plan.pgx:
        rows.append({
            "kind": "PGX", "patient_id": call.patient_id, "sample_id": call.sample_id, "gene": call.gene,
            "variant": NA, "hgvs_g_hg19": NA, "t_ref_count": NA, "t_alt_count": NA, "t_depth": NA, "vaf": NA,
            "pgx_diplotype": call.diplotype, "pgx_phenotype": call.phenotype, "data_origin": "SYNTHETIC",
            "seed": str(seed),
        })
    return rows


def write_manifest(rows: List[Dict[str, str]], path: Path) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\t".join(MANIFEST_COLUMNS) + "\n")
        for row in rows:
            handle.write("\t".join(row[c] for c in MANIFEST_COLUMNS) + "\n")


# --------------------------------------------------------------------------- #
# Audit trail
# --------------------------------------------------------------------------- #
def _ids(ids: Sequence[str]) -> str:
    ids = sorted(ids)
    shown = ", ".join(ids[:MAX_IDS_LOGGED])
    return shown + (f", ... (+{len(ids) - MAX_IDS_LOGGED} more)" if len(ids) > MAX_IDS_LOGGED else "")


def _counter_text(values: Sequence[str]) -> str:
    return ", ".join(f"{k}={values.count(k)}" for k in sorted(set(values))) or "none"


def build_decisions(plan: HybridPlan, seed: int, n_real_rows: int, output_display: str) -> List[Tuple[str, str]]:
    c = plan.counts
    prefix = "05-hybrid-"
    entries = [
        (prefix + "design", (
            f"hybrid: {output_display} = the real {SOURCE_COHORT} files + synthetic spike-ins for pipeline validation "
            "only; every synthetic record carries data_origin=SYNTHETIC and is listed in spikein_manifest.tsv; "
            "real OS_STATUS/OS_MONTHS are untouched, so hybrid survival results are not clinical findings; "
            "resistance calls in patients without a Tier I driver are biologically artificial by design; "
            f"selection and draws are SHA-256 hashes of (seed={seed}, stream, patient), not random-module state."
        )),
        (prefix + "ctdna", (
            f"hybrid: {c['ctdna']} synthetic ctDNA resistance call(s) (requested {c['requested']}, "
            f"{c['eligible']} eligible of {c['non_tier_i']} non-Tier-I patients with a sample; eligible = not Tier I in "
            f"the real cohort, os_qc OK/ZERO_MONTHS, at least one real sample) as new samples '<PATIENT>{CTDNA_SUFFIX}' "
            f"on patients {_ids([s.patient_id for s in plan.ctdna]) or 'none'}; variants: "
            f"{_counter_text([s.variant.name for s in plan.ctdna])}; depth {CTDNA_DEPTH_RANGE[0]}-{CTDNA_DEPTH_RANGE[1]}x, "
            "VAF in [0.005, 0.05) so each call passes QC and is Tier II (Q1)."
            + (f" Fewer calls than requested: only {c['eligible']} patient(s) were eligible." if c["ctdna"] < c["requested"] else "")
        )),
        (prefix + "pgx", (
            f"hybrid: synthetic germline PGx calls for {c['pgx_patients']} of {c['patients_with_samples']} patients "
            f"(DPYD: {_counter_text([x.phenotype for x in plan.pgx if x.gene == 'DPYD'])}; "
            f"UGT1A1: {_counter_text([x.phenotype for x in plan.pgx if x.gene == 'UGT1A1'])}); placed on each "
            "patient's first real sample; phenotype shares are illustrative, enriched for poor/intermediate "
            "metabolizers relative to population frequencies."
        )),
        (prefix + "rows", f"hybrid: {n_real_rows} real mutation row(s) kept and tagged data_origin=REAL, record_type=SOMATIC_SNV_INDEL."),
    ]
    return entries


_DECISIONS_HEADER = (
    "# DECISIONS.md\n\n"
    "Human-in-the-loop audit trail of assumptions (missing values, deduplication, "
    "transcript selection, survival censoring).\n\n"
)


def append_decisions(path: Path, entries: List[Tuple[str, str]]) -> int:
    """Append entries whose exact line is not present yet; the file is written with LF endings only."""
    path = Path(path)
    existing = path.read_bytes().decode("utf-8").replace("\r\n", "\n") if path.exists() else ""
    new_lines: List[str] = []
    for key, text in entries:
        line = f"- [{key}] (05_make_hybrid_cohort.py) {text}\n"
        if line not in existing and line not in new_lines:
            new_lines.append(line)
    if not new_lines:
        return 0
    if not existing:
        existing = _DECISIONS_HEADER
    elif not existing.endswith("\n"):
        existing += "\n"
    path.write_bytes((existing + "".join(new_lines)).encode("utf-8"))
    return len(new_lines)


# --------------------------------------------------------------------------- #
# Orchestration
# --------------------------------------------------------------------------- #
def default_input_dir(root: Path = PROJECT_ROOT) -> Path:
    study = root / "data" / "raw" / SOURCE_COHORT
    if (study / MUTATIONS_FILE).is_file():
        return study
    if (root / "data" / "raw" / MUTATIONS_FILE).is_file():
        return root / "data" / "raw"
    return study


def build_hybrid(
    input_dir: Path,
    output_dir: Path,
    patient_tiers: Path,
    n_resistance: int = DEFAULT_N_RESISTANCE,
    pgx_fraction: float = DEFAULT_PGX_FRACTION,
    seed: int = DEFAULT_SEED,
    output_display: Optional[str] = None,
) -> HybridResult:
    input_dir, output_dir = Path(input_dir), Path(output_dir)
    if n_resistance < 0:
        raise HybridError("--n-resistance must be >= 0")
    if not 0.0 <= pgx_fraction <= 1.0:
        raise HybridError("--pgx-fraction must be between 0 and 1")
    if not input_dir.is_dir():
        raise HybridError(f"input directory not found: {input_dir}")
    if output_dir.resolve() == input_dir.resolve():
        raise HybridError("--output-dir must differ from --input-dir (the real files are never modified)")

    tiers = read_patient_tiers(patient_tiers)
    sample_table = read_text_table(input_dir / SAMPLE_FILE, ("PATIENT_ID", "SAMPLE_ID"))
    if not (input_dir / PATIENT_FILE).is_file():
        raise HybridError(f"{PATIENT_FILE}: file not found ({input_dir / PATIENT_FILE})")
    if not (input_dir / MUTATIONS_FILE).is_file():
        raise HybridError(f"{MUTATIONS_FILE}: file not found ({input_dir / MUTATIONS_FILE})")

    plan = plan_spikeins(tiers, samples_by_patient(sample_table), n_resistance, pgx_fraction, seed)

    output_dir.mkdir(parents=True, exist_ok=True)
    for name in (MUTATIONS_FILE, PATIENT_FILE, SAMPLE_FILE, SV_FILE, MANIFEST_FILE):
        stale = output_dir / name
        if stale.exists():
            stale.unlink()
    paths = [output_dir / MUTATIONS_FILE, output_dir / SAMPLE_FILE, output_dir / PATIENT_FILE]
    _header, n_real, n_padded = rewrite_mutations(input_dir / MUTATIONS_FILE, output_dir / MUTATIONS_FILE, plan)
    rewrite_samples(sample_table, output_dir / SAMPLE_FILE, plan)
    shutil.copyfile(input_dir / PATIENT_FILE, output_dir / PATIENT_FILE)
    if (input_dir / SV_FILE).is_file():
        shutil.copyfile(input_dir / SV_FILE, output_dir / SV_FILE)
        paths.append(output_dir / SV_FILE)
    write_manifest(manifest_rows(plan, seed), output_dir / MANIFEST_FILE)
    paths.append(output_dir / MANIFEST_FILE)

    decisions = build_decisions(plan, seed, n_real, output_display or output_dir.name)
    return HybridResult(plan, {"real_rows": n_real, "padded_rows": n_padded}, decisions, paths)


def _resolve(path_arg: str) -> Path:
    path = Path(path_arg)
    return path if path.is_absolute() else PROJECT_ROOT / path


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Build the hybrid cohort (real LUAD + synthetic spike-ins).")
    parser.add_argument("--input-dir", default=None, help="Real cBioPortal study directory (default: data/raw/luad_mskimpact_2021, else data/raw).")
    parser.add_argument("--output-dir", default="data/hybrid", help="Hybrid output directory (project-relative).")
    parser.add_argument("--patient-tiers", default=f"results/tables/{SOURCE_COHORT}_patient_tiers.tsv",
                        help="Step-03 patient table of the real cohort, used to find non-Tier-I patients.")
    parser.add_argument("--n-resistance", type=int, default=DEFAULT_N_RESISTANCE, help="Number of patients to receive a ctDNA resistance call.")
    parser.add_argument("--pgx-fraction", type=float, default=DEFAULT_PGX_FRACTION, help="Fraction of patients to receive DPYD/UGT1A1 calls.")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help="Seed for the deterministic hash-based selection.")
    parser.add_argument("--decisions", default="DECISIONS.md", help="Audit-trail file (project-relative).")
    parser.add_argument("--no-decisions", action="store_true", help="Do not touch DECISIONS.md.")
    args = parser.parse_args(argv)

    input_dir = _resolve(args.input_dir) if args.input_dir else default_input_dir()
    try:
        result = build_hybrid(input_dir, _resolve(args.output_dir), _resolve(args.patient_tiers), args.n_resistance,
                              args.pgx_fraction, args.seed, output_display=args.output_dir)
    except HybridError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1

    plan = result.plan
    for path in result.paths:
        print(f"wrote {path}")
    print(f"real mutation rows kept: {result.stats['real_rows']}; synthetic ctDNA calls: {len(plan.ctdna)} "
          f"(eligible patients: {plan.counts['eligible']}); synthetic PGx rows: {len(plan.pgx)} "
          f"({plan.counts['pgx_patients']} patients)")
    if len(plan.ctdna) < plan.counts["requested"]:
        print(f"WARNING: requested {plan.counts['requested']} ctDNA calls but only {plan.counts['eligible']} patient(s) were eligible",
              file=sys.stderr)
    if not args.no_decisions:
        appended = append_decisions(_resolve(args.decisions), result.decisions)
        print(f"DECISIONS.md: {appended} new entr{'y' if appended == 1 else 'ies'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
