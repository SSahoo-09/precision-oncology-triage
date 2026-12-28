"""Single source of truth for clinical tiering rules and QC thresholds.

Every other script (parser, annotator, tiering, toy-fixture generator) must
import allowlists and thresholds from here rather than redefining them.

Rules implemented (see PLAN.md, CLAUDE.md, and the confirmed Q1-Q10 defaults):

* Genome build: GRCh37/hg19 only (no liftover in v1).
* QC filter: VAF < 0.005 or total depth < 100 -> LOW_CONFIDENCE_FILTERED.
  Bounds are inclusive on the passing side (VAF == 0.005 and depth == 100 PASS).
  Comparisons use exact rational arithmetic, never floating point (Q-boundary).
* Tier I  : identity-based (EGFR exon-19 del / L858R, KRAS G12C, BRAF V600E,
            ALK/ROS1 fusions). Not demoted by low VAF (Q2).
* Tier II : resistance / emerging allowlist (EGFR T790M, EGFR C797S, KRAS G12D)
            for any passing VAF >= 0.005. The 0.05 cut is descriptive only,
            exposed through ``vaf_band`` (Q1).
* Tier III: any other nonsynonymous variant that passes QC.
* NONE    : filtered, synonymous, or otherwise non-qualifying variants.
* PGx     : only ``Poor Metabolizer`` DPYD / UGT1A1 calls raise
            CHEMO_TOXICITY_HIGH_RISK; intermediate does not (Q4).
* Fusions without read counts bypass the VAF/depth filter (Q3); other records
  with missing counts are LOW_CONFIDENCE_FILTERED / MISSING_COUNTS (Q6).
"""

from __future__ import annotations

import math
import re
from fractions import Fraction
from typing import Iterable, Optional, Tuple

# --------------------------------------------------------------------------- #
# Genome build
# --------------------------------------------------------------------------- #
GENOME_BUILD = "GRCh37"
_BUILD_ALIASES = frozenset({"grch37", "hg19"})

# --------------------------------------------------------------------------- #
# Record types
# --------------------------------------------------------------------------- #
RECORD_SNV_INDEL = "SOMATIC_SNV_INDEL"
RECORD_FUSION = "SOMATIC_FUSION"
RECORD_PGX = "GERMLINE_PGX"
RECORD_TYPES = (RECORD_SNV_INDEL, RECORD_FUSION, RECORD_PGX)

# --------------------------------------------------------------------------- #
# QC thresholds and labels
# --------------------------------------------------------------------------- #
MIN_VAF = Fraction(5, 1000)  # 0.005, inclusive lower bound for PASS
MIN_DEPTH = 100  # inclusive lower bound for PASS
VAF_LOW_BAND_CEILING = Fraction(5, 100)  # 0.05, descriptive "LOW" vs "HIGH" band

QC_PASS = "PASS"
QC_LOW_CONFIDENCE = "LOW_CONFIDENCE_FILTERED"
QC_NOT_APPLICABLE = "NA"

REASON_OK = "OK"
REASON_VAF_LOW = "VAF_BELOW_0.005"
REASON_DEPTH_LOW = "DEPTH_BELOW_100"
REASON_MISSING_COUNTS = "MISSING_COUNTS"
REASON_FUSION_NO_COUNTS = "FUSION_NO_COUNTS"
REASON_NOT_APPLICABLE = "NOT_APPLICABLE"

# --------------------------------------------------------------------------- #
# Variant classification
# --------------------------------------------------------------------------- #
NONSYNONYMOUS_CLASSES = frozenset(
    {
        "Missense_Mutation",
        "Nonsense_Mutation",
        "Frame_Shift_Del",
        "Frame_Shift_Ins",
        "In_Frame_Del",
        "In_Frame_Ins",
        "Splice_Site",
        "Nonstop_Mutation",
        "Translation_Start_Site",
    }
)

TIER_I = "I"
TIER_II = "II"
TIER_III = "III"
TIER_NONE = "NONE"
TIER_NA = "NA"
TIER_RANK = {TIER_NONE: 0, TIER_III: 1, TIER_II: 2, TIER_I: 3}

# (gene, HGVSp_Short) pairs
TIER_I_PROTEIN_CHANGES = frozenset(
    {
        ("EGFR", "p.L858R"),
        ("KRAS", "p.G12C"),
        ("BRAF", "p.V600E"),
    }
)
TIER_I_FUSION_GENES = frozenset({"ALK", "ROS1"})

TIER_II_PROTEIN_CHANGES = frozenset(
    {
        ("EGFR", "p.T790M"),
        ("EGFR", "p.C797S"),
        ("KRAS", "p.G12D"),
    }
)

# EGFR exon 19 spans approximately codons 729-761 of the canonical transcript
# (Q9). To be confirmed against Ensembl exon coordinates and logged to
# DECISIONS.md by the tiering step.
EGFR_EXON19_CODON_RANGE = (729, 761)
_INFRAME_CLASSES = frozenset({"In_Frame_Del", "In_Frame_Ins"})

# --------------------------------------------------------------------------- #
# PGx
# --------------------------------------------------------------------------- #
PGX_GENES = frozenset({"DPYD", "UGT1A1"})
PGX_POOR_METABOLIZER = "Poor Metabolizer"
PGX_FLAG_HIGH_RISK = "CHEMO_TOXICITY_HIGH_RISK"
PGX_FLAG_NONE = "NONE"
PGX_FLAG_NA = "NA"

# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
_MISSING_TOKENS = frozenset({"", "NA", "N/A", "NaN", "nan", ".", "null"})
_PROTEIN_CODON_RE = re.compile(r"^p\.\(?[A-Z*]?(\d+)")


def is_missing(value: object) -> bool:
    """True for None, NaN, and the usual textual missing-value tokens."""
    if value is None:
        return True
    if isinstance(value, float) and math.isnan(value):
        return True
    if isinstance(value, str) and value.strip() in _MISSING_TOKENS:
        return True
    return False


def to_int(value: object) -> Optional[int]:
    """Parse an integer-valued count; return None if missing or non-integral."""
    if is_missing(value):
        return None
    try:
        number = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number) or number != int(number):
        return None
    return int(number)


def normalize_build(value: object) -> str:
    """Return 'GRCh37' for GRCh37/hg19 (any case); raise ValueError otherwise."""
    if is_missing(value):
        raise ValueError("NCBI_Build is missing; GRCh37/hg19 is required.")
    if str(value).strip().lower() in _BUILD_ALIASES:
        return GENOME_BUILD
    raise ValueError(
        f"Unsupported genome build {value!r}: only GRCh37/hg19 is accepted "
        "(no liftover in v1; never mix hg19 and hg38)."
    )


def compute_depth(ref_count: object, alt_count: object) -> Optional[int]:
    ref_n, alt_n = to_int(ref_count), to_int(alt_count)
    if ref_n is None or alt_n is None:
        return None
    return ref_n + alt_n


def compute_vaf(ref_count: object, alt_count: object) -> Optional[float]:
    """VAF as a float for display; None if depth is missing or zero."""
    depth = compute_depth(ref_count, alt_count)
    alt_n = to_int(alt_count)
    if depth is None or alt_n is None or depth <= 0:
        return None
    return float(Fraction(alt_n, depth))


# --------------------------------------------------------------------------- #
# QC
# --------------------------------------------------------------------------- #
def qc_assess(
    ref_count: object,
    alt_count: object,
    record_type: str = RECORD_SNV_INDEL,
) -> Tuple[str, str]:
    """Return (qc_flag, qc_reason) for one record.

    Germline PGx records are not subject to the somatic VAF/depth filter.
    """
    if record_type == RECORD_PGX:
        return QC_NOT_APPLICABLE, REASON_NOT_APPLICABLE

    ref_n, alt_n = to_int(ref_count), to_int(alt_count)
    if ref_n is None or alt_n is None:
        if record_type == RECORD_FUSION:
            return QC_PASS, REASON_FUSION_NO_COUNTS
        return QC_LOW_CONFIDENCE, REASON_MISSING_COUNTS

    depth = ref_n + alt_n
    if ref_n < 0 or alt_n < 0 or depth <= 0:
        return QC_LOW_CONFIDENCE, REASON_MISSING_COUNTS

    reasons = []
    if Fraction(alt_n, depth) < MIN_VAF:
        reasons.append(REASON_VAF_LOW)
    if depth < MIN_DEPTH:
        reasons.append(REASON_DEPTH_LOW)
    if reasons:
        return QC_LOW_CONFIDENCE, ";".join(sorted(reasons))
    return QC_PASS, REASON_OK


def vaf_band(ref_count: object, alt_count: object) -> str:
    """Descriptive band: 'LOW' (< 0.05), 'HIGH' (>= 0.05), or 'NA'."""
    depth = compute_depth(ref_count, alt_count)
    alt_n = to_int(alt_count)
    if depth is None or alt_n is None or depth <= 0:
        return "NA"
    return "LOW" if Fraction(alt_n, depth) < VAF_LOW_BAND_CEILING else "HIGH"


# --------------------------------------------------------------------------- #
# Variant classification and tiering
# --------------------------------------------------------------------------- #
def is_nonsynonymous(variant_classification: object, record_type: str = RECORD_SNV_INDEL) -> bool:
    if record_type == RECORD_FUSION:
        return True
    if record_type == RECORD_PGX:
        return False
    if is_missing(variant_classification):
        return False
    return str(variant_classification).strip() in NONSYNONYMOUS_CLASSES


def protein_start_codon(hgvsp_short: object) -> Optional[int]:
    """First codon number in an HGVSp_Short string (e.g. p.E746_A750del -> 746)."""
    if is_missing(hgvsp_short):
        return None
    match = _PROTEIN_CODON_RE.match(str(hgvsp_short).strip())
    return int(match.group(1)) if match else None


def is_egfr_exon19_deletion(gene: object, variant_classification: object, hgvsp_short: object) -> bool:
    """In-frame deletion / delins whose first codon lies in EGFR exon 19 (Q9)."""
    if is_missing(gene) or str(gene).strip().upper() != "EGFR":
        return False
    if is_missing(variant_classification) or str(variant_classification).strip() not in _INFRAME_CLASSES:
        return False
    if is_missing(hgvsp_short) or "del" not in str(hgvsp_short):
        return False
    codon = protein_start_codon(hgvsp_short)
    if codon is None:
        return False
    low, high = EGFR_EXON19_CODON_RANGE
    return low <= codon <= high


def variant_tier(
    gene: object,
    hgvsp_short: object,
    variant_classification: object,
    record_type: str,
    qc_flag: str,
) -> str:
    """Tier for one variant record: 'I', 'II', 'III', 'NONE', or 'NA' (PGx rows)."""
    if record_type == RECORD_PGX:
        return TIER_NA
    if qc_flag != QC_PASS:
        return TIER_NONE

    gene_norm = "" if is_missing(gene) else str(gene).strip().upper()

    if record_type == RECORD_FUSION:
        return TIER_I if gene_norm in TIER_I_FUSION_GENES else TIER_III

    if not is_nonsynonymous(variant_classification, record_type):
        return TIER_NONE

    change = (gene_norm, "" if is_missing(hgvsp_short) else str(hgvsp_short).strip())
    if change in TIER_I_PROTEIN_CHANGES or is_egfr_exon19_deletion(
        gene_norm, variant_classification, hgvsp_short
    ):
        return TIER_I
    if change in TIER_II_PROTEIN_CHANGES:
        return TIER_II
    return TIER_III


def highest_tier(tiers: Iterable[object]) -> str:
    """Highest tier across records; 'NA'/missing entries are ignored."""
    best = TIER_NONE
    for tier in tiers:
        if is_missing(tier) or tier == TIER_NA:
            continue
        if tier not in TIER_RANK:
            raise ValueError(f"Unknown tier value: {tier!r}")
        if TIER_RANK[tier] > TIER_RANK[best]:
            best = tier  # type: ignore[assignment]
    return best


# --------------------------------------------------------------------------- #
# PGx
# --------------------------------------------------------------------------- #
def pgx_flag(gene: object, phenotype: object, record_type: str) -> str:
    """CHEMO_TOXICITY_HIGH_RISK only for DPYD/UGT1A1 Poor Metabolizers (Q4)."""
    if record_type != RECORD_PGX:
        return PGX_FLAG_NA
    if is_missing(gene) or is_missing(phenotype):
        return PGX_FLAG_NONE
    gene_norm = str(gene).strip().upper()
    phenotype_norm = " ".join(str(phenotype).split()).casefold()
    if gene_norm in PGX_GENES and phenotype_norm == PGX_POOR_METABOLIZER.casefold():
        return PGX_FLAG_HIGH_RISK
    return PGX_FLAG_NONE
