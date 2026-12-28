"""Tests for the 25-patient toy fixture, its generator, and scripts/tier_rules.py.

The fixture's ``expected_*`` columns are an oracle that is independent of
tier_rules.py; these tests are the only consumers of those columns.
"""

from __future__ import annotations

import csv
import importlib.util
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import tier_rules as tr  # noqa: E402


def _load_script(module_name: str, filename: str):
    spec = importlib.util.spec_from_file_location(module_name, SCRIPTS / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


gen = _load_script("make_toy_data", "00_make_toy_data.py")


def read_tsv(path: Path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames), list(reader)


@pytest.fixture(scope="module")
def toy(tmp_path_factory):
    out_dir = tmp_path_factory.mktemp("toy")
    gen.write_fixture(out_dir)
    mut_cols, muts = read_tsv(out_dir / "toy_mutations.tsv")
    clin_cols, clin = read_tsv(out_dir / "toy_clinical.tsv")
    sample_to_patient = {row["SAMPLE_ID"]: row["PATIENT_ID"] for row in clin}
    by_patient = defaultdict(list)
    for row in muts:
        by_patient[sample_to_patient[row["Tumor_Sample_Barcode"]]].append(row)
    return {
        "dir": out_dir,
        "mut_cols": mut_cols,
        "muts": muts,
        "clin_cols": clin_cols,
        "clin": clin,
        "by_patient": by_patient,
        "sample_to_patient": sample_to_patient,
    }


def patient_rows(toy, number: int):
    return toy["by_patient"].get(f"TOY_P{number:03d}", [])


def somatic_rows(toy, number: int):
    return [r for r in patient_rows(toy, number) if r["record_type"] != tr.RECORD_PGX]


# --------------------------------------------------------------------------- #
# Generator: determinism and file format
# --------------------------------------------------------------------------- #
def test_generator_is_deterministic():
    assert gen.render_fixture() == gen.render_fixture()


def test_files_are_lf_utf8_with_trailing_newline(toy):
    for name in ("toy_mutations.tsv", "toy_clinical.tsv"):
        raw = (toy["dir"] / name).read_bytes()
        assert b"\r" not in raw
        assert raw.endswith(b"\n") and not raw.endswith(b"\n\n")
        raw.decode("utf-8")


def test_written_files_match_render(toy):
    rendered = gen.render_fixture()
    for name, text in rendered.items():
        assert (toy["dir"] / name).read_bytes() == text.encode("utf-8")


def test_check_fixture_detects_drift(toy, tmp_path):
    gen.write_fixture(tmp_path)
    assert gen.check_fixture(tmp_path) == []
    (tmp_path / "toy_clinical.tsv").write_text("tampered\n", encoding="utf-8")
    assert len(gen.check_fixture(tmp_path)) == 1
    assert gen.check_fixture(tmp_path / "missing_dir")  # both files missing


def test_committed_toy_files_match_generator_if_present():
    toy_dir = ROOT / "data" / "toy"
    if not (toy_dir / "toy_mutations.tsv").exists():
        pytest.skip("data/toy not generated yet")
    assert gen.check_fixture(toy_dir) == []


def test_main_writes_files_and_decisions_idempotently(tmp_path):
    decisions = tmp_path / "DECISIONS.md"
    args = ["--out-dir", str(tmp_path / "toy"), "--decisions", str(decisions)]
    assert gen.main(args) == 0
    first = decisions.read_text(encoding="utf-8")
    assert "[00-1]" in first and "[00-5]" in first
    assert gen.main(args) == 0
    assert decisions.read_text(encoding="utf-8") == first  # no duplicate entries
    assert gen.main(["--out-dir", str(tmp_path / "toy"), "--check"]) == 0


# --------------------------------------------------------------------------- #
# Schema
# --------------------------------------------------------------------------- #
def test_column_schemas_match_plan(toy):
    assert toy["mut_cols"] == gen.MUTATION_COLUMNS
    assert toy["clin_cols"] == gen.CLINICAL_COLUMNS
    assert len(toy["mut_cols"]) == 21
    assert len(toy["clin_cols"]) == 11


def test_row_and_patient_counts(toy):
    muts, clin = toy["muts"], toy["clin"]
    assert len(muts) == 32
    assert Counter(r["record_type"] for r in muts) == {
        tr.RECORD_SNV_INDEL: 25,
        tr.RECORD_FUSION: 2,
        tr.RECORD_PGX: 5,
    }
    assert len(clin) == 26
    assert len({r["PATIENT_ID"] for r in clin}) == 25
    assert {r["PATIENT_ID"] for r in clin} == {f"TOY_P{i:03d}" for i in range(1, 26)}


def test_no_empty_cells_and_enums_valid(toy):
    for row in toy["muts"] + toy["clin"]:
        assert all(value != "" for value in row.values())
    assert {r["record_type"] for r in toy["muts"]} <= set(tr.RECORD_TYPES)
    assert {r["Variant_Type"] for r in toy["muts"]} <= {"SNP", "DEL", "INS", "DNP", "FUSION", "NA"}
    assert {r["pgx_phenotype"] for r in toy["muts"]} <= {
        "Poor Metabolizer",
        "Intermediate Metabolizer",
        "Normal Metabolizer",
        "NA",
    }
    assert {r["expected_qc_flag"] for r in toy["muts"]} <= {"PASS", "LOW_CONFIDENCE_FILTERED", "NA"}
    assert {r["expected_variant_tier"] for r in toy["muts"]} <= {"I", "II", "III", "NONE", "NA"}
    assert {r["expected_in_km"] for r in toy["clin"]} <= {"True", "False"}
    assert {r["OS_STATUS"] for r in toy["clin"]} <= {"0:LIVING", "1:DECEASED"}


def test_rows_are_sorted_deterministically(toy):
    keys = [gen._mutation_sort_key(r) for r in toy["muts"]]
    assert keys == sorted(keys)
    clin_keys = [(r["PATIENT_ID"], r["SAMPLE_ID"]) for r in toy["clin"]]
    assert clin_keys == sorted(clin_keys)


# --------------------------------------------------------------------------- #
# Coordinates and build integrity
# --------------------------------------------------------------------------- #
def test_all_real_coordinate_rows_are_grch37_without_chr_prefix(toy):
    for row in toy["muts"]:
        if row["record_type"] == tr.RECORD_PGX:
            assert row["NCBI_Build"] == "NA"
            assert row["Chromosome"] == "NA" and row["Start_Position"] == "NA"
            continue
        assert tr.normalize_build(row["NCBI_Build"]) == "GRCh37"
        assert row["Chromosome"] in {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
        assert not row["Chromosome"].lower().startswith("chr")


def test_allele_and_position_consistency(toy):
    for row in toy["muts"]:
        if row["record_type"] != tr.RECORD_SNV_INDEL:
            continue
        start, end = int(row["Start_Position"]), int(row["End_Position"])
        ref, alt = row["Reference_Allele"], row["Tumor_Seq_Allele2"]
        assert start <= end
        if row["Variant_Type"] == "SNP":
            assert start == end and len(ref) == len(alt) == 1 and ref != alt
            assert set(ref + alt) <= set("ACGT")
        elif row["Variant_Type"] == "DEL":
            assert alt == "-" and len(ref) == end - start + 1
            assert set(ref) <= set("ACGT")
            assert len(ref) % 3 == 0 if row["Variant_Classification"] == "In_Frame_Del" else True


def test_no_duplicate_variant_rows(toy):
    keys = [
        (r["Tumor_Sample_Barcode"], r["Chromosome"], r["Start_Position"], r["Reference_Allele"],
         r["Tumor_Seq_Allele2"], r["Hugo_Symbol"], r["record_type"])
        for r in toy["muts"]
    ]
    assert len(keys) == len(set(keys))


def test_every_mutation_sample_is_in_clinical_and_pgx_fields_confined(toy):
    clinical_samples = {r["SAMPLE_ID"] for r in toy["clin"]}
    for row in toy["muts"]:
        assert row["Tumor_Sample_Barcode"] in clinical_samples
        is_pgx = row["record_type"] == tr.RECORD_PGX
        assert (row["pgx_diplotype"] != "NA") == is_pgx
        assert (row["pgx_phenotype"] != "NA") == is_pgx
        assert (row["sv_partner_gene"] != "NA") == (row["record_type"] == tr.RECORD_FUSION)
        if is_pgx:
            assert row["Hugo_Symbol"] in tr.PGX_GENES


def test_multi_sample_patient_and_empty_patient(toy):
    p25_samples = [r["SAMPLE_ID"] for r in toy["clin"] if r["PATIENT_ID"] == "TOY_P025"]
    assert p25_samples == ["TOY_P025_T01", "TOY_P025_T02"]
    assert {r["SAMPLE_TYPE"] for r in toy["clin"] if r["PATIENT_ID"] == "TOY_P025"} == {"Primary", "Metastasis"}
    assert Counter(r["Tumor_Sample_Barcode"] for r in patient_rows(toy, 25)) == {
        "TOY_P025_T01": 1,
        "TOY_P025_T02": 2,
    }
    assert patient_rows(toy, 20) == []


# --------------------------------------------------------------------------- #
# Threshold boundary cases (exact arithmetic)
# --------------------------------------------------------------------------- #
def _counts(row):
    return int(row["t_ref_count"]), int(row["t_alt_count"])


@pytest.mark.parametrize(
    "patient, depth, alt, qc, tier",
    [
        (12, 1000, 50, "PASS", "II"),  # VAF exactly 0.05
        (13, 5000, 20, "LOW_CONFIDENCE_FILTERED", "NONE"),  # VAF 0.004
        (14, 99, 30, "LOW_CONFIDENCE_FILTERED", "NONE"),  # depth 99
        (15, 200, 1, "PASS", "II"),  # VAF exactly 0.005
        (16, 100, 30, "PASS", "I"),  # depth exactly 100
        (7, 2000, 40, "PASS", "I"),  # low-VAF Tier I stays Tier I
        (11, 1000, 49, "PASS", "II"),  # VAF 0.049
    ],
)
def test_boundary_patients(toy, patient, depth, alt, qc, tier):
    (row,) = somatic_rows(toy, patient)
    ref_n, alt_n = _counts(row)
    assert (ref_n + alt_n, alt_n) == (depth, alt)
    assert row["expected_qc_flag"] == qc and row["expected_variant_tier"] == tier
    assert tr.qc_assess(ref_n, alt_n)[0] == qc


def test_vaf_band_at_0_05_boundary(toy):
    (row,) = somatic_rows(toy, 12)
    assert tr.vaf_band(*_counts(row)) == "HIGH"
    (row,) = somatic_rows(toy, 11)
    assert tr.vaf_band(*_counts(row)) == "LOW"


# --------------------------------------------------------------------------- #
# Oracle vs. tier_rules
# --------------------------------------------------------------------------- #
def test_row_level_oracle_matches_tier_rules(toy):
    for row in toy["muts"]:
        rtype = row["record_type"]
        if rtype == tr.RECORD_PGX:
            assert row["expected_qc_flag"] == "NA"
            assert row["expected_variant_tier"] == "NA"
            assert tr.pgx_flag(row["Hugo_Symbol"], row["pgx_phenotype"], rtype) == row["expected_pgx_flag"]
            continue
        assert row["expected_pgx_flag"] == "NA"
        qc, _reason = tr.qc_assess(row["t_ref_count"], row["t_alt_count"], rtype)
        assert qc == row["expected_qc_flag"], row
        tier = tr.variant_tier(
            row["Hugo_Symbol"], row["HGVSp_Short"], row["Variant_Classification"], rtype, qc
        )
        assert tier == row["expected_variant_tier"], row


def test_patient_level_oracle_matches_tier_rules(toy):
    clinical_by_patient = defaultdict(list)
    for row in toy["clin"]:
        clinical_by_patient[row["PATIENT_ID"]].append(row)
    for patient_id, clin_rows in clinical_by_patient.items():
        # patient-level oracle must be consistent across the patient's samples
        assert len({r["expected_highest_tier"] for r in clin_rows}) == 1
        assert len({r["expected_pgx_flag"] for r in clin_rows}) == 1
        assert len({(r["OS_STATUS"], r["OS_MONTHS"]) for r in clin_rows}) == 1

        rows = toy["by_patient"].get(patient_id, [])
        computed_tier = tr.highest_tier(
            tr.variant_tier(
                r["Hugo_Symbol"], r["HGVSp_Short"], r["Variant_Classification"], r["record_type"],
                tr.qc_assess(r["t_ref_count"], r["t_alt_count"], r["record_type"])[0],
            )
            for r in rows
        )
        assert computed_tier == clin_rows[0]["expected_highest_tier"], patient_id
        flags = {tr.pgx_flag(r["Hugo_Symbol"], r["pgx_phenotype"], r["record_type"]) for r in rows}
        computed_flag = tr.PGX_FLAG_HIGH_RISK if tr.PGX_FLAG_HIGH_RISK in flags else tr.PGX_FLAG_NONE
        assert computed_flag == clin_rows[0]["expected_pgx_flag"], patient_id


def test_patient_tier_distribution(toy):
    per_patient = {}
    for row in toy["clin"]:
        per_patient[row["PATIENT_ID"]] = row["expected_highest_tier"]
    assert Counter(per_patient.values()) == {"I": 12, "II": 6, "III": 3, "NONE": 4}

    def ids(*numbers):
        return {f"TOY_P{n:03d}" for n in numbers}

    assert {p for p, t in per_patient.items() if t == "I"} == ids(1, 2, 3, 4, 5, 6, 7, 8, 16, 21, 24, 25)
    assert {p for p, t in per_patient.items() if t == "II"} == ids(9, 10, 11, 12, 15, 22)
    assert {p for p, t in per_patient.items() if t == "III"} == ids(17, 18, 23)
    assert {p for p, t in per_patient.items() if t == "NONE"} == ids(13, 14, 19, 20)


def test_pgx_flagged_patients(toy):
    flagged = {r["PATIENT_ID"] for r in toy["clin"] if r["expected_pgx_flag"] == "CHEMO_TOXICITY_HIGH_RISK"}
    assert flagged == {"TOY_P021", "TOY_P022"}
    # Intermediate (P023) and normal (P024) metabolizers must not flag (Q4).
    for number in (23, 24):
        for row in patient_rows(toy, number):
            if row["record_type"] == tr.RECORD_PGX:
                assert row["expected_pgx_flag"] == "NONE"


def test_specific_clinical_cases(toy):
    p008 = [(r["HGVSp_Short"], r["expected_variant_tier"]) for r in somatic_rows(toy, 8)]
    assert sorted(p008) == [("p.L858R", "I"), ("p.T790M", "II")]
    (p019,) = somatic_rows(toy, 19)
    assert p019["Variant_Classification"] == "Silent" and p019["expected_variant_tier"] == "NONE"
    fusions = {r["Hugo_Symbol"]: r["sv_partner_gene"] for r in toy["muts"] if r["record_type"] == tr.RECORD_FUSION}
    assert fusions == {"ALK": "EML4", "ROS1": "CD74"}
    p025_t2 = [r for r in somatic_rows(toy, 25) if r["Tumor_Sample_Barcode"].endswith("T02")]
    assert sorted(r["expected_variant_tier"] for r in p025_t2) == ["I", "II"]


# --------------------------------------------------------------------------- #
# Survival edge cases
# --------------------------------------------------------------------------- #
def _km_eligible(row) -> bool:
    if tr.is_missing(row["OS_MONTHS"]):
        return False
    try:
        return float(row["OS_MONTHS"]) >= 0
    except ValueError:
        return False


def test_survival_edge_cases_and_km_population(toy):
    patients = {}
    for row in toy["clin"]:
        patients.setdefault(row["PATIENT_ID"], row)
    by_id = {pid: row for pid, row in patients.items()}

    assert by_id["TOY_P018"]["OS_MONTHS"] == "NA"
    assert by_id["TOY_P019"]["OS_MONTHS"] == "-1"
    assert by_id["TOY_P024"]["OS_MONTHS"] == "0.0"

    for pid, row in by_id.items():
        assert (row["expected_in_km"] == "True") == _km_eligible(row), pid
    excluded = sorted(pid for pid, row in by_id.items() if row["expected_in_km"] == "False")
    assert excluded == ["TOY_P018", "TOY_P019"]

    def group(tier):
        return {"I": "Tier I", "II": "Tier II"}.get(tier, "Tier III / None")

    sizes = Counter(group(r["expected_highest_tier"]) for r in by_id.values() if r["expected_in_km"] == "True")
    assert sizes == {"Tier I": 12, "Tier II": 6, "Tier III / None": 5}
    assert sum(sizes.values()) == 23
    assert min(sizes.values()) >= 5  # default --min-group-n


def test_every_km_group_has_events_and_censoring(toy):
    def group(tier):
        return {"I": "Tier I", "II": "Tier II"}.get(tier, "Tier III / None")

    events = defaultdict(Counter)
    seen = set()
    for row in toy["clin"]:
        if row["PATIENT_ID"] in seen or row["expected_in_km"] != "True":
            continue
        seen.add(row["PATIENT_ID"])
        events[group(row["expected_highest_tier"])][row["OS_STATUS"]] += 1
    for name, counts in events.items():
        assert counts["1:DECEASED"] >= 1 and counts["0:LIVING"] >= 1, name


# --------------------------------------------------------------------------- #
# tier_rules unit tests
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize(
    "ref_n, alt_n, expected",
    [
        (199, 1, ("PASS", "OK")),  # VAF 0.005, depth 200
        (999, 4, ("LOW_CONFIDENCE_FILTERED", "VAF_BELOW_0.005")),  # 4/1003 < 0.005
        (70, 30, ("PASS", "OK")),  # depth 100
        (69, 30, ("LOW_CONFIDENCE_FILTERED", "DEPTH_BELOW_100")),  # depth 99
        (98, 1, ("LOW_CONFIDENCE_FILTERED", "DEPTH_BELOW_100")),  # depth 99, VAF ~0.0101
        (99, 0, ("LOW_CONFIDENCE_FILTERED", "DEPTH_BELOW_100;VAF_BELOW_0.005")),
        (0, 0, ("LOW_CONFIDENCE_FILTERED", "MISSING_COUNTS")),
        ("NA", 10, ("LOW_CONFIDENCE_FILTERED", "MISSING_COUNTS")),
        (None, None, ("LOW_CONFIDENCE_FILTERED", "MISSING_COUNTS")),
        (-5, 10, ("LOW_CONFIDENCE_FILTERED", "MISSING_COUNTS")),
        ("1000", "320", ("PASS", "OK")),
        (1000.0, 320.0, ("PASS", "OK")),
    ],
)
def test_qc_assess_somatic(ref_n, alt_n, expected):
    assert tr.qc_assess(ref_n, alt_n) == expected


def test_qc_assess_fusion_and_pgx():
    assert tr.qc_assess("NA", "NA", tr.RECORD_FUSION) == ("PASS", "FUSION_NO_COUNTS")
    assert tr.qc_assess(50, 1, tr.RECORD_FUSION)[0] == "LOW_CONFIDENCE_FILTERED"  # counts present -> filter applies
    assert tr.qc_assess("NA", "NA", tr.RECORD_PGX) == ("NA", "NOT_APPLICABLE")


def test_compute_depth_and_vaf():
    assert tr.compute_depth(970, 30) == 1000
    assert tr.compute_vaf(970, 30) == pytest.approx(0.03)
    assert tr.compute_vaf(0, 0) is None
    assert tr.compute_vaf("NA", 5) is None
    assert tr.compute_depth("x", 5) is None


@pytest.mark.parametrize("value", ["GRCh37", "grch37", "hg19", "HG19", " GRCh37 "])
def test_normalize_build_accepts_hg19(value):
    assert tr.normalize_build(value) == "GRCh37"


@pytest.mark.parametrize("value", ["GRCh38", "hg38", "NA", None, ""])
def test_normalize_build_rejects_others(value):
    with pytest.raises(ValueError):
        tr.normalize_build(value)


@pytest.mark.parametrize(
    "gene, vclass, hgvsp, expected",
    [
        ("EGFR", "In_Frame_Del", "p.E746_A750del", True),
        ("EGFR", "In_Frame_Del", "p.L747_P753delinsS", True),
        ("EGFR", "In_Frame_Ins", "p.S752_I759delinsA", True),
        ("EGFR", "In_Frame_Del", "p.L729_E730del", True),  # lower codon edge
        ("EGFR", "In_Frame_Del", "p.A761_E762del", True),  # upper codon edge
        ("EGFR", "In_Frame_Del", "p.D770_N771del", False),  # exon 20 region
        ("EGFR", "In_Frame_Del", "p.G719_S720del", False),  # below range
        ("EGFR", "In_Frame_Ins", "p.D770_N771insG", False),  # insertion
        ("EGFR", "Frame_Shift_Del", "p.E746fs", False),
        ("KRAS", "In_Frame_Del", "p.E746_A750del", False),
        ("EGFR", "In_Frame_Del", "NA", False),
    ],
)
def test_is_egfr_exon19_deletion(gene, vclass, hgvsp, expected):
    assert tr.is_egfr_exon19_deletion(gene, vclass, hgvsp) is expected


@pytest.mark.parametrize(
    "gene, hgvsp, vclass, rtype, qc, expected",
    [
        ("EGFR", "p.L858R", "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "I"),
        ("EGFR", "p.E746_A750del", "In_Frame_Del", tr.RECORD_SNV_INDEL, "PASS", "I"),
        ("KRAS", "p.G12C", "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "I"),
        ("BRAF", "p.V600E", "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "I"),
        ("ALK", "NA", "Fusion", tr.RECORD_FUSION, "PASS", "I"),
        ("ROS1", "NA", "Fusion", tr.RECORD_FUSION, "PASS", "I"),
        ("RET", "NA", "Fusion", tr.RECORD_FUSION, "PASS", "III"),
        ("EGFR", "p.T790M", "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "II"),
        ("EGFR", "p.C797S", "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "II"),
        ("KRAS", "p.G12D", "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "II"),
        ("TP53", "p.R175H", "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "III"),
        ("STK11", "p.Q37*", "Nonsense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "III"),
        ("EGFR", "p.Q787Q", "Silent", tr.RECORD_SNV_INDEL, "PASS", "NONE"),
        ("EGFR", "p.L858R", "Missense_Mutation", tr.RECORD_SNV_INDEL, "LOW_CONFIDENCE_FILTERED", "NONE"),
        ("ALK", "NA", "Fusion", tr.RECORD_FUSION, "LOW_CONFIDENCE_FILTERED", "NONE"),
        ("DPYD", "NA", "NA", tr.RECORD_PGX, "NA", "NA"),
        ("EGFR", "p.T790A", "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "III"),
        ("egfr", "p.L858R", "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS", "I"),
    ],
)
def test_variant_tier(gene, hgvsp, vclass, rtype, qc, expected):
    assert tr.variant_tier(gene, hgvsp, vclass, rtype, qc) == expected


def test_highest_tier_ordering_and_edge_cases():
    assert tr.highest_tier([]) == "NONE"
    assert tr.highest_tier(["NONE", "III"]) == "III"
    assert tr.highest_tier(["III", "II", "NONE"]) == "II"
    assert tr.highest_tier(["II", "I", "III"]) == "I"
    assert tr.highest_tier(["NA", "NA"]) == "NONE"
    with pytest.raises(ValueError):
        tr.highest_tier(["IV"])


@pytest.mark.parametrize(
    "gene, phenotype, rtype, expected",
    [
        ("DPYD", "Poor Metabolizer", tr.RECORD_PGX, "CHEMO_TOXICITY_HIGH_RISK"),
        ("UGT1A1", "Poor Metabolizer", tr.RECORD_PGX, "CHEMO_TOXICITY_HIGH_RISK"),
        ("dpyd", "poor  metabolizer", tr.RECORD_PGX, "CHEMO_TOXICITY_HIGH_RISK"),
        ("DPYD", "Intermediate Metabolizer", tr.RECORD_PGX, "NONE"),
        ("DPYD", "Normal Metabolizer", tr.RECORD_PGX, "NONE"),
        ("CYP2D6", "Poor Metabolizer", tr.RECORD_PGX, "NONE"),
        ("DPYD", "NA", tr.RECORD_PGX, "NONE"),
        ("DPYD", "Poor Metabolizer", tr.RECORD_SNV_INDEL, "NA"),
    ],
)
def test_pgx_flag(gene, phenotype, rtype, expected):
    assert tr.pgx_flag(gene, phenotype, rtype) == expected


def test_nonsynonymous_classification():
    for vclass in tr.NONSYNONYMOUS_CLASSES:
        assert tr.is_nonsynonymous(vclass)
    for vclass in ("Silent", "Intron", "3'UTR", "5'Flank", "NA", None):
        assert not tr.is_nonsynonymous(vclass)
    assert tr.is_nonsynonymous("Fusion", tr.RECORD_FUSION)
    assert not tr.is_nonsynonymous("Missense_Mutation", tr.RECORD_PGX)


def test_tier_rules_does_not_read_oracle_columns():
    assert "expected_" not in (SCRIPTS / "tier_rules.py").read_text(encoding="utf-8")


# --------------------------------------------------------------------------- #
# hg19 verification logic (network mocked)
# --------------------------------------------------------------------------- #
def _fake_hit(row):
    identifier = gen.hgvs_id(row)
    start = int(row["Start_Position"])
    if row["Variant_Type"] == "SNP":
        vcf = {"position": str(start), "ref": row["Reference_Allele"], "alt": row["Tumor_Seq_Allele2"]}
    else:
        vcf = {"position": str(start - 1), "ref": "A" + row["Reference_Allele"], "alt": "A"}
    return {"_id": identifier, "vcf": vcf}


def _fake_fetcher(rows, overrides=None, missing=()):
    table = {}
    for row in rows:
        identifier = gen.hgvs_id(row)
        if identifier is not None:
            table[identifier] = None if identifier in missing else _fake_hit(row)
    table.update(overrides or {})
    calls = []

    def fetch(identifier):
        calls.append(identifier)
        return table[identifier]

    fetch.calls = calls
    return fetch


def test_hgvs_id_construction():
    rows = {(r["Hugo_Symbol"], r["HGVSp_Short"]): r for r in gen.build_mutation_rows() if r["record_type"] == tr.RECORD_SNV_INDEL}
    assert gen.hgvs_id(rows[("EGFR", "p.L858R")]) == "chr7:g.55259515T>G"
    assert gen.hgvs_id(rows[("EGFR", "p.E746_A750del")]) == "chr7:g.55242465_55242479del"
    assert gen.hgvs_id(rows[("KRAS", "p.G12C")]) == "chr12:g.25398285C>A"
    fusion = next(r for r in gen.build_mutation_rows() if r["record_type"] == tr.RECORD_FUSION)
    assert gen.hgvs_id(fusion) is None


def test_verify_passes_and_second_run_is_offline(tmp_path):
    rows = gen.build_mutation_rows()
    cache = tmp_path / "cache" / "verify.json"
    fetch = _fake_fetcher(rows)
    result = gen.verify_hg19(rows, cache, fetch=fetch)
    unique_ids = {gen.hgvs_id(r) for r in rows} - {None}
    assert result.problems == [] and result.warnings == []
    assert result.n_ids == len(unique_ids) == result.n_fetched == len(fetch.calls)

    def exploding_fetch(_identifier):
        raise AssertionError("network call on cached rerun")

    again = gen.verify_hg19(rows, cache, fetch=exploding_fetch)
    assert again.problems == [] and again.n_fetched == 0


def test_verify_detects_ref_mismatch_and_id_mismatch(tmp_path):
    rows = gen.build_mutation_rows()
    l858r_id = "chr7:g.55259515T>G"
    bad_ref = {"_id": l858r_id, "vcf": {"position": "55259515", "ref": "A", "alt": "G"}}
    result = gen.verify_hg19(rows, tmp_path / "a.json", fetch=_fake_fetcher(rows, {l858r_id: bad_ref}))
    assert any("REF_MISMATCH" in p and l858r_id in p for p in result.problems)

    wrong_id = {"_id": "chr7:g.1A>T", "vcf": {"position": "1", "ref": "A", "alt": "T"}}
    result = gen.verify_hg19(rows, tmp_path / "b.json", fetch=_fake_fetcher(rows, {l858r_id: wrong_id}))
    assert any("ID_MISMATCH" in p for p in result.problems)


def test_verify_detects_deletion_ref_mismatch(tmp_path):
    rows = gen.build_mutation_rows()
    del_id = "chr7:g.55242465_55242479del"
    bad = {"_id": del_id, "vcf": {"position": "55242464", "ref": "AGGAATTAAGAGAAGT", "alt": "A"}}
    result = gen.verify_hg19(rows, tmp_path / "c.json", fetch=_fake_fetcher(rows, {del_id: bad}))
    assert any("REF_MISMATCH" in p and del_id in p for p in result.problems)


def test_verify_not_found_is_error_unless_allowed(tmp_path):
    rows = gen.build_mutation_rows()
    stk11_id = "chr19:g.1207020C>T"
    strict = gen.verify_hg19(rows, tmp_path / "d.json", fetch=_fake_fetcher(rows, missing={stk11_id}))
    assert any("NOT_FOUND" in p and stk11_id in p for p in strict.problems)
    lenient = gen.verify_hg19(
        rows, tmp_path / "e.json", allow_unverified=True, fetch=_fake_fetcher(rows, missing={stk11_id})
    )
    assert lenient.problems == [] and any(stk11_id in w for w in lenient.warnings)


def test_main_verify_failure_writes_nothing(tmp_path, monkeypatch):
    rows = gen.build_mutation_rows()
    l858r_id = "chr7:g.55259515T>G"
    bad = {"_id": l858r_id, "vcf": {"position": "55259515", "ref": "C", "alt": "G"}}
    monkeypatch.setattr(gen, "fetch_myvariant", _fake_fetcher(rows, {l858r_id: bad}))
    out_dir = tmp_path / "toy"
    code = gen.main(
        ["--out-dir", str(out_dir), "--cache-dir", str(tmp_path / "cache"), "--no-decisions", "--verify-hg19"]
    )
    assert code == 2
    assert not (out_dir / "toy_mutations.tsv").exists()


def test_main_verify_success_writes_files_and_logs_decision(tmp_path, monkeypatch):
    rows = gen.build_mutation_rows()
    monkeypatch.setattr(gen, "fetch_myvariant", _fake_fetcher(rows))
    out_dir, decisions = tmp_path / "toy", tmp_path / "DECISIONS.md"
    code = gen.main(
        ["--out-dir", str(out_dir), "--cache-dir", str(tmp_path / "cache"),
         "--decisions", str(decisions), "--verify-hg19"]
    )
    assert code == 0
    assert gen.check_fixture(out_dir) == []
    assert "[00-6]" in decisions.read_text(encoding="utf-8")
    assert (tmp_path / "cache" / gen.VERIFY_CACHE_NAME).exists()
