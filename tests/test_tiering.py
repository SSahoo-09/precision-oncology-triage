"""Tests for scripts/03_tier_variants.py (PLAN.md 4.1 input contract and Q1-Q6 rules).

The toy fixture's ``expected_*`` columns are an oracle written independently of
tier_rules.py; the end-to-end tests compare the pipeline output with them.
"""

from __future__ import annotations

import csv
import importlib.util
import sys
from collections import Counter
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
P = _load_script("parse_cbioportal", "01_parse_cbioportal.py")
A = _load_script("annotate_myvariant", "02_annotate_myvariant.py")
T = _load_script("tier_variants", "03_tier_variants.py")

SNV, FUSION, PGX = tr.RECORD_SNV_INDEL, tr.RECORD_FUSION, tr.RECORD_PGX
L858R_ID = "chr7:g.55259515T>G"


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames), list(reader)


def counts(depth, alt):
    return {"t_ref_count": str(depth - alt), "t_alt_count": str(alt), "t_depth": str(depth), "vaf": repr(alt / depth)}


def prow(**overrides):
    row = {c: "NA" for c in T.PARSED_COLUMNS}
    row.update(
        cohort="hybrid", data_origin="REAL", patient_id="P1", sample_id="S1", record_type=SNV, gene="EGFR",
        chrom="7", start="55259515", end="55259515", ref="T", alt="G", variant_type="SNP",
        variant_classification="Missense_Mutation", hgvsp_short="p.L858R", transcript_id="ENST1",
        ncbi_build="GRCh37", is_nonsynonymous="True", hgvs_g_hg19=L858R_ID,
    )
    row.update(counts(1000, 320))
    row.update(overrides)
    return row


def snv(gene, change, depth=1000, alt=300, start=100, classification="Missense_Mutation", **kw):
    return prow(gene=gene, hgvsp_short=change, start=str(start), end=str(start), hgvs_g_hg19=f"chr1:g.{start}A>C",
                ref="A", alt="C", chrom="1", variant_classification=classification,
                is_nonsynonymous=str(tr.is_nonsynonymous(classification)), **counts(depth, alt), **kw)


def fusion(gene="ALK", partner="EML4", **kw):
    row = prow(record_type=FUSION, gene=gene, sv_partner_gene=partner, chrom="2", start="NA", end="NA", ref="NA",
               alt="NA", variant_type="FUSION", variant_classification="Fusion", hgvsp_short="NA",
               transcript_id="NA", hgvs_g_hg19="NA", t_ref_count="NA", t_alt_count="NA", t_depth="NA", vaf="NA",
               is_nonsynonymous="True")
    row.update(kw)
    return row


def pgx(gene, diplotype, phenotype, **kw):
    row = prow(record_type=PGX, gene=gene, pgx_diplotype=diplotype, pgx_phenotype=phenotype, chrom="NA", start="NA",
               end="NA", ref="NA", alt="NA", variant_type="NA", variant_classification="NA", hgvsp_short="NA",
               transcript_id="NA", ncbi_build="NA", t_ref_count="NA", t_alt_count="NA", t_depth="NA", vaf="NA",
               is_nonsynonymous="False", hgvs_g_hg19="NA", data_origin="SYNTHETIC")
    row.update(kw)
    return row


def crow(patient_id, os_qc="OK", months="12.5", event="1"):
    return {"patient_id": patient_id, "n_samples": "1", "sample_ids": "S1", "sample_types": "Primary",
            "os_months": months, "os_status_raw": "1:DECEASED", "os_event": event, "os_qc": os_qc, "sex": "NA"}


def write_tables(tmp, variants, clinical=None, cohort="hybrid", annotations=None):
    tmp = Path(tmp)
    tmp.mkdir(parents=True, exist_ok=True)
    patients = clinical if clinical is not None else sorted({v["patient_id"] for v in variants if v["patient_id"] != "NA"})
    clinical_rows = [crow(p) if isinstance(p, str) else p for p in patients]
    (tmp / f"{cohort}_variants_parsed.tsv").write_bytes(P.render_tsv(P.VARIANT_COLUMNS, variants).encode("utf-8"))
    (tmp / f"{cohort}_clinical_parsed.tsv").write_bytes(P.render_tsv(P.CLINICAL_COLUMNS, clinical_rows).encode("utf-8"))
    if annotations is not None:
        (tmp / f"{cohort}_annotations_hg19.tsv").write_bytes(A.render_tsv(A.ANNOTATION_COLUMNS, annotations).encode("utf-8"))
    return tmp


def ann_row(hgvs, **overrides):
    row = {c: "NA" for c in A.ANNOTATION_COLUMNS}
    row.update(hgvs_g_hg19=hgvs, query_assembly="hg19", mv_found="True", mv_id=hgvs, build_check="OK",
               civic_evidence_n="0", civic_evidence_json="[]")
    row.update(overrides)
    return row


def run(tmp, variants, clinical=None, cohort="hybrid", annotations=None):
    write_tables(tmp, variants, clinical, cohort, annotations)
    return T.run_tiering(cohort, tmp)


def patient(result, patient_id):
    return next(p for p in result.patients if p["patient_id"] == patient_id)


def decision(result, topic, cohort="hybrid"):
    return dict(result.decisions)[f"03-{cohort}-{topic}"]


# --------------------------------------------------------------------------- #
# Toy fixture end to end
# --------------------------------------------------------------------------- #
L858R_ANNOTATIONS = {
    "dbsnp": {"rsid": "rs121434568"},
    "clinvar": {"variant_id": 16609, "rcv": [{"clinical_significance": "Pathogenic", "review_status": "single"}]},
    "civic": {"evidence_items": [{"id": 1, "evidence_level": "A", "drugs": [{"name": "Gefitinib"}]}]},
}


def _vcf_for(v):
    if v.variant_type.upper() == "DEL":
        return {"position": str(v.start - 1), "ref": "A" + v.ref, "alt": "A"}
    return {"position": str(v.start), "ref": v.ref, "alt": v.alt}


@pytest.fixture(scope="module")
def toy_env(tmp_path_factory):
    base = tmp_path_factory.mktemp("toy_tier")
    gen.write_fixture(base / "toy")
    tables = base / "tables"
    P.write_outputs(P.parse_cohort("toy", base / "toy"), "toy", tables)
    variants = A.load_query_variants(tables / "toy_variants_parsed.tsv")[0]
    ann_rows = []
    for hgvs in sorted(variants):
        hit = {"_id": hgvs, "vcf": _vcf_for(variants[hgvs])}
        if hgvs == L858R_ID:
            hit.update(L858R_ANNOTATIONS)
        ann_rows.append(A.annotation_row(variants[hgvs], hit))
    (tables / "toy_annotations_hg19.tsv").write_bytes(A.render_tsv(A.ANNOTATION_COLUMNS, ann_rows).encode("utf-8"))
    return {"base": base, "tables": tables, "raw_dir": base / "toy"}


@pytest.fixture(scope="module")
def toy_result(toy_env):
    return T.run_tiering("toy", toy_env["tables"])


def test_toy_output_schemas_and_sizes(toy_result):
    assert len(toy_result.variants) == 32 and len(toy_result.patients) == 25
    assert list(toy_result.variants[0]) == T.VARIANT_TIERED_COLUMNS and len(T.VARIANT_TIERED_COLUMNS) == 44
    assert list(toy_result.patients[0]) == T.PATIENT_TIER_COLUMNS
    assert T.PATIENT_TIER_COLUMNS == ["patient_id", "os_months", "os_event", "os_qc", "highest_tier",
                                      "n_variants_pass", "n_variants_filtered", "top_variant", "pgx_flag", "pgx_genes"]
    assert [p["patient_id"] for p in toy_result.patients] == [f"TOY_P{i:03d}" for i in range(1, 26)]


def test_toy_variant_rows_match_row_level_oracle(toy_env, toy_result):
    _cols, raw = read_tsv(toy_env["raw_dir"] / "toy_mutations.tsv")
    oracle = {(r["Tumor_Sample_Barcode"], r["Hugo_Symbol"], r["HGVSp_Short"], r["pgx_diplotype"]): r for r in raw}
    assert len(oracle) == 32
    for row in toy_result.variants:
        expected = oracle[(row["sample_id"], row["gene"], row["hgvsp_short"], row["pgx_diplotype"])]
        assert row["qc_flag"] == expected["expected_qc_flag"], row
        assert row["variant_tier"] == expected["expected_variant_tier"], row
        assert row["pgx_flag"] == expected["expected_pgx_flag"], row


def test_toy_patient_rows_match_patient_oracle(toy_env, toy_result):
    _cols, raw = read_tsv(toy_env["raw_dir"] / "toy_clinical.tsv")
    oracle = {r["PATIENT_ID"]: r for r in raw}
    for p in toy_result.patients:
        expected = oracle[p["patient_id"]]
        assert p["highest_tier"] == expected["expected_highest_tier"], p
        assert p["pgx_flag"] == expected["expected_pgx_flag"], p
        assert (p["os_qc"] in {"OK", "ZERO_MONTHS"}) == (expected["expected_in_km"] == "True"), p
    assert Counter(p["highest_tier"] for p in toy_result.patients) == {"I": 12, "II": 6, "III": 3, "NONE": 4}


EXPECTED_PATIENTS = {
    # id: (tier, n_pass, n_filtered, top_variant, pgx_flag, pgx_genes)
    1: ("I", 1, 0, "EGFR p.L858R", "NONE", "NA"),
    2: ("I", 1, 0, "EGFR p.E746_A750del", "NONE", "NA"),
    3: ("I", 1, 0, "KRAS p.G12C", "NONE", "NA"),
    4: ("I", 1, 0, "BRAF p.V600E", "NONE", "NA"),
    5: ("I", 1, 0, "ALK-EML4 fusion", "NONE", "NA"),
    6: ("I", 1, 0, "ROS1-CD74 fusion", "NONE", "NA"),
    7: ("I", 1, 0, "EGFR p.L858R", "NONE", "NA"),
    8: ("I", 2, 0, "EGFR p.L858R", "NONE", "NA"),
    9: ("II", 1, 0, "EGFR p.C797S", "NONE", "NA"),
    10: ("II", 1, 0, "KRAS p.G12D", "NONE", "NA"),
    11: ("II", 1, 0, "EGFR p.T790M", "NONE", "NA"),
    12: ("II", 1, 0, "EGFR p.T790M", "NONE", "NA"),
    13: ("NONE", 0, 1, "NA", "NONE", "NA"),
    14: ("NONE", 0, 1, "NA", "NONE", "NA"),
    15: ("II", 1, 0, "EGFR p.T790M", "NONE", "NA"),
    16: ("I", 1, 0, "KRAS p.G12C", "NONE", "NA"),
    17: ("III", 1, 0, "TP53 p.R175H", "NONE", "NA"),
    18: ("III", 1, 0, "STK11 p.Q37*", "NONE", "NA"),
    19: ("NONE", 0, 0, "NA", "NONE", "NA"),
    20: ("NONE", 0, 0, "NA", "NONE", "NA"),
    21: ("I", 1, 0, "EGFR p.L858R", "CHEMO_TOXICITY_HIGH_RISK", "DPYD"),
    22: ("II", 1, 0, "KRAS p.G12D", "CHEMO_TOXICITY_HIGH_RISK", "UGT1A1"),
    23: ("III", 1, 0, "TP53 p.R248Q", "NONE", "NA"),
    24: ("I", 1, 0, "BRAF p.V600E", "NONE", "NA"),
    25: ("I", 2, 0, "EGFR p.E746_A750del", "NONE", "NA"),
}


@pytest.mark.parametrize("number", sorted(EXPECTED_PATIENTS))
def test_toy_patient_details(toy_result, number):
    tier, n_pass, n_filtered, top, flag, genes = EXPECTED_PATIENTS[number]
    p = patient(toy_result, f"TOY_P{number:03d}")
    assert (p["highest_tier"], int(p["n_variants_pass"]), int(p["n_variants_filtered"]), p["top_variant"],
            p["pgx_flag"], p["pgx_genes"]) == (tier, n_pass, n_filtered, top, flag, genes)


def test_toy_survival_columns_are_copied_unchanged(toy_env, toy_result):
    _cols, clinical = read_tsv(toy_env["tables"] / "toy_clinical_parsed.tsv")
    by_id = {r["patient_id"]: r for r in clinical}
    for p in toy_result.patients:
        source = by_id[p["patient_id"]]
        assert (p["os_months"], p["os_event"], p["os_qc"]) == (source["os_months"], source["os_event"], source["os_qc"])
    assert patient(toy_result, "TOY_P024")["os_qc"] == "ZERO_MONTHS"
    assert patient(toy_result, "TOY_P018")["os_months"] == "NA"


def test_toy_km_population_for_the_r_script(toy_result):
    eligible = [p for p in toy_result.patients if p["os_qc"] in {"OK", "ZERO_MONTHS"}]
    group = {"I": "Tier I", "II": "Tier II"}
    sizes = Counter(group.get(p["highest_tier"], "Tier III / None") for p in eligible)
    assert sizes == {"Tier I": 12, "Tier II": 6, "Tier III / None": 5} and len(eligible) == 23
    assert {p["highest_tier"] for p in toy_result.patients} <= {"I", "II", "III", "NONE"}
    assert {p["os_event"] for p in toy_result.patients} <= {"0", "1", "NA"}


def test_toy_multi_sample_collapse(toy_result):
    p25 = [r for r in toy_result.variants if r["patient_id"] == "TOY_P025"]
    assert len(p25) == 3  # variant rows are not merged
    by_key = {(r["sample_id"], r["hgvsp_short"]): r["n_samples_with_variant"] for r in p25}
    assert by_key == {("TOY_P025_T01", "p.E746_A750del"): "2", ("TOY_P025_T02", "p.E746_A750del"): "2",
                      ("TOY_P025_T02", "p.T790M"): "1"}
    assert sum(1 for p in toy_result.patients if p["patient_id"] == "TOY_P025") == 1


def test_toy_row_fields(toy_result):
    rows = {(r["patient_id"], r["gene"], r["hgvsp_short"], r["pgx_diplotype"]): r for r in toy_result.variants}
    p7 = rows[("TOY_P007", "EGFR", "p.L858R", "NA")]
    assert (p7["variant_tier"], p7["vaf_band"], p7["qc_reason"]) == ("I", "LOW", "OK")
    assert rows[("TOY_P012", "EGFR", "p.T790M", "NA")]["vaf_band"] == "HIGH"  # exactly 0.05
    assert rows[("TOY_P011", "EGFR", "p.T790M", "NA")]["vaf_band"] == "LOW"
    assert rows[("TOY_P013", "EGFR", "p.L858R", "NA")]["qc_reason"] == "VAF_BELOW_0.005"
    assert rows[("TOY_P014", "KRAS", "p.G12C", "NA")]["qc_reason"] == "DEPTH_BELOW_100"
    assert rows[("TOY_P015", "EGFR", "p.T790M", "NA")]["qc_flag"] == "PASS"
    silent = rows[("TOY_P019", "EGFR", "p.Q787Q", "NA")]
    assert (silent["qc_flag"], silent["variant_tier"], silent["is_nonsynonymous"]) == ("PASS", "NONE", "False")
    fusion_row = rows[("TOY_P005", "ALK", "NA", "NA")]
    assert (fusion_row["qc_flag"], fusion_row["qc_reason"], fusion_row["variant_tier"], fusion_row["vaf_band"]) == (
        "PASS", "FUSION_NO_COUNTS", "I", "NA")
    pgx_row = rows[("TOY_P021", "DPYD", "NA", "*2A/*2A")]
    assert (pgx_row["qc_flag"], pgx_row["qc_reason"], pgx_row["variant_tier"], pgx_row["vaf_band"],
            pgx_row["pgx_flag"], pgx_row["n_samples_with_variant"]) == ("NA", "NOT_APPLICABLE", "NA", "NA",
                                                                        "CHEMO_TOXICITY_HIGH_RISK", "NA")
    assert rows[("TOY_P023", "DPYD", "NA", "*1/*2A")]["pgx_flag"] == "NONE"  # intermediate metabolizer (Q4)
    assert all(r["pgx_flag"] == "NA" for r in toy_result.variants if r["record_type"] != PGX)


def test_toy_annotation_columns_are_joined(toy_result):
    l858r = [r for r in toy_result.variants if r["hgvs_g_hg19"] == L858R_ID]
    assert len(l858r) == 5
    for r in l858r:
        assert (r["mv_found"], r["build_check"], r["dbsnp_rsid"], r["clinvar_variation_id"], r["clinvar_clinsig"],
                r["civic_evidence_n"]) == ("True", "OK", "rs121434568", "16609", "Pathogenic", "1")
    not_joined = [r for r in toy_result.variants if r["record_type"] != SNV]
    assert all(r[c] == "NA" for r in not_joined for c in T.ANNOTATION_CARRIED)
    silent = next(r for r in toy_result.variants if r["hgvsp_short"] == "p.Q787Q")
    assert silent["mv_found"] == "NA"  # synonymous variants are never queried
    assert sum(1 for r in toy_result.variants if r["mv_found"] != "NA") == 24


def test_toy_variants_keep_parsed_order(toy_env, toy_result):
    _cols, parsed = read_tsv(toy_env["tables"] / "toy_variants_parsed.tsv")
    assert [(r["sample_id"], r["gene"], r["hgvsp_short"], r["pgx_diplotype"]) for r in parsed] == [
        (r["sample_id"], r["gene"], r["hgvsp_short"], r["pgx_diplotype"]) for r in toy_result.variants]
    for original, tiered in zip(parsed, toy_result.variants):
        assert all(original[c] == tiered[c] for c in T.PARSED_COLUMNS)


def test_toy_decision_summaries(toy_result):
    rules = decision(toy_result, "rules", "toy")
    assert "VAF < 0.005 or depth < 100" in rules and "codons 729-761" in rules and "NOT yet confirmed" in rules
    variant_summary = decision(toy_result, "variant-summary", "toy")
    assert "32 variant row(s) (GERMLINE_PGX=5, SOMATIC_FUSION=2, SOMATIC_SNV_INDEL=25)" in variant_summary
    assert "somatic QC: PASS=25, LOW_CONFIDENCE_FILTERED=2" in variant_summary
    assert "filter reasons: DEPTH_BELOW_100=1, VAF_BELOW_0.005=1" in variant_summary
    assert "somatic row tiers: I=13, II=8, III=3, NONE=3 (Tier I via EGFR exon-19 rule: 3)" in variant_summary
    assert "data_origin: SYNTHETIC=32" in variant_summary
    assert "PGx rows: 5, flagged CHEMO_TOXICITY_HIGH_RISK: 2" in variant_summary
    patient_summary = decision(toy_result, "patient-summary", "toy")
    assert "25 patient(s); highest_tier: I=12, II=6, III=3, NONE=4" in patient_summary
    assert "patients with CHEMO_TOXICITY_HIGH_RISK: 2 (DPYD=1, UGT1A1=1)" in patient_summary
    assert "patients without variant rows: 1" in patient_summary
    assert "patients with LOW_CONFIDENCE_FILTERED-only variants: 2" in patient_summary
    assert ("Tier I variants (patients): EGFR p.L858R=4, BRAF p.V600E=2, EGFR p.E746_A750del=2, KRAS p.G12C=2, "
            "ALK-EML4 fusion=1, ROS1-CD74 fusion=1.") in patient_summary
    assert "Tier II variants (patients): EGFR p.T790M=5, KRAS p.G12D=2, EGFR p.C797S=1." in patient_summary
    collapse = decision(toy_result, "patient-collapse", "toy")
    assert "1 patient(s) have more than one sample with variants and 1 variant identit(ies)" in collapse
    assert "joined 10 annotation row(s) on hgvs_g_hg19 to 24 variant row(s)." == decision(toy_result, "annotation-join", "toy").split(": ", 1)[1]
    assert not toy_result.warnings and "03-toy-orphan-rows" not in dict(toy_result.decisions)


# --------------------------------------------------------------------------- #
# Collapse rules on synthetic scenarios
# --------------------------------------------------------------------------- #
def test_same_variant_on_two_transcripts_counts_once(tmp_path):
    rows = [prow(transcript_id="ENST1"), prow(transcript_id="ENST2")]
    result = run(tmp_path, rows)
    assert [r["n_samples_with_variant"] for r in result.variants] == ["1", "1"]
    p = patient(result, "P1")
    assert (p["n_variants_pass"], p["n_variants_filtered"], p["highest_tier"]) == ("1", "0", "I")


def test_variant_passing_in_one_sample_and_filtered_in_another(tmp_path):
    rows = [prow(sample_id="S1", **counts(1000, 300)), prow(sample_id="S2", **counts(5000, 10))]  # VAF 0.002
    result = run(tmp_path, rows)
    by_sample = {r["sample_id"]: r for r in result.variants}
    assert by_sample["S1"]["qc_flag"] == "PASS" and by_sample["S2"]["qc_flag"] == "LOW_CONFIDENCE_FILTERED"
    assert by_sample["S2"]["variant_tier"] == "NONE" and {r["n_samples_with_variant"] for r in result.variants} == {"2"}
    p = patient(result, "P1")
    assert (p["n_variants_pass"], p["n_variants_filtered"], p["highest_tier"], p["top_variant"]) == (
        "1", "0", "I", "EGFR p.L858R")


def test_variant_filtered_in_every_sample_is_counted_as_filtered(tmp_path):
    rows = [prow(sample_id="S1", **counts(5000, 10)), prow(sample_id="S2", **counts(99, 30))]
    p = patient(run(tmp_path, rows), "P1")
    assert (p["highest_tier"], p["n_variants_pass"], p["n_variants_filtered"], p["top_variant"]) == ("NONE", "0", "1", "NA")


def test_synonymous_variants_are_neither_pass_nor_counted_when_passing(tmp_path):
    rows = [snv("EGFR", "p.Q787Q", classification="Silent", start=5), snv("TP53", "p.R1H", start=6)]
    p = patient(run(tmp_path, rows), "P1")
    assert (p["highest_tier"], p["n_variants_pass"], p["n_variants_filtered"], p["top_variant"]) == ("III", "1", "0", "TP53 p.R1H")


def test_highest_tier_spans_samples_and_top_variant_prefers_more_samples(tmp_path):
    rows = [
        snv("KRAS", "p.G12C", start=10, alt=300, sample_id="S1"),
        snv("BRAF", "p.V600E", start=20, alt=100, sample_id="S1"),
        snv("BRAF", "p.V600E", start=20, alt=100, sample_id="S2"),
        snv("EGFR", "p.T790M", start=30, alt=30, sample_id="S2", depth=1000),
    ]
    p = patient(run(tmp_path, rows), "P1")
    assert p["highest_tier"] == "I" and p["top_variant"] == "BRAF p.V600E"  # two samples beat the higher VAF
    assert (p["n_variants_pass"], p["n_variants_filtered"]) == ("3", "0")


def test_top_variant_ties_break_on_vaf_then_label(tmp_path):
    higher_vaf = [snv("KRAS", "p.G12C", start=10, alt=200), snv("BRAF", "p.V600E", start=20, alt=400)]
    assert patient(run(tmp_path / "a", higher_vaf), "P1")["top_variant"] == "BRAF p.V600E"
    same_vaf = [snv("KRAS", "p.G12C", start=10, alt=300), snv("BRAF", "p.V600E", start=20, alt=300)]
    assert patient(run(tmp_path / "b", same_vaf), "P1")["top_variant"] == "BRAF p.V600E"  # label order
    with_fusion = [snv("KRAS", "p.G12C", start=10, alt=300), fusion("ALK", "EML4")]
    # a fusion has no VAF, so it loses a tie on sample count to a variant with a measured VAF
    assert patient(run(tmp_path / "c", with_fusion), "P1")["top_variant"] == "KRAS p.G12C"
    two_fusions = [fusion("ROS1", "CD74"), fusion("ALK", "EML4")]
    assert patient(run(tmp_path / "d", two_fusions), "P1")["top_variant"] == "ALK-EML4 fusion"  # then label order


def test_top_variant_is_restricted_to_the_highest_tier(tmp_path):
    rows = [snv("TP53", "p.R1H", start=1, alt=500), snv("EGFR", "p.T790M", start=2, alt=20)]
    p = patient(run(tmp_path, rows), "P1")
    assert (p["highest_tier"], p["top_variant"]) == ("II", "EGFR p.T790M")


def test_label_fallbacks_when_protein_change_is_missing(tmp_path):
    rows = [prow(hgvsp_short="NA", gene="TP53", hgvs_g_hg19="chr17:g.7578406C>T", start="7578406", ref="C", alt="T", chrom="17")]
    assert patient(run(tmp_path / "a", rows), "P1")["top_variant"] == "TP53 chr17:g.7578406C>T"
    rows = [prow(hgvsp_short="NA", gene="TP53", hgvs_g_hg19="NA", chrom="17", start="7578406")]
    assert patient(run(tmp_path / "b", rows), "P1")["top_variant"] == "TP53 chr17:7578406"


def test_patient_with_no_variant_rows_and_orphans(tmp_path):
    rows = [prow(patient_id="P1"), prow(patient_id="NA", sample_id="GHOST1"), prow(patient_id="NA", sample_id="GHOST2")]
    result = run(tmp_path, rows, clinical=["P1", "P2"])
    assert [p["patient_id"] for p in result.patients] == ["P1", "P2"]
    p2 = patient(result, "P2")
    assert (p2["highest_tier"], p2["n_variants_pass"], p2["n_variants_filtered"], p2["top_variant"], p2["pgx_flag"],
            p2["pgx_genes"]) == ("NONE", "0", "0", "NA", "NONE", "NA")
    orphan = [r for r in result.variants if r["patient_id"] == "NA"]
    assert len(orphan) == 2 and {r["n_samples_with_variant"] for r in orphan} == {"1"}  # per orphan sample
    assert orphan[0]["variant_tier"] == "I"
    assert "2 variant row(s) with patient_id NA (ORPHAN_SAMPLE)" in decision(result, "orphan-rows")


def test_pgx_collapse_across_samples_and_genes(tmp_path):
    rows = [
        pgx("DPYD", "*2A/*2A", "Poor Metabolizer", sample_id="S1"),
        pgx("DPYD", "*2A/*2A", "Poor Metabolizer", sample_id="S2"),
        pgx("UGT1A1", "*28/*28", "Poor Metabolizer"),
        pgx("DPYD", "*1/*2A", "Intermediate Metabolizer", patient_id="P2", sample_id="S3"),
        prow(patient_id="P3", sample_id="S4"),
    ]
    result = run(tmp_path, rows)
    assert (patient(result, "P1")["pgx_flag"], patient(result, "P1")["pgx_genes"]) == ("CHEMO_TOXICITY_HIGH_RISK", "DPYD;UGT1A1")
    assert (patient(result, "P2")["pgx_flag"], patient(result, "P2")["pgx_genes"]) == ("NONE", "NA")
    assert patient(result, "P3")["pgx_flag"] == "NONE"
    # a PGx-only patient has no somatic variants
    assert (patient(result, "P2")["highest_tier"], patient(result, "P2")["n_variants_pass"]) == ("NONE", "0")


# --------------------------------------------------------------------------- #
# QC, Q3 and Q6 behaviours
# --------------------------------------------------------------------------- #
def test_missing_counts_filter_snvs_but_not_fusions_without_counts(tmp_path):
    rows = [
        prow(t_ref_count="NA", t_alt_count="NA", t_depth="NA", vaf="NA"),
        fusion("ALK", "EML4", sample_id="S2", patient_id="P2"),
        fusion("ROS1", "CD74", sample_id="S3", patient_id="P3", t_ref_count="50", t_alt_count="1", t_depth="51", vaf="0.02"),
    ]
    result = run(tmp_path, rows)
    by_patient = {r["patient_id"]: r for r in result.variants}
    assert (by_patient["P1"]["qc_flag"], by_patient["P1"]["qc_reason"], by_patient["P1"]["variant_tier"]) == (
        "LOW_CONFIDENCE_FILTERED", "MISSING_COUNTS", "NONE")
    assert (by_patient["P2"]["qc_flag"], by_patient["P2"]["qc_reason"], by_patient["P2"]["variant_tier"]) == (
        "PASS", "FUSION_NO_COUNTS", "I")
    assert by_patient["P3"]["qc_flag"] == "LOW_CONFIDENCE_FILTERED" and by_patient["P3"]["variant_tier"] == "NONE"
    assert "MISSING_COUNTS=1" in decision(result, "variant-summary")


@pytest.mark.parametrize(
    "depth, alt, flag",
    [(1000, 5, "PASS"), (200, 1, "PASS"), (1000, 4, "LOW_CONFIDENCE_FILTERED"), (100, 30, "PASS"),
     (99, 30, "LOW_CONFIDENCE_FILTERED"), (99, 0, "LOW_CONFIDENCE_FILTERED"), (100, 0, "LOW_CONFIDENCE_FILTERED")],
)
def test_qc_boundaries_through_the_pipeline(tmp_path, depth, alt, flag):
    result = run(tmp_path, [prow(**counts(depth, alt))])
    assert result.variants[0]["qc_flag"] == flag


def test_tier_ii_has_no_upper_vaf_gate_and_low_vaf_tier_i_survives(tmp_path):
    rows = [snv("EGFR", "p.T790M", start=1, alt=400, patient_id="P1"),
            snv("EGFR", "p.L858R", start=2, depth=2000, alt=40, patient_id="P2")]
    result = run(tmp_path, rows)
    by_patient = {r["patient_id"]: r for r in result.variants}
    assert (by_patient["P1"]["variant_tier"], by_patient["P1"]["vaf_band"]) == ("II", "HIGH")
    assert (by_patient["P2"]["variant_tier"], by_patient["P2"]["vaf_band"]) == ("I", "LOW")


def test_hybrid_spike_ins_are_tiered_and_origin_counted(tmp_path):
    rows = [
        prow(patient_id="P1", sample_id="S1", data_origin="REAL"),
        snv("EGFR", "p.T790M", start=55249071, depth=2500, alt=30, patient_id="P1", sample_id="S1",
            data_origin="SYNTHETIC"),
        snv("EGFR", "p.C797S", start=55249092, depth=2500, alt=20, patient_id="P2", sample_id="S2",
            data_origin="SYNTHETIC"),
        pgx("DPYD", "*2A/*2A", "Poor Metabolizer", patient_id="P2", sample_id="S2"),
    ]
    result = run(tmp_path, rows)
    spike = {r["hgvsp_short"]: r for r in result.variants if r["data_origin"] == "SYNTHETIC" and r["record_type"] == SNV}
    assert (spike["p.T790M"]["variant_tier"], spike["p.T790M"]["vaf_band"]) == ("II", "LOW")
    assert (spike["p.C797S"]["variant_tier"], spike["p.C797S"]["qc_flag"]) == ("II", "PASS")
    assert patient(result, "P1")["highest_tier"] == "I" and patient(result, "P1")["n_variants_pass"] == "2"
    assert (patient(result, "P2")["highest_tier"], patient(result, "P2")["pgx_flag"]) == ("II", "CHEMO_TOXICITY_HIGH_RISK")
    assert "data_origin: REAL=1, SYNTHETIC=3" in decision(result, "variant-summary")


# --------------------------------------------------------------------------- #
# Annotation join
# --------------------------------------------------------------------------- #
def test_missing_annotation_file_warns_logs_and_continues(tmp_path):
    result = run(tmp_path, [prow()])
    assert all(r[c] == "NA" for r in result.variants for c in T.ANNOTATION_CARRIED)
    assert len(result.warnings) == 1 and "hybrid_annotations_hg19.tsv not found" in result.warnings[0]
    assert "tiering does not use annotations" in decision(result, "annotation-join")
    assert result.variants[0]["variant_tier"] == "I"


def test_stale_annotation_table_is_reported(tmp_path):
    rows = [prow(), snv("TP53", "p.R1H", start=6)]
    annotations = [ann_row(L858R_ID, clinvar_clinsig="Pathogenic"), ann_row("chr9:g.1A>T")]  # TP53 row missing, one extra
    result = run(tmp_path, rows, annotations=annotations)
    text = decision(result, "annotation-join")
    assert "1 queryable variant(s) have no annotation row (stale annotation table?), e.g. chr1:g.6A>C" in text
    assert "1 annotation row(s) match no variant in the parsed table, e.g. chr9:g.1A>T" in text
    assert len(result.warnings) == 2
    by_gene = {r["gene"]: r for r in result.variants}
    assert by_gene["EGFR"]["clinvar_clinsig"] == "Pathogenic" and by_gene["TP53"]["mv_found"] == "NA"


def test_annotation_errors(tmp_path):
    with pytest.raises(T.TieringError, match="query_assembly 'hg38' is not hg19"):
        run(tmp_path / "a", [prow()], annotations=[ann_row(L858R_ID, query_assembly="hg38")])
    with pytest.raises(T.TieringError, match="duplicate hgvs_g_hg19"):
        run(tmp_path / "b", [prow()], annotations=[ann_row(L858R_ID), ann_row(L858R_ID)])
    write_tables(tmp_path / "c", [prow()])
    (tmp_path / "c" / "hybrid_annotations_hg19.tsv").write_text("hgvs_g_hg19\tquery_assembly\n", encoding="utf-8")
    with pytest.raises(T.TieringError, match=r"hybrid_annotations_hg19\.tsv: missing required column\(s\): mv_found"):
        T.run_tiering("hybrid", tmp_path / "c")


# --------------------------------------------------------------------------- #
# Input validation
# --------------------------------------------------------------------------- #
def test_missing_tables_point_to_the_parser(tmp_path):
    with pytest.raises(T.TieringError, match=r"hybrid_variants_parsed\.tsv: not found; run 01_parse_cbioportal\.py"):
        T.run_tiering("hybrid", tmp_path)
    write_tables(tmp_path / "t", [prow()])
    (tmp_path / "t" / "hybrid_clinical_parsed.tsv").unlink()
    with pytest.raises(T.TieringError, match=r"hybrid_clinical_parsed\.tsv: not found"):
        T.run_tiering("hybrid", tmp_path / "t")


def test_missing_required_columns(tmp_path):
    write_tables(tmp_path / "a", [prow()])
    path = tmp_path / "a" / "hybrid_variants_parsed.tsv"
    lines = path.read_text(encoding="utf-8").splitlines()
    drop = lines[0].split("\t").index("t_alt_count")
    path.write_text("\n".join("\t".join(v for i, v in enumerate(l.split("\t")) if i != drop) for l in lines) + "\n",
                    encoding="utf-8")
    with pytest.raises(T.TieringError, match=r"hybrid_variants_parsed\.tsv: missing required column\(s\): t_alt_count"):
        T.run_tiering("hybrid", tmp_path / "a")
    write_tables(tmp_path / "b", [prow()])
    (tmp_path / "b" / "hybrid_clinical_parsed.tsv").write_text("patient_id\tos_months\n", encoding="utf-8")
    with pytest.raises(T.TieringError, match=r"missing required column\(s\): os_event, os_qc"):
        T.run_tiering("hybrid", tmp_path / "b")


def test_malformed_rows_and_unknown_record_type(tmp_path):
    write_tables(tmp_path / "a", [prow()])
    path = tmp_path / "a" / "hybrid_variants_parsed.tsv"
    path.write_text(path.read_text(encoding="utf-8").rstrip("\n") + "\tEXTRA\n", encoding="utf-8")
    with pytest.raises(T.TieringError, match="line 2: field count does not match the header"):
        T.run_tiering("hybrid", tmp_path / "a")
    with pytest.raises(T.TieringError, match="unknown record_type 'CNV'"):
        run(tmp_path / "b", [prow(record_type="CNV")])


def test_cohort_mismatch_unknown_patient_and_duplicate_clinical(tmp_path):
    with pytest.raises(T.TieringError, match="contains cohort 'toy'"):
        run(tmp_path / "a", [prow(cohort="toy")])
    with pytest.raises(T.TieringError, match="absent from the clinical table"):
        run(tmp_path / "b", [prow(patient_id="P9")], clinical=["P1"])
    with pytest.raises(T.TieringError, match="duplicate patient_id P1"):
        run(tmp_path / "c", [prow()], clinical=["P1", "P1"])


# --------------------------------------------------------------------------- #
# Determinism, audit trail, CLI
# --------------------------------------------------------------------------- #
def test_outputs_are_deterministic_lf_and_use_na(toy_env, tmp_path):
    outs = []
    for name in ("a", "b"):
        tables = tmp_path / name
        tables.mkdir()
        for f in ("toy_variants_parsed.tsv", "toy_clinical_parsed.tsv", "toy_annotations_hg19.tsv"):
            (tables / f).write_bytes((toy_env["tables"] / f).read_bytes())
        assert T.main(["--cohort", "toy", "--tables-dir", str(tables), "--no-decisions"]) == 0
        outs.append({f: (tables / f).read_bytes() for f in ("toy_variants_tiered.tsv", "toy_patient_tiers.tsv")})
    assert outs[0] == outs[1]
    for raw in outs[0].values():
        assert b"\r" not in raw and raw.endswith(b"\n") and not raw.endswith(b"\n\n")
    cols, rows = read_tsv(tmp_path / "a" / "toy_variants_tiered.tsv")
    assert cols == T.VARIANT_TIERED_COLUMNS and len(rows) == 32 and all(v != "" for r in rows for v in r.values())
    cols, rows = read_tsv(tmp_path / "a" / "toy_patient_tiers.tsv")
    assert cols == T.PATIENT_TIER_COLUMNS and len(rows) == 25 and all(v != "" for r in rows for v in r.values())


def test_cli_writes_decisions_idempotently_and_appends(toy_env, tmp_path):
    tables = tmp_path / "tables"
    tables.mkdir()
    for f in ("toy_variants_parsed.tsv", "toy_clinical_parsed.tsv", "toy_annotations_hg19.tsv"):
        (tables / f).write_bytes((toy_env["tables"] / f).read_bytes())
    decisions = tmp_path / "DECISIONS.md"
    decisions.write_text("# DECISIONS.md\n\n- [02-toy-build-guard] (02_annotate_myvariant.py) kept", encoding="utf-8")
    args = ["--cohort", "toy", "--tables-dir", str(tables), "--decisions", str(decisions)]
    assert T.main(args) == 0
    first = decisions.read_text(encoding="utf-8")
    assert "kept\n- [03-toy-rules] (03_tier_variants.py)" in first
    for topic in ("rules", "variant-summary", "patient-summary", "patient-collapse", "annotation-join"):
        assert f"[03-toy-{topic}]" in first
    assert T.main(args) == 0
    assert decisions.read_text(encoding="utf-8") == first


def test_cli_no_decisions_and_exit_codes(toy_env, tmp_path, capsys):
    tables = tmp_path / "tables"
    tables.mkdir()
    for f in ("toy_variants_parsed.tsv", "toy_clinical_parsed.tsv"):
        (tables / f).write_bytes((toy_env["tables"] / f).read_bytes())
    decisions = tmp_path / "DECISIONS.md"
    assert T.main(["--cohort", "toy", "--tables-dir", str(tables), "--decisions", str(decisions), "--no-decisions"]) == 0
    captured = capsys.readouterr()
    assert not decisions.exists() and "WARNING: toy_annotations_hg19.tsv not found" in captured.err
    assert "highest_tier: I=12, II=6, III=3, NONE=4" in captured.out
    empty = tmp_path / "empty"
    empty.mkdir()
    assert T.main(["--cohort", "toy", "--tables-dir", str(empty), "--no-decisions"]) == 1
    assert "ERROR:" in capsys.readouterr().err and not list(empty.iterdir())
    with pytest.raises(SystemExit):
        T.main(["--cohort", "bogus"])
    with pytest.raises(SystemExit):
        T.main([])


def test_cli_defaults_are_project_relative():
    assert T.PROJECT_ROOT == ROOT
    assert T._resolve("results/tables") == ROOT / "results" / "tables"
    assert T._resolve("DECISIONS.md") == ROOT / "DECISIONS.md"


def test_orphan_decision_is_idempotent_and_conditional(tmp_path):
    result = run(tmp_path, [prow()])
    assert "03-hybrid-orphan-rows" not in dict(result.decisions)


# --------------------------------------------------------------------------- #
# Consistency with the other pipeline stages and tier_rules
# --------------------------------------------------------------------------- #
def test_column_lists_match_upstream_scripts():
    assert T.PARSED_COLUMNS == P.VARIANT_COLUMNS
    assert set(T.ANNOTATION_CARRIED) <= set(A.ANNOTATION_COLUMNS)
    assert set(T.ANNOTATION_REQUIRED) <= set(A.ANNOTATION_COLUMNS)
    assert set(T.CLINICAL_REQUIRED) <= set(P.CLINICAL_COLUMNS)
    assert len(set(T.VARIANT_TIERED_COLUMNS)) == len(T.VARIANT_TIERED_COLUMNS)


def test_row_results_equal_direct_tier_rules_calls(toy_result):
    for r in toy_result.variants:
        qc, reason = tr.qc_assess(r["t_ref_count"], r["t_alt_count"], r["record_type"])
        assert (r["qc_flag"], r["qc_reason"]) == (qc, reason)
        assert r["variant_tier"] == tr.variant_tier(r["gene"], r["hgvsp_short"], r["variant_classification"],
                                                    r["record_type"], qc)
        assert r["pgx_flag"] == tr.pgx_flag(r["gene"], r["pgx_phenotype"], r["record_type"])
    for p in toy_result.patients:
        tiers = [r["variant_tier"] for r in toy_result.variants if r["patient_id"] == p["patient_id"]]
        assert p["highest_tier"] == tr.highest_tier(tiers)


def test_source_does_not_read_oracle_columns_or_hardcode_paths():
    source = (SCRIPTS / "03_tier_variants.py").read_text(encoding="utf-8")
    assert "expected_" not in source
    for needle in ("/home/", "/Users/", "C:\\", "api_key", "API_KEY"):
        assert needle not in source, needle
