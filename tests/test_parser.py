"""Tests for scripts/01_parse_cbioportal.py (PLAN.md section 2).

Covers the reader (comment lines, required columns), build integrity, chr
stripping, depth/VAF, HGVS construction, duplicate handling, orphan samples,
SV fusion parsing, survival interpretation, the hybrid extension columns, the
toy fixture end to end, and the CLI.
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

LUAD = "luad_mskimpact_2021"


# --------------------------------------------------------------------------- #
# Helpers to build small cBioPortal-style studies
# --------------------------------------------------------------------------- #
MAF_HEADER = [
    "Hugo_Symbol", "Entrez_Gene_Id", "Center", "NCBI_Build", "Chromosome", "Start_Position",
    "End_Position", "Strand", "Variant_Classification", "Variant_Type", "Reference_Allele",
    "Tumor_Seq_Allele1", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "HGVSp_Short",
    "Transcript_ID", "t_ref_count", "t_alt_count",
]
EXTENSION_HEADER = ["record_type", "data_origin", "sv_partner_gene", "pgx_diplotype", "pgx_phenotype"]
SV_HEADER = [
    "Sample_Id", "SV_Status", "Site1_Hugo_Symbol", "Site2_Hugo_Symbol", "Site1_Ensembl_Transcript_Id",
    "Site2_Ensembl_Transcript_Id", "Site1_Chromosome", "Site2_Chromosome", "NCBI_Build", "Class",
    "Event_Info",
]
PATIENT_HEADER = ["PATIENT_ID", "SEX", "OS_STATUS", "OS_MONTHS"]
SAMPLE_HEADER = ["PATIENT_ID", "SAMPLE_ID", "SAMPLE_TYPE", "ONCOTREE_CODE"]


def maf_row(**overrides):
    row = {
        "Hugo_Symbol": "EGFR", "Entrez_Gene_Id": "1956", "Center": "MSK", "NCBI_Build": "GRCh37",
        "Chromosome": "7", "Start_Position": "55259515", "End_Position": "55259515", "Strand": "+",
        "Variant_Classification": "Missense_Mutation", "Variant_Type": "SNP", "Reference_Allele": "T",
        "Tumor_Seq_Allele1": "T", "Tumor_Seq_Allele2": "G", "Tumor_Sample_Barcode": "S1",
        "HGVSp_Short": "p.L858R", "Transcript_ID": "ENST00000275493", "t_ref_count": "680",
        "t_alt_count": "320",
    }
    row.update(overrides)
    return row


def sv_row(**overrides):
    row = {
        "Sample_Id": "S1", "SV_Status": "SOMATIC", "Site1_Hugo_Symbol": "EML4", "Site2_Hugo_Symbol": "ALK",
        "Site1_Ensembl_Transcript_Id": "ENST_EML4", "Site2_Ensembl_Transcript_Id": "ENST_ALK",
        "Site1_Chromosome": "2", "Site2_Chromosome": "2", "NCBI_Build": "GRCh37",
        "Class": "TRANSLOCATION", "Event_Info": "EML4-ALK fusion",
    }
    row.update(overrides)
    return row


def write_table(path, header, rows, comments=()):
    lines = list(comments) + ["\t".join(header)]
    lines += ["\t".join(str(r.get(c, "")) for c in header) for r in rows]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


CLINICAL_COMMENTS = ["#Patient Identifier\tSex", "#Patient identifier\tSex", "#STRING\tSTRING", "#1\t1"]


def make_study(
    tmp_path,
    maf_rows=None,
    sv_rows=None,
    patients=None,
    samples=None,
    maf_header=None,
    sv_header=None,
    name="study",
):
    study = Path(tmp_path) / name
    study.mkdir(parents=True, exist_ok=True)
    write_table(
        study / "data_mutations.txt", maf_header or MAF_HEADER,
        [maf_row()] if maf_rows is None else maf_rows, comments=["#version 2.4"],
    )
    write_table(
        study / "data_clinical_patient.txt", PATIENT_HEADER,
        patients if patients is not None else [
            {"PATIENT_ID": "P1", "SEX": "Female", "OS_STATUS": "1:DECEASED", "OS_MONTHS": "12.5"}
        ],
        comments=CLINICAL_COMMENTS,
    )
    write_table(
        study / "data_clinical_sample.txt", SAMPLE_HEADER,
        samples if samples is not None else [
            {"PATIENT_ID": "P1", "SAMPLE_ID": "S1", "SAMPLE_TYPE": "Primary", "ONCOTREE_CODE": "LUAD"}
        ],
        comments=CLINICAL_COMMENTS,
    )
    if sv_rows is not None:
        write_table(study / "data_sv.txt", sv_header or SV_HEADER, sv_rows)
    return study


def parse_study(study, cohort=LUAD):
    return P.parse_cohort(cohort, study)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames), list(reader)


@pytest.fixture(scope="module")
def toy_dir(tmp_path_factory):
    out = tmp_path_factory.mktemp("toy_in")
    gen.write_fixture(out)
    return out


@pytest.fixture(scope="module")
def toy_result(toy_dir):
    return P.parse_cohort("toy", toy_dir)


def decision_text(result):
    return "\n".join(text for _key, text in result.decisions)


# --------------------------------------------------------------------------- #
# Reader
# --------------------------------------------------------------------------- #
def test_open_table_skips_leading_hash_lines(tmp_path):
    path = tmp_path / "t.txt"
    path.write_text("#a\tb\n#c\n\nX\tY\n1\t2\n3\t4\n", encoding="utf-8")
    with P.open_table(path, ("X", "Y")) as table:
        assert table.header == ["X", "Y"]
        assert list(table.rows()) == [(5, {"X": "1", "Y": "2"}), (6, {"X": "3", "Y": "4"})]


def test_open_table_handles_bom_crlf_and_blank_lines(tmp_path):
    path = tmp_path / "t.txt"
    path.write_bytes(b"\xef\xbb\xbfX\tY\r\n1\t2\r\n\r\n3\t4\r\n")
    with P.open_table(path, ("X",)) as table:
        assert [row for _n, row in table.rows()] == [{"X": "1", "Y": "2"}, {"X": "3", "Y": "4"}]


def test_open_table_pads_short_rows_and_counts_them(tmp_path):
    path = tmp_path / "t.txt"
    path.write_text("X\tY\tZ\n1\t2\n", encoding="utf-8")
    with P.open_table(path) as table:
        rows = list(table.rows())
        assert rows[0][1] == {"X": "1", "Y": "2", "Z": ""}
        assert table.short_rows_padded == 1


def test_open_table_rejects_long_rows_and_late_comments(tmp_path):
    path = tmp_path / "t.txt"
    path.write_text("X\tY\n1\t2\t3\n", encoding="utf-8")
    with P.open_table(path) as table, pytest.raises(P.ParserError, match="t.txt line 2"):
        list(table.rows())
    path.write_text("X\tY\n1\t2\n#note\n", encoding="utf-8")
    with P.open_table(path) as table, pytest.raises(P.ParserError, match="comment line"):
        list(table.rows())


@pytest.mark.parametrize(
    "content, message",
    [
        ("", "no header row"),
        ("#only\n#comments\n", "no header row"),
        ("X\tX\n1\t2\n", "duplicated header column"),
    ],
)
def test_open_table_header_errors(tmp_path, content, message):
    path = tmp_path / "t.txt"
    path.write_text(content, encoding="utf-8")
    with pytest.raises(P.ParserError, match=message):
        with P.open_table(path):
            pass


def test_open_table_missing_file_and_missing_required_column(tmp_path):
    with pytest.raises(P.ParserError, match="nope.txt: file not found"):
        with P.open_table(tmp_path / "nope.txt"):
            pass
    path = tmp_path / "t.txt"
    path.write_text("X\n1\n", encoding="utf-8")
    with pytest.raises(P.ParserError, match=r"t\.txt: missing required column\(s\): Y, Z"):
        with P.open_table(path, ("X", "Y", "Z")):
            pass


# --------------------------------------------------------------------------- #
# Normalizers
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize(
    "raw, expected",
    [("chr7", "7"), ("7", "7"), ("CHR12", "12"), ("chrX", "X"), ("y", "Y"), ("chrM", "MT"), ("M", "MT"), ("MT", "MT")],
)
def test_normalize_chrom(raw, expected):
    assert P.normalize_chrom(raw) == expected


@pytest.mark.parametrize("raw", ["chr23", "0", "GL000207.1", "", "chr"])
def test_normalize_chrom_rejects_invalid(raw):
    with pytest.raises(ValueError):
        P.normalize_chrom(raw)


@pytest.mark.parametrize(
    "args, expected",
    [
        (("7", 55259515, 55259515, "T", "G", "SNP"), "chr7:g.55259515T>G"),
        (("7", 55249071, 55249071, "c", "t", "snp"), "chr7:g.55249071C>T"),
        (("12", 100, 100, "A", "-", "DEL"), "chr12:g.100del"),
        (("7", 55242465, 55242479, "GGAATTAAGAGAAGC", "-", "DEL"), "chr7:g.55242465_55242479del"),
        (("7", 100, 105, "AC", "-", "DEL"), None),  # ref length does not match span
        (("7", 100, 101, "-", "ACG", "INS"), "chr7:g.100_101insACG"),
        (("7", 100, 100, "-", "acg", "INS"), "chr7:g.100_101insACG"),
        (("1", 100, 101, "AC", "TG", "DNP"), "chr1:g.100_101delinsTG"),
        (("1", 100, 102, "ACG", "TTT", "TNP"), "chr1:g.100_102delinsTTT"),
        (("1", 100, 103, "ACGT", "TGCA", "ONP"), "chr1:g.100_103delinsTGCA"),
        (("1", 100, 100, "A", "-", "SNP"), None),
        (("1", 100, 100, "A", "A", "SNP"), None),
        (("1", 100, 100, "N", "A", "SNP"), None),
        (("1", 100, 101, "AC", "T", "DNP"), None),
        (("1", 100, 100, "A", "T", "Complex"), None),
        (("2", 100, 100, "A", "T", "FUSION"), None),
        (("1", 100, 100, "A", "T", ""), None),
    ],
)
def test_build_hgvs_g_hg19(args, expected):
    assert P.build_hgvs_g_hg19(*args) == expected


@pytest.mark.parametrize(
    "status, months, expected",
    [
        ("1:DECEASED", "12.5", ("12.5", "1", "OK")),
        ("0:LIVING", "30", ("30.0", "0", "OK")),
        ("1:deceased", "1", ("1.0", "1", "OK")),
        (" 0:LIVING ", "3.25", ("3.25", "0", "OK")),
        ("0:LIVING", "0", ("0.0", "0", "ZERO_MONTHS")),
        ("0:LIVING", "-0", ("0.0", "0", "ZERO_MONTHS")),
        ("1:DECEASED", "-1", ("NA", "1", "NEGATIVE_MONTHS")),
        ("1:DECEASED", "NA", ("NA", "1", "MISSING_MONTHS")),
        ("1:DECEASED", "abc", ("NA", "1", "MISSING_MONTHS")),
        ("1:DECEASED", "inf", ("NA", "1", "MISSING_MONTHS")),
        ("1:DECEASED", "nan", ("NA", "1", "MISSING_MONTHS")),
        ("NA", "12", ("12.0", "NA", "MISSING_STATUS")),
        ("DECEASED", "12", ("12.0", "1", "OK")),
        ("2:UNKNOWN", "NA", ("NA", "NA", "MISSING_STATUS")),  # status precedence over months
        ("NA", "-4", ("NA", "NA", "MISSING_STATUS")),
    ],
)
def test_interpret_survival(status, months, expected):
    assert P.interpret_survival(status, months) == expected


# --------------------------------------------------------------------------- #
# Toy fixture end to end
# --------------------------------------------------------------------------- #
def test_toy_output_schemas_and_counts(toy_result):
    assert set(toy_result.variants[0]) == set(P.VARIANT_COLUMNS)
    assert set(toy_result.clinical[0]) == set(P.CLINICAL_COLUMNS)
    assert len(P.VARIANT_COLUMNS) == 25 and len(P.CLINICAL_COLUMNS) == 9
    assert len(toy_result.variants) == 32
    assert len(toy_result.clinical) == 25
    assert Counter(r["record_type"] for r in toy_result.variants) == {
        tr.RECORD_SNV_INDEL: 25, tr.RECORD_FUSION: 2, tr.RECORD_PGX: 5,
    }
    assert not any("expected" in column for column in P.VARIANT_COLUMNS + P.CLINICAL_COLUMNS)


def test_toy_identity_columns(toy_result):
    for row in toy_result.variants:
        assert row["cohort"] == "toy" and row["data_origin"] == "SYNTHETIC"
        assert row["patient_id"] == row["sample_id"].rsplit("_T", 1)[0]
        assert not row["chrom"].lower().startswith("chr")
        assert row["ncbi_build"] in {"GRCh37", "NA"}
        assert all(value != "" for value in row.values())


def test_toy_depth_vaf_and_counts(toy_result):
    by_patient = {}
    for row in toy_result.variants:
        if row["record_type"] == tr.RECORD_SNV_INDEL:
            by_patient.setdefault(row["patient_id"], []).append(row)

    def only(num):
        (row,) = by_patient[f"TOY_P{num:03d}"]
        return row

    assert (only(12)["t_depth"], float(only(12)["vaf"])) == ("1000", 0.05)
    assert (only(15)["t_depth"], float(only(15)["vaf"]), only(15)["t_alt_count"]) == ("200", 0.005, "1")
    assert (only(14)["t_depth"], only(14)["t_ref_count"], only(14)["t_alt_count"]) == ("99", "69", "30")
    assert only(16)["t_depth"] == "100"
    assert float(only(13)["vaf"]) == pytest.approx(0.004)
    for row in toy_result.variants:
        if row["record_type"] != tr.RECORD_SNV_INDEL:
            assert (row["t_ref_count"], row["t_alt_count"], row["t_depth"], row["vaf"]) == ("NA",) * 4


def test_toy_hgvs_matches_fixture_generator(toy_result):
    raw_rows = [r for r in gen.build_mutation_rows() if r["record_type"] == tr.RECORD_SNV_INDEL]
    expected = sorted(gen.hgvs_id(r) for r in raw_rows)
    parsed = sorted(r["hgvs_g_hg19"] for r in toy_result.variants if r["record_type"] == tr.RECORD_SNV_INDEL)
    assert parsed == expected
    for row in toy_result.variants:
        if row["record_type"] != tr.RECORD_SNV_INDEL:
            assert row["hgvs_g_hg19"] == "NA"


def test_toy_record_type_specific_fields(toy_result):
    fusions = {r["gene"]: r for r in toy_result.variants if r["record_type"] == tr.RECORD_FUSION}
    assert fusions["ALK"]["sv_partner_gene"] == "EML4" and fusions["ROS1"]["sv_partner_gene"] == "CD74"
    for row in fusions.values():
        assert row["variant_type"] == "FUSION" and row["is_nonsynonymous"] == "True"
        assert (row["start"], row["end"]) == ("NA", "NA")
    pgx = [r for r in toy_result.variants if r["record_type"] == tr.RECORD_PGX]
    assert {(r["patient_id"], r["gene"], r["pgx_diplotype"], r["pgx_phenotype"]) for r in pgx} == {
        ("TOY_P021", "DPYD", "*2A/*2A", "Poor Metabolizer"),
        ("TOY_P022", "UGT1A1", "*28/*28", "Poor Metabolizer"),
        ("TOY_P023", "DPYD", "*1/*2A", "Intermediate Metabolizer"),
        ("TOY_P024", "DPYD", "*1/*1", "Normal Metabolizer"),
        ("TOY_P024", "UGT1A1", "*1/*1", "Normal Metabolizer"),
    }
    for row in pgx:
        assert (row["chrom"], row["start"], row["ncbi_build"], row["is_nonsynonymous"]) == ("NA", "NA", "NA", "False")


def test_toy_is_nonsynonymous_matches_tier_rules(toy_result):
    for row in toy_result.variants:
        expected = tr.is_nonsynonymous(row["variant_classification"], row["record_type"])
        assert row["is_nonsynonymous"] == str(expected)
    silent = [r for r in toy_result.variants if r["variant_classification"] == "Silent"]
    assert len(silent) == 1 and silent[0]["is_nonsynonymous"] == "False"


def test_toy_parsed_qc_matches_oracle(toy_dir, toy_result):
    _cols, raw = read_tsv(toy_dir / "toy_mutations.tsv")
    oracle = {
        (r["Tumor_Sample_Barcode"], r["Hugo_Symbol"], r["HGVSp_Short"]): r["expected_qc_flag"]
        for r in raw if r["record_type"] == tr.RECORD_SNV_INDEL
    }
    checked = 0
    for row in toy_result.variants:
        if row["record_type"] != tr.RECORD_SNV_INDEL:
            continue
        qc, _ = tr.qc_assess(row["t_ref_count"], row["t_alt_count"])
        assert qc == oracle[(row["sample_id"], row["gene"], row["hgvsp_short"])]
        checked += 1
    assert checked == 25


def test_toy_clinical_survival_cases(toy_result):
    clinical = {r["patient_id"]: r for r in toy_result.clinical}
    assert (clinical["TOY_P018"]["os_qc"], clinical["TOY_P018"]["os_months"], clinical["TOY_P018"]["os_event"]) == (
        "MISSING_MONTHS", "NA", "1")
    assert (clinical["TOY_P019"]["os_qc"], clinical["TOY_P019"]["os_months"], clinical["TOY_P019"]["os_event"]) == (
        "NEGATIVE_MONTHS", "NA", "0")
    assert (clinical["TOY_P024"]["os_qc"], clinical["TOY_P024"]["os_months"], clinical["TOY_P024"]["os_event"]) == (
        "ZERO_MONTHS", "0.0", "0")
    assert clinical["TOY_P001"]["os_months"] == "38.5" and clinical["TOY_P001"]["os_status_raw"] == "0:LIVING"
    assert Counter(r["os_qc"] for r in toy_result.clinical) == {
        "OK": 22, "MISSING_MONTHS": 1, "NEGATIVE_MONTHS": 1, "ZERO_MONTHS": 1,
    }


def test_toy_km_eligibility_matches_oracle(toy_dir, toy_result):
    _cols, raw = read_tsv(toy_dir / "toy_clinical.tsv")
    oracle = {r["PATIENT_ID"]: r["expected_in_km"] == "True" for r in raw}
    parsed = {r["patient_id"]: r["os_qc"] in {"OK", "ZERO_MONTHS"} for r in toy_result.clinical}
    assert parsed == oracle
    assert sum(parsed.values()) == 23


def test_toy_multi_sample_patient(toy_result):
    clinical = {r["patient_id"]: r for r in toy_result.clinical}
    p25 = clinical["TOY_P025"]
    assert p25["n_samples"] == "2"
    assert p25["sample_ids"] == "TOY_P025_T01;TOY_P025_T02"
    assert p25["sample_types"] == "Metastasis;Primary"
    assert all(r["n_samples"] == "1" for pid, r in clinical.items() if pid != "TOY_P025")
    assert clinical["TOY_P020"]["sample_ids"] == "TOY_P020_T01"
    assert clinical["TOY_P001"]["sex"] == "Female"
    p25_rows = [r for r in toy_result.variants if r["patient_id"] == "TOY_P025"]
    assert len(p25_rows) == 3  # not collapsed by the parser


def test_toy_outputs_sorted(toy_result):
    keys = [P._variant_sort_key(r) for r in toy_result.variants]
    assert keys == sorted(keys)
    ids = [r["patient_id"] for r in toy_result.clinical]
    assert ids == sorted(ids)


def test_toy_output_files_are_deterministic_lf_and_match_schema(toy_dir, tmp_path):
    out_a, out_b = tmp_path / "a", tmp_path / "b"
    for out in (out_a, out_b):
        P.write_outputs(P.parse_cohort("toy", toy_dir), "toy", out)
    for name in ("toy_variants_parsed.tsv", "toy_clinical_parsed.tsv"):
        raw = (out_a / name).read_bytes()
        assert raw == (out_b / name).read_bytes()
        assert b"\r" not in raw and raw.endswith(b"\n") and not raw.endswith(b"\n\n")
    cols, rows = read_tsv(out_a / "toy_variants_parsed.tsv")
    assert cols == P.VARIANT_COLUMNS and len(rows) == 32
    cols, rows = read_tsv(out_a / "toy_clinical_parsed.tsv")
    assert cols == P.CLINICAL_COLUMNS and len(rows) == 25


def test_toy_never_reads_oracle_columns(toy_dir, tmp_path):
    muts = (toy_dir / "toy_mutations.tsv").read_text(encoding="utf-8").splitlines()
    header = muts[0].split("\t")
    keep = [i for i, c in enumerate(header) if not c.startswith("expected_")]
    stripped = tmp_path / "toy_stripped"
    stripped.mkdir()
    (stripped / "toy_mutations.tsv").write_text(
        "\n".join("\t".join(line.split("\t")[i] for i in keep) for line in muts) + "\n", encoding="utf-8")
    clin = (toy_dir / "toy_clinical.tsv").read_text(encoding="utf-8").splitlines()
    chead = clin[0].split("\t")
    ckeep = [i for i, c in enumerate(chead) if not c.startswith("expected_")]
    (stripped / "toy_clinical.tsv").write_text(
        "\n".join("\t".join(line.split("\t")[i] for i in ckeep) for line in clin) + "\n", encoding="utf-8")
    assert P.parse_cohort("toy", stripped).variants == P.parse_cohort("toy", toy_dir).variants


def test_toy_decisions_are_logged(toy_result):
    text = decision_text(toy_result)
    assert "GRCh37=" in text and "Transcript_ID is carried as provided" in text
    assert "multi-sample" in text.lower() or "more than one sample" in text
    assert "MISSING_MONTHS=1" in text and "ZERO_MONTHS=1" in text
    assert all(key.startswith("01-toy-") for key, _ in toy_result.decisions)


# --------------------------------------------------------------------------- #
# Negative cases (PLAN.md 1.5)
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("build", ["GRCh38", "hg38", "grch38"])
def test_grch38_is_a_hard_error_in_toy(toy_dir, tmp_path, build):
    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "toy_clinical.tsv").write_bytes((toy_dir / "toy_clinical.tsv").read_bytes())
    text = (toy_dir / "toy_mutations.tsv").read_text(encoding="utf-8").replace("GRCh37", build, 1)
    (bad / "toy_mutations.tsv").write_text(text, encoding="utf-8")
    with pytest.raises(P.ParserError, match=rf"toy_mutations\.tsv line 2.*{build}"):
        P.parse_cohort("toy", bad)


def test_grch38_is_a_hard_error_in_cbioportal_study(tmp_path):
    study = make_study(tmp_path, [maf_row(), maf_row(NCBI_Build="GRCh38", Start_Position="55191822", End_Position="55191822")])
    with pytest.raises(P.ParserError, match=r"data_mutations\.txt line 4.*GRCh38"):
        parse_study(study)


def test_missing_or_blank_build_is_a_hard_error(tmp_path):
    for value in ("NA", ""):
        study = make_study(tmp_path, [maf_row(NCBI_Build=value)], name=f"b_{value or 'blank'}")
        with pytest.raises(P.ParserError, match="NCBI_Build is missing"):
            parse_study(study)


@pytest.mark.parametrize("build", ["GRCh37", "grch37", "hg19", "HG19"])
def test_hg19_spellings_normalize_to_grch37_and_are_logged(tmp_path, build):
    result = parse_study(make_study(tmp_path, [maf_row(NCBI_Build=build)], name=f"s_{build}"))
    assert result.variants[0]["ncbi_build"] == "GRCh37"
    assert f"{build}=1" in decision_text(result)


def test_missing_required_maf_column_is_named(toy_dir, tmp_path):
    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "toy_clinical.tsv").write_bytes((toy_dir / "toy_clinical.tsv").read_bytes())
    lines = (toy_dir / "toy_mutations.tsv").read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    drop = header.index("t_alt_count")
    (bad / "toy_mutations.tsv").write_text(
        "\n".join("\t".join(v for i, v in enumerate(line.split("\t")) if i != drop) for line in lines) + "\n",
        encoding="utf-8")
    with pytest.raises(P.ParserError, match=r"toy_mutations\.tsv: missing required column\(s\): t_alt_count"):
        P.parse_cohort("toy", bad)


@pytest.mark.parametrize(
    "filename, drop_column",
    [
        ("data_mutations.txt", "Tumor_Sample_Barcode"),
        ("data_clinical_patient.txt", "OS_MONTHS"),
        ("data_clinical_patient.txt", "OS_STATUS"),
        ("data_clinical_sample.txt", "SAMPLE_ID"),
    ],
)
def test_missing_required_columns_in_each_cbioportal_file(tmp_path, filename, drop_column):
    study = make_study(tmp_path)
    path = study / filename
    lines = [l for l in path.read_text(encoding="utf-8").splitlines()]
    hdr_idx = next(i for i, l in enumerate(lines) if not l.startswith("#"))
    drop = lines[hdr_idx].split("\t").index(drop_column)
    rewritten = [
        l if i < hdr_idx else "\t".join(v for j, v in enumerate(l.split("\t")) if j != drop)
        for i, l in enumerate(lines)
    ]
    path.write_text("\n".join(rewritten) + "\n", encoding="utf-8")
    with pytest.raises(P.ParserError, match=rf"{filename}: missing required column\(s\): {drop_column}"):
        parse_study(study)


def test_missing_input_files_and_directory(tmp_path):
    with pytest.raises(P.ParserError, match="input directory not found"):
        P.parse_cohort("toy", tmp_path / "nowhere")
    study = make_study(tmp_path)
    (study / "data_clinical_sample.txt").unlink()
    with pytest.raises(P.ParserError, match="data_clinical_sample.txt: file not found"):
        parse_study(study)
    with pytest.raises(P.ParserError, match="unknown cohort"):
        P.parse_cohort("nope", study)


@pytest.mark.parametrize(
    "overrides, message",
    [
        ({"Chromosome": "chr23"}, "unrecognized chromosome"),
        ({"Start_Position": "abc"}, "invalid Start_Position"),
        ({"End_Position": "0"}, "invalid End_Position"),
        ({"Reference_Allele": ""}, "Reference_Allele and Tumor_Seq_Allele2"),
        ({"Tumor_Sample_Barcode": ""}, "Tumor_Sample_Barcode is missing"),
    ],
)
def test_malformed_variant_rows_fail_loudly(tmp_path, overrides, message):
    with pytest.raises(P.ParserError, match=message):
        parse_study(make_study(tmp_path, [maf_row(**overrides)]))


# --------------------------------------------------------------------------- #
# Real-style MAF behaviour
# --------------------------------------------------------------------------- #
def test_cbioportal_study_basic_parse_with_comment_lines_and_chr_prefix(tmp_path):
    rows = [
        maf_row(Chromosome="chr7"),
        maf_row(Chromosome="chr12", Start_Position="25398285", End_Position="25398285", Reference_Allele="C",
                Tumor_Seq_Allele2="A", Hugo_Symbol="KRAS", HGVSp_Short="p.G12C", Transcript_ID="ENST00000256078"),
    ]
    result = parse_study(make_study(tmp_path, rows))
    assert [r["chrom"] for r in result.variants] == ["7", "12"]
    row = result.variants[0]
    assert (row["cohort"], row["data_origin"], row["patient_id"], row["sample_id"]) == (LUAD, "REAL", "P1", "S1")
    assert row["hgvs_g_hg19"] == "chr7:g.55259515T>G"
    assert (row["t_depth"], float(row["vaf"])) == ("1000", 0.32)
    assert row["transcript_id"] == "ENST00000275493" and row["hgvsp_short"] == "p.L858R"
    assert result.clinical == [
        {"patient_id": "P1", "n_samples": "1", "sample_ids": "S1", "sample_types": "Primary",
         "os_months": "12.5", "os_status_raw": "1:DECEASED", "os_event": "1", "os_qc": "OK", "sex": "Female"}
    ]


def test_variant_type_hgvs_in_study(tmp_path):
    rows = [
        maf_row(Variant_Type="DEL", Variant_Classification="In_Frame_Del", Start_Position="55242465",
                End_Position="55242479", Reference_Allele="GGAATTAAGAGAAGC", Tumor_Seq_Allele2="-",
                HGVSp_Short="p.E746_A750del"),
        maf_row(Variant_Type="INS", Variant_Classification="Frame_Shift_Ins", Start_Position="100",
                End_Position="101", Reference_Allele="-", Tumor_Seq_Allele2="AC", HGVSp_Short="p.X1fs"),
        maf_row(Variant_Type="DNP", Start_Position="200", End_Position="201", Reference_Allele="AC",
                Tumor_Seq_Allele2="TG", HGVSp_Short="p.X2Y"),
        maf_row(Variant_Type="Complex", Start_Position="300", End_Position="300", HGVSp_Short="p.X3Y"),
    ]
    result = parse_study(make_study(tmp_path, rows))
    by_start = {r["start"]: r for r in result.variants}
    assert by_start["55242465"]["hgvs_g_hg19"] == "chr7:g.55242465_55242479del"
    assert by_start["100"]["hgvs_g_hg19"] == "chr7:g.100_101insAC"
    assert by_start["200"]["hgvs_g_hg19"] == "chr7:g.200_201delinsTG"
    assert by_start["300"]["hgvs_g_hg19"] == "NA"
    assert "hgvs_g_hg19 is NA for 1 somatic row" in decision_text(result)
    assert by_start["100"]["ref"] == "-" and by_start["55242465"]["alt"] == "-"


def test_counts_missing_zero_and_negative(tmp_path):
    rows = [
        maf_row(Start_Position="1", End_Position="1", t_ref_count="NA", t_alt_count="NA"),
        maf_row(Start_Position="2", End_Position="2", t_ref_count="0", t_alt_count="0"),
        maf_row(Start_Position="3", End_Position="3", t_ref_count="-5", t_alt_count="10"),
        maf_row(Start_Position="4", End_Position="4", t_ref_count="", t_alt_count="7"),
        maf_row(Start_Position="5", End_Position="5", t_ref_count="99.0", t_alt_count="1.0"),
    ]
    result = parse_study(make_study(tmp_path, rows))
    got = {r["start"]: (r["t_ref_count"], r["t_alt_count"], r["t_depth"], r["vaf"]) for r in result.variants}
    assert got["1"] == ("NA", "NA", "NA", "NA")
    assert got["2"] == ("0", "0", "0", "NA")
    assert got["3"] == ("NA", "10", "NA", "NA")
    assert got["4"] == ("NA", "7", "NA", "NA")
    assert got["5"] == ("99", "1", "100", "0.01")
    text = decision_text(result)
    assert "negative read count" in text and "lack t_ref_count" in text


def test_optional_maf_columns_absent_give_na_and_are_logged(tmp_path):
    header = [c for c in MAF_HEADER if c not in ("HGVSp_Short", "Transcript_ID")]
    result = parse_study(make_study(tmp_path, maf_header=header))
    row = result.variants[0]
    assert (row["hgvsp_short"], row["transcript_id"]) == ("NA", "NA")
    assert "lacks optional column(s) HGVSp_Short, Transcript_ID" in decision_text(result)


def test_short_rows_are_padded_and_logged(tmp_path):
    study = make_study(tmp_path)
    path = study / "data_mutations.txt"
    lines = path.read_text(encoding="utf-8").splitlines()
    cols = lines[2].split("\t")
    # drop the two trailing count cells entirely
    path.write_text("\n".join(lines[:2] + ["\t".join(cols[:-2])]) + "\n", encoding="utf-8")
    result = parse_study(study)
    assert result.variants[0]["t_depth"] == "NA"
    assert "fewer fields than the header" in decision_text(result)


# --------------------------------------------------------------------------- #
# Duplicates
# --------------------------------------------------------------------------- #
def test_exact_duplicates_dropped_and_logged(tmp_path):
    rows = [maf_row(), maf_row(), maf_row(), maf_row(Start_Position="2", End_Position="2")]
    result = parse_study(make_study(tmp_path, rows))
    assert len(result.variants) == 2
    assert result.stats["dup_exact:SOMATIC_SNV_INDEL"] == 2
    assert "Dropped 2 exact duplicate somatic SNV/indel row(s) and 0 conflicting duplicate(s)" in decision_text(result)


def test_conflicting_duplicates_keep_first_and_are_logged(tmp_path):
    rows = [maf_row(t_alt_count="320"), maf_row(t_alt_count="100", t_ref_count="900")]
    result = parse_study(make_study(tmp_path, rows))
    assert len(result.variants) == 1 and result.variants[0]["t_alt_count"] == "320"
    assert result.stats["dup_conflict:SOMATIC_SNV_INDEL"] == 1
    assert "0 exact duplicate somatic SNV/indel row(s) and 1 conflicting duplicate(s)" in decision_text(result)


def test_different_transcripts_are_not_duplicates(tmp_path):
    rows = [maf_row(Transcript_ID="ENST1"), maf_row(Transcript_ID="ENST2")]
    result = parse_study(make_study(tmp_path, rows))
    assert len(result.variants) == 2
    assert {r["transcript_id"] for r in result.variants} == {"ENST1", "ENST2"}
    assert not any("duplicate" in text for _k, text in result.decisions)


def test_same_variant_in_different_samples_is_kept(tmp_path):
    samples = [
        {"PATIENT_ID": "P1", "SAMPLE_ID": "S1", "SAMPLE_TYPE": "Primary", "ONCOTREE_CODE": "LUAD"},
        {"PATIENT_ID": "P1", "SAMPLE_ID": "S2", "SAMPLE_TYPE": "Metastasis", "ONCOTREE_CODE": "LUAD"},
    ]
    rows = [maf_row(Tumor_Sample_Barcode="S1"), maf_row(Tumor_Sample_Barcode="S2")]
    result = parse_study(make_study(tmp_path, rows, samples=samples))
    assert [r["sample_id"] for r in result.variants] == ["S1", "S2"]
    assert result.clinical[0]["n_samples"] == "2" and result.clinical[0]["sample_types"] == "Metastasis;Primary"
    assert "more than one sample" in decision_text(result)


# --------------------------------------------------------------------------- #
# Orphans and clinical joins
# --------------------------------------------------------------------------- #
def test_orphan_sample_kept_with_na_patient_and_logged(tmp_path):
    rows = [maf_row(Tumor_Sample_Barcode="S1"), maf_row(Tumor_Sample_Barcode="GHOST"),
            maf_row(Tumor_Sample_Barcode="GHOST", Start_Position="9", End_Position="9")]
    result = parse_study(make_study(tmp_path, rows))
    assert [(r["sample_id"], r["patient_id"]) for r in result.variants] == [
        ("S1", "P1"), ("GHOST", "NA"), ("GHOST", "NA")]  # NA patient sorts last
    assert "2 variant row(s) from 1 sample(s)" in decision_text(result)
    assert [r["patient_id"] for r in result.clinical] == ["P1"]


def test_clinical_patient_without_samples_and_sample_without_patient_record(tmp_path):
    patients = [
        {"PATIENT_ID": "P1", "SEX": "Female", "OS_STATUS": "1:DECEASED", "OS_MONTHS": "12.5"},
        {"PATIENT_ID": "P2", "SEX": "Male", "OS_STATUS": "0:LIVING", "OS_MONTHS": "5"},
    ]
    samples = [
        {"PATIENT_ID": "P1", "SAMPLE_ID": "S1", "SAMPLE_TYPE": "Primary", "ONCOTREE_CODE": "LUAD"},
        {"PATIENT_ID": "P3", "SAMPLE_ID": "S3", "SAMPLE_TYPE": "", "ONCOTREE_CODE": "LUAD"},
    ]
    result = parse_study(make_study(tmp_path, patients=patients, samples=samples))
    clinical = {r["patient_id"]: r for r in result.clinical}
    assert clinical["P2"]["n_samples"] == "0" and clinical["P2"]["sample_ids"] == "NA"
    assert clinical["P3"]["os_qc"] == "MISSING_STATUS" and clinical["P3"]["os_status_raw"] == "NA"
    assert clinical["P3"]["sample_types"] == "NA" and clinical["P3"]["sex"] == "NA"
    text = decision_text(result)
    assert "no sample row" in text and "absent" not in text.replace("absent from", "")
    assert "appear in the sample table but not in the patient table" in text


def test_conflicting_clinical_duplicates_are_errors(tmp_path):
    patients = [
        {"PATIENT_ID": "P1", "SEX": "Female", "OS_STATUS": "1:DECEASED", "OS_MONTHS": "12.5"},
        {"PATIENT_ID": "P1", "SEX": "Female", "OS_STATUS": "0:LIVING", "OS_MONTHS": "12.5"},
    ]
    with pytest.raises(P.ParserError, match="PATIENT_ID P1 repeated with conflicting"):
        parse_study(make_study(tmp_path, patients=patients))
    samples = [
        {"PATIENT_ID": "P1", "SAMPLE_ID": "S1", "SAMPLE_TYPE": "Primary", "ONCOTREE_CODE": "LUAD"},
        {"PATIENT_ID": "P2", "SAMPLE_ID": "S1", "SAMPLE_TYPE": "Primary", "ONCOTREE_CODE": "LUAD"},
    ]
    with pytest.raises(P.ParserError, match="SAMPLE_ID S1 repeated with conflicting"):
        parse_study(make_study(tmp_path, samples=samples, name="s2"))


def test_identical_clinical_duplicates_are_tolerated(tmp_path):
    patient = {"PATIENT_ID": "P1", "SEX": "Female", "OS_STATUS": "1:DECEASED", "OS_MONTHS": "12.5"}
    sample = {"PATIENT_ID": "P1", "SAMPLE_ID": "S1", "SAMPLE_TYPE": "Primary", "ONCOTREE_CODE": "LUAD"}
    result = parse_study(make_study(tmp_path, patients=[patient, patient], samples=[sample, sample]))
    assert len(result.clinical) == 1 and result.clinical[0]["n_samples"] == "1"


def test_missing_ids_in_clinical_are_errors(tmp_path):
    with pytest.raises(P.ParserError, match="PATIENT_ID is missing"):
        parse_study(make_study(tmp_path, patients=[
            {"PATIENT_ID": "", "SEX": "Female", "OS_STATUS": "1:DECEASED", "OS_MONTHS": "1"}]))
    with pytest.raises(P.ParserError, match="PATIENT_ID and SAMPLE_ID must both be present"):
        parse_study(make_study(tmp_path, name="x", samples=[
            {"PATIENT_ID": "P1", "SAMPLE_ID": "NA", "SAMPLE_TYPE": "Primary", "ONCOTREE_CODE": "LUAD"}]))


def test_survival_logged_for_study(tmp_path):
    patients = [
        {"PATIENT_ID": "P1", "SEX": "F", "OS_STATUS": "1:DECEASED", "OS_MONTHS": "12.5"},
        {"PATIENT_ID": "P2", "SEX": "M", "OS_STATUS": "0:LIVING", "OS_MONTHS": "NA"},
    ]
    samples = [
        {"PATIENT_ID": "P1", "SAMPLE_ID": "S1", "SAMPLE_TYPE": "Primary", "ONCOTREE_CODE": "LUAD"},
        {"PATIENT_ID": "P2", "SAMPLE_ID": "S2", "SAMPLE_TYPE": "Primary", "ONCOTREE_CODE": "LUAD"},
    ]
    result = parse_study(make_study(tmp_path, patients=patients, samples=samples))
    assert "MISSING_MONTHS=1, OK=1" in decision_text(result)


# --------------------------------------------------------------------------- #
# SV / fusions
# --------------------------------------------------------------------------- #
def fusions(result):
    return [r for r in result.variants if r["record_type"] == tr.RECORD_FUSION]


def test_sv_site_columns_orientation_and_fields(tmp_path):
    sv = [
        sv_row(Sample_Id="S1", Site1_Hugo_Symbol="EML4", Site2_Hugo_Symbol="ALK"),
        sv_row(Sample_Id="S1", Site1_Hugo_Symbol="ROS1", Site2_Hugo_Symbol="CD74", Site1_Chromosome="chr6",
               Site2_Chromosome="chr5", Site1_Ensembl_Transcript_Id="ENST_ROS1", Site2_Ensembl_Transcript_Id="ENST_CD74"),
        sv_row(Sample_Id="S1", Site1_Hugo_Symbol="CD74", Site2_Hugo_Symbol="ROS1", Site1_Chromosome="5",
               Site2_Chromosome="6", Site1_Ensembl_Transcript_Id="ENST_CD74", Site2_Ensembl_Transcript_Id="ENST_ROS1"),
        sv_row(Sample_Id="S1", Site1_Hugo_Symbol="KIF5B", Site2_Hugo_Symbol="RET", Site1_Chromosome="10",
               Site2_Chromosome="10", Site1_Ensembl_Transcript_Id="ENST_KIF5B", Site2_Ensembl_Transcript_Id="ENST_RET"),
    ]
    result = parse_study(make_study(tmp_path, sv_rows=sv))
    got = {(r["gene"], r["sv_partner_gene"]): r for r in fusions(result)}
    # ALK on the Site2 side becomes `gene`; the duplicate ROS1 events collapse to one row.
    assert set(got) == {("ALK", "EML4"), ("ROS1", "CD74"), ("KIF5B", "RET")}
    assert result.stats["dup_exact:SOMATIC_FUSION"] == 1
    alk = got[("ALK", "EML4")]
    assert (alk["chrom"], alk["transcript_id"], alk["ncbi_build"]) == ("2", "ENST_ALK", "GRCh37")
    assert (alk["variant_type"], alk["variant_classification"], alk["is_nonsynonymous"]) == ("FUSION", "Fusion", "True")
    assert (alk["start"], alk["end"], alk["ref"], alk["alt"], alk["hgvs_g_hg19"]) == ("NA",) * 5
    assert (alk["t_ref_count"], alk["t_alt_count"], alk["t_depth"], alk["vaf"]) == ("NA",) * 4
    assert (alk["patient_id"], alk["data_origin"], alk["record_type"]) == ("P1", "REAL", tr.RECORD_FUSION)
    assert got[("ROS1", "CD74")]["chrom"] == "6" and got[("ROS1", "CD74")]["transcript_id"] == "ENST_ROS1"
    # non-driver pair keeps Site1 as gene
    assert got[("KIF5B", "RET")]["transcript_id"] == "ENST_KIF5B"


def test_sv_fusions_tier_through_tier_rules(tmp_path):
    result = parse_study(make_study(tmp_path, sv_rows=[sv_row(), sv_row(Site1_Hugo_Symbol="KIF5B", Site2_Hugo_Symbol="RET")]))
    tiers = {}
    for r in fusions(result):
        qc, _ = tr.qc_assess(r["t_ref_count"], r["t_alt_count"], r["record_type"])
        tiers[r["gene"]] = tr.variant_tier(r["gene"], r["hgvsp_short"], r["variant_classification"], r["record_type"], qc)
    assert tiers == {"ALK": "I", "KIF5B": "III"}


def test_sv_non_fusion_and_germline_rows_dropped_and_logged(tmp_path):
    sv = [
        sv_row(),
        sv_row(Site1_Hugo_Symbol="ALK", Site2_Hugo_Symbol="ALK"),  # intragenic
        sv_row(Site1_Hugo_Symbol="alk", Site2_Hugo_Symbol="ALK"),  # intragenic, case differs
        sv_row(Site1_Hugo_Symbol="ALK", Site2_Hugo_Symbol="NA"),  # intergenic partner
        sv_row(Site1_Hugo_Symbol="", Site2_Hugo_Symbol="ALK"),
        sv_row(SV_Status="GERMLINE", Site1_Hugo_Symbol="BRCA1", Site2_Hugo_Symbol="X1"),
    ]
    result = parse_study(make_study(tmp_path, sv_rows=sv))
    assert len(fusions(result)) == 1
    assert result.stats["sv_dropped:not_two_gene_fusion"] == 4
    assert result.stats["sv_dropped:status_GERMLINE"] == 1
    text = decision_text(result)
    assert "4 SV row(s) dropped (not_two_gene_fusion)" in text and "1 SV row(s) dropped (status_GERMLINE)" in text


def test_sv_gene1_gene2_layout(tmp_path):
    header = ["Sample_Id", "Gene1", "Gene2", "Class"]
    rows = [{"Sample_Id": "S1", "Gene1": "CD74", "Gene2": "ROS1", "Class": "TRANSLOCATION"}]
    result = parse_study(make_study(tmp_path, sv_rows=rows, sv_header=header))
    (row,) = fusions(result)
    assert (row["gene"], row["sv_partner_gene"], row["chrom"], row["transcript_id"], row["ncbi_build"]) == (
        "ROS1", "CD74", "NA", "NA", "NA")
    text = decision_text(result)
    assert "Gene1/Gene2" in text and "no NCBI_Build column" in text


def test_sv_alternative_sample_column_and_missing_status_column(tmp_path):
    header = ["Tumor_Sample_Barcode", "Site1_Hugo_Symbol", "Site2_Hugo_Symbol"]
    rows = [{"Tumor_Sample_Barcode": "S1", "Site1_Hugo_Symbol": "EML4", "Site2_Hugo_Symbol": "ALK"}]
    result = parse_study(make_study(tmp_path, sv_rows=rows, sv_header=header))
    assert len(fusions(result)) == 1 and fusions(result)[0]["patient_id"] == "P1"


@pytest.mark.parametrize(
    "header, message",
    [
        (["Site1_Hugo_Symbol", "Site2_Hugo_Symbol"], "missing sample column"),
        (["Sample_Id", "Site1_Hugo_Symbol"], "missing gene columns"),
        (["Sample_Id", "Fusion"], "missing gene columns"),
    ],
)
def test_sv_unrecognized_layout_is_an_error(tmp_path, header, message):
    with pytest.raises(P.ParserError, match=rf"data_sv\.txt: {message}"):
        parse_study(make_study(tmp_path, sv_rows=[{h: "x" for h in header}], sv_header=header))


def test_sv_grch38_is_a_hard_error(tmp_path):
    with pytest.raises(P.ParserError, match=r"data_sv\.txt line 2.*GRCh38"):
        parse_study(make_study(tmp_path, sv_rows=[sv_row(NCBI_Build="GRCh38")]))


def test_sv_orphan_sample_and_missing_sample(tmp_path):
    result = parse_study(make_study(tmp_path, sv_rows=[sv_row(Sample_Id="GHOST")]))
    assert fusions(result)[0]["patient_id"] == "NA" and result.stats["orphan_rows"] == 1
    with pytest.raises(P.ParserError, match="Sample_Id is missing"):
        parse_study(make_study(tmp_path, sv_rows=[sv_row(Sample_Id="")], name="m"))


def test_sv_invalid_chromosome_degrades_to_na_not_error(tmp_path):
    result = parse_study(make_study(tmp_path, sv_rows=[sv_row(Site2_Chromosome="GL000207.1")]))
    assert fusions(result)[0]["chrom"] == "NA"


def test_missing_sv_file_is_logged_for_real_cohorts(tmp_path):
    result = parse_study(make_study(tmp_path))
    assert "data_sv.txt not found" in decision_text(result)
    assert fusions(result) == []


# --------------------------------------------------------------------------- #
# Hybrid cohort extension columns
# --------------------------------------------------------------------------- #
def test_hybrid_spikeins_and_pgx_rows(tmp_path):
    header = MAF_HEADER + EXTENSION_HEADER
    rows = [
        maf_row(),  # real row without extension values
        maf_row(Start_Position="55249071", End_Position="55249071", Reference_Allele="C", Tumor_Seq_Allele2="T",
                HGVSp_Short="p.T790M", t_ref_count="2470", t_alt_count="30", data_origin="SYNTHETIC",
                record_type="SOMATIC_SNV_INDEL"),
        {"Hugo_Symbol": "DPYD", "NCBI_Build": "NA", "Chromosome": "NA", "Start_Position": "NA", "End_Position": "NA",
         "Reference_Allele": "NA", "Tumor_Seq_Allele2": "NA", "Variant_Classification": "NA", "Variant_Type": "NA",
         "Tumor_Sample_Barcode": "S1", "t_ref_count": "NA", "t_alt_count": "NA", "record_type": "GERMLINE_PGX",
         "data_origin": "REAL", "pgx_diplotype": "*2A/*2A", "pgx_phenotype": "Poor Metabolizer"},
        {"Hugo_Symbol": "ALK", "NCBI_Build": "GRCh37", "Chromosome": "chr2", "Start_Position": "NA",
         "End_Position": "NA", "Reference_Allele": "NA", "Tumor_Seq_Allele2": "NA", "Variant_Classification": "Fusion",
         "Variant_Type": "FUSION", "Tumor_Sample_Barcode": "S1", "t_ref_count": "NA", "t_alt_count": "NA",
         "record_type": "SOMATIC_FUSION", "data_origin": "SYNTHETIC", "sv_partner_gene": "EML4"},
    ]
    result = parse_study(make_study(tmp_path, rows, maf_header=header), cohort="hybrid")
    by_type = {}
    for r in result.variants:
        by_type.setdefault((r["record_type"], r["gene"]), r)
    assert by_type[("SOMATIC_SNV_INDEL", "EGFR")]["data_origin"] in {"REAL", "SYNTHETIC"}
    origins = sorted((r["hgvsp_short"], r["data_origin"]) for r in result.variants if r["record_type"] == "SOMATIC_SNV_INDEL")
    assert origins == [("p.L858R", "REAL"), ("p.T790M", "SYNTHETIC")]
    pgx = by_type[("GERMLINE_PGX", "DPYD")]
    assert (pgx["data_origin"], pgx["pgx_diplotype"], pgx["pgx_phenotype"], pgx["patient_id"]) == (
        "SYNTHETIC", "*2A/*2A", "Poor Metabolizer", "P1")
    assert (pgx["chrom"], pgx["ncbi_build"], pgx["t_depth"], pgx["hgvs_g_hg19"]) == ("NA",) * 4
    fusion = by_type[("SOMATIC_FUSION", "ALK")]
    assert (fusion["chrom"], fusion["sv_partner_gene"], fusion["data_origin"], fusion["ncbi_build"]) == (
        "2", "EML4", "SYNTHETIC", "GRCh37")
    assert result.stats["pgx_origin_overridden"] == 1
    assert "always labelled data_origin=SYNTHETIC" in decision_text(result)
    assert all(key.startswith("01-hybrid-") for key, _ in result.decisions)


@pytest.mark.parametrize(
    "overrides, message",
    [
        ({"data_origin": "MAYBE"}, "data_origin must be REAL or SYNTHETIC"),
        ({"record_type": "SOMATIC_CNV"}, "unknown record_type"),
    ],
)
def test_hybrid_invalid_extension_values(tmp_path, overrides, message):
    with pytest.raises(P.ParserError, match=message):
        parse_study(make_study(tmp_path, [maf_row(**overrides)], maf_header=MAF_HEADER + EXTENSION_HEADER), cohort="hybrid")


def test_hybrid_pgx_and_fusion_rows_missing_required_fields(tmp_path):
    header = MAF_HEADER + EXTENSION_HEADER
    with pytest.raises(P.ParserError, match="GERMLINE_PGX rows need"):
        parse_study(make_study(tmp_path, [maf_row(record_type="GERMLINE_PGX", pgx_diplotype="*1/*1")], maf_header=header),
                    cohort="hybrid")
    with pytest.raises(P.ParserError, match="SOMATIC_FUSION rows need"):
        parse_study(make_study(tmp_path, [maf_row(record_type="SOMATIC_FUSION")], maf_header=header, name="f"),
                    cohort="hybrid")


# --------------------------------------------------------------------------- #
# Default input directory and CLI
# --------------------------------------------------------------------------- #
def test_default_input_dir_resolution(tmp_path):
    assert P.default_input_dir("toy", tmp_path) == (tmp_path / "data" / "toy", None)
    assert P.default_input_dir("hybrid", tmp_path) == (tmp_path / "data" / "hybrid", None)
    study = tmp_path / "data" / "raw" / "luad_mskimpact_2021"
    assert P.default_input_dir(LUAD, tmp_path) == (study, None)  # nothing present: study dir (error follows)
    (tmp_path / "data" / "raw").mkdir(parents=True)
    (tmp_path / "data" / "raw" / "data_mutations.txt").write_text("x", encoding="utf-8")
    path, note = P.default_input_dir(LUAD, tmp_path)
    assert path == tmp_path / "data" / "raw" and "directly in data/raw" in note
    study.mkdir()
    (study / "data_mutations.txt").write_text("x", encoding="utf-8")
    assert P.default_input_dir(LUAD, tmp_path) == (study, None)  # study folder wins


def test_cli_toy_roundtrip_and_idempotent_decisions(toy_dir, tmp_path):
    out, decisions = tmp_path / "out", tmp_path / "DECISIONS.md"
    args = ["--cohort", "toy", "--input-dir", str(toy_dir), "--output-dir", str(out), "--decisions", str(decisions)]
    assert P.main(args) == 0
    first_files = {n: (out / n).read_bytes() for n in ("toy_variants_parsed.tsv", "toy_clinical_parsed.tsv")}
    first_decisions = decisions.read_text(encoding="utf-8")
    assert first_decisions.startswith("# DECISIONS.md") and "[01-toy-genome-build]" in first_decisions
    assert P.main(args) == 0
    assert decisions.read_text(encoding="utf-8") == first_decisions
    assert {n: (out / n).read_bytes() for n in first_files} == first_files


def test_cli_appends_to_existing_decisions_without_clobbering(toy_dir, tmp_path):
    decisions = tmp_path / "DECISIONS.md"
    decisions.write_text("# DECISIONS.md\n\n- [00-1] (00_make_toy_data.py) existing entry", encoding="utf-8")
    assert P.main(["--cohort", "toy", "--input-dir", str(toy_dir), "--output-dir", str(tmp_path / "o"),
                   "--decisions", str(decisions)]) == 0
    text = decisions.read_text(encoding="utf-8")
    assert "- [00-1] (00_make_toy_data.py) existing entry\n- [01-toy-" in text


def test_cli_no_decisions_flag(toy_dir, tmp_path):
    decisions = tmp_path / "DECISIONS.md"
    assert P.main(["--cohort", "toy", "--input-dir", str(toy_dir), "--output-dir", str(tmp_path / "o"),
                   "--decisions", str(decisions), "--no-decisions"]) == 0
    assert not decisions.exists()


def test_cli_hard_failure_writes_nothing_and_returns_1(tmp_path, capsys):
    study = make_study(tmp_path, [maf_row(NCBI_Build="GRCh38")])
    out, decisions = tmp_path / "out", tmp_path / "DECISIONS.md"
    code = P.main(["--cohort", LUAD, "--input-dir", str(study), "--output-dir", str(out), "--decisions", str(decisions)])
    assert code == 1
    assert "ERROR:" in capsys.readouterr().err
    assert not out.exists() and not decisions.exists()


def test_cli_luad_study_end_to_end(tmp_path):
    study = make_study(tmp_path, [maf_row()], sv_rows=[sv_row()])
    out = tmp_path / "out"
    assert P.main(["--cohort", LUAD, "--input-dir", str(study), "--output-dir", str(out), "--no-decisions"]) == 0
    cols, rows = read_tsv(out / f"{LUAD}_variants_parsed.tsv")
    assert cols == P.VARIANT_COLUMNS
    assert Counter(r["record_type"] for r in rows) == {"SOMATIC_SNV_INDEL": 1, "SOMATIC_FUSION": 1}
    cols, rows = read_tsv(out / f"{LUAD}_clinical_parsed.tsv")
    assert cols == P.CLINICAL_COLUMNS and len(rows) == 1


def test_cli_rejects_unknown_cohort():
    with pytest.raises(SystemExit):
        P.main(["--cohort", "bogus"])
