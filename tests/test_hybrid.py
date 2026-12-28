"""Tests for scripts/05_make_hybrid_cohort.py.

Covers the deterministic selection helpers, the eligibility rules, the exact file layout (real rows tagged
REAL, synthetic rows tagged SYNTHETIC, real inputs never modified), reproducibility, error handling, the CLI,
and the whole flow hybrid files -> 01 parse -> 02 query selection -> 03 tiering -> 04 Kaplan-Meier (when R is
available). No test touches the network.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import shutil
import subprocess
import sys
import urllib.request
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
H = _load_script("make_hybrid_cohort", "05_make_hybrid_cohort.py")

LUAD = "luad_mskimpact_2021"


@pytest.fixture(autouse=True)
def no_network(monkeypatch):
    def blocked(*args, **kwargs):
        raise AssertionError("network access attempted in a test")

    monkeypatch.setattr(urllib.request, "urlopen", blocked)


# --------------------------------------------------------------------------- #
# A small real-looking study
# --------------------------------------------------------------------------- #
MAF_HEADER = [
    "Hugo_Symbol", "Entrez_Gene_Id", "Center", "NCBI_Build", "Chromosome", "Start_Position", "End_Position",
    "Strand", "Variant_Classification", "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1",
    "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "Mutation_Status", "HGVSp_Short", "Transcript_ID",
    "t_ref_count", "t_alt_count", "n_ref_count",
]
SV_HEADER = ["Sample_Id", "SV_Status", "Site1_Hugo_Symbol", "Site2_Hugo_Symbol", "NCBI_Build", "Class"]
CHANGES = {
    "L858R": ("EGFR", "7", 55259515, "T", "G", "p.L858R"),
    "R175H": ("TP53", "17", 7578406, "C", "T", "p.R175H"),
    "G12C": ("KRAS", "12", 25398285, "C", "A", "p.G12C"),
}


def maf_line(sample, change, ref_count=700, alt_count=300):
    gene, chrom, pos, ref, alt, protein = CHANGES[change]
    values = {
        "Hugo_Symbol": gene, "Entrez_Gene_Id": "0", "Center": "MSK", "NCBI_Build": "GRCh37", "Chromosome": chrom,
        "Start_Position": str(pos), "End_Position": str(pos), "Strand": "+",
        "Variant_Classification": "Missense_Mutation", "Variant_Type": "SNP", "Reference_Allele": ref,
        "Tumor_Seq_Allele1": ref, "Tumor_Seq_Allele2": alt, "Tumor_Sample_Barcode": sample, "Mutation_Status": "SOMATIC",
        "HGVSp_Short": protein, "Transcript_ID": "ENST1", "t_ref_count": str(ref_count), "t_alt_count": str(alt_count),
        "n_ref_count": "50",
    }
    return "\t".join(values[c] for c in MAF_HEADER)


# patient -> (change or None, OS_STATUS, OS_MONTHS, samples)
REAL_PATIENTS = {
    **{f"P{i:02d}": ("L858R", f"{i % 2}:{'LIVING' if i % 2 == 0 else 'DECEASED'}", f"{10 + i}.5", [f"S{i:02d}"]) for i in range(1, 7)},
    "P07": ("R175H", "1:DECEASED", "8.5", ["S07"]),
    "P08": ("R175H", "0:LIVING", "21.0", ["S08"]),
    "P09": ("R175H", "1:DECEASED", "13.5", ["S09"]),
    "P10": ("R175H", "0:LIVING", "30.5", ["S10"]),
    "P11": ("R175H", "NA", "12.0", ["S11"]),          # MISSING_STATUS: not eligible
    "P12": (None, "1:DECEASED", "9.5", ["S12"]),
    "P13": (None, "0:LIVING", "25.5", ["S13a", "S13b"]),
    "P14": ("G12C", "1:DECEASED", "17.5", ["S14"]),
    "P15": ("R175H", "0:LIVING", "0", ["S15"]),        # ZERO_MONTHS: eligible
    "P16": (None, "1:DECEASED", "4.5", []),            # no sample: not eligible
}
TIER_I = {"P01", "P02", "P03", "P04", "P05", "P06", "P14"}
ELIGIBLE = ["P07", "P08", "P09", "P10", "P12", "P13", "P15"]


def build_real_study(base, crlf=False, with_sv=True, name="real"):
    study = Path(base) / name
    study.mkdir(parents=True, exist_ok=True)
    eol = "\r\n" if crlf else "\n"
    maf = ["#version 2.4", "\t".join(MAF_HEADER)]
    for patient, (change, _status, _months, samples) in REAL_PATIENTS.items():
        if change:
            for sample in samples[:1]:
                maf.append(maf_line(sample, change))
    patient_lines = ["#Patient Identifier\tSex", "#STRING\tSTRING", "PATIENT_ID\tSEX\tOS_STATUS\tOS_MONTHS"]
    sample_lines = ["#Patient Identifier\tSample Identifier", "#STRING\tSTRING",
                    "PATIENT_ID\tSAMPLE_ID\tSAMPLE_TYPE\tONCOTREE_CODE\tGENE_PANEL"]
    for patient, (_change, status, months, samples) in REAL_PATIENTS.items():
        patient_lines.append(f"{patient}\tFemale\t{status}\t{months}")
        sample_lines += [f"{patient}\t{s}\tPrimary\tLUAD\tIMPACT468" for s in samples]
    (study / "data_mutations.txt").write_bytes((eol.join(maf) + eol).encode("utf-8"))
    (study / "data_clinical_patient.txt").write_bytes((eol.join(patient_lines) + eol).encode("utf-8"))
    (study / "data_clinical_sample.txt").write_bytes((eol.join(sample_lines) + eol).encode("utf-8"))
    if with_sv:
        sv = ["\t".join(SV_HEADER), "\t".join(["S01", "SOMATIC", "EML4", "ALK", "GRCh37", "TRANSLOCATION"])]
        (study / "data_sv.txt").write_bytes((eol.join(sv) + eol).encode("utf-8"))
    return study


def hash_tree(directory):
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(Path(directory).iterdir())}


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames), list(reader)


@pytest.fixture(scope="module")
def env(tmp_path_factory):
    base = tmp_path_factory.mktemp("hybrid_env")
    study = build_real_study(base)
    tables = base / "tables"
    P.write_outputs(P.parse_cohort(LUAD, study), LUAD, tables)
    assert T.main(["--cohort", LUAD, "--tables-dir", str(tables), "--no-decisions"]) == 0
    real_hash = hash_tree(study)
    out = base / "hybrid"
    result = H.build_hybrid(study, out, tables / f"{LUAD}_patient_tiers.tsv", n_resistance=4, pgx_fraction=0.5, seed=42)
    return {"base": base, "study": study, "tables": tables, "out": out, "result": result, "real_hash": real_hash,
            "tiers": tables / f"{LUAD}_patient_tiers.tsv"}


# --------------------------------------------------------------------------- #
# Deterministic helpers
# --------------------------------------------------------------------------- #
def test_unit_is_deterministic_bounded_and_pinned():
    assert H.unit(42, "ctdna-depth", "P-007") == H.unit(42, "ctdna-depth", "P-007")
    assert H.unit(42, "ctdna-depth", "P-007") == 0.22198833923165262  # regression pin: SHA-256 based, not random-module
    assert H.unit(7, "a", "b") == 0.034002922731833474
    values = [H.unit(1, "s", i) for i in range(2000)]
    assert all(0.0 <= v < 1.0 for v in values) and len(set(values)) == 2000
    assert 0.45 < sum(values) / len(values) < 0.55
    assert H.unit(1, "s", "x") != H.unit(2, "s", "x") != H.unit(1, "t", "x")


def test_ranked_is_a_reproducible_permutation():
    items = [f"P{i}" for i in range(30)]
    first = H.ranked(items, 42, "stream")
    assert sorted(first) == sorted(items) and first == H.ranked(items, 42, "stream")
    assert first == H.ranked(list(reversed(items)), 42, "stream")  # independent of input order
    assert first != H.ranked(items, 43, "stream") and first != H.ranked(items, 42, "other")
    assert H.ranked(["a", "b", "c", "d", "e"], 42, "ctdna-select") == ["b", "d", "e", "a", "c"]  # pin


def test_module_does_not_use_the_random_module():
    source = (SCRIPTS / "05_make_hybrid_cohort.py").read_text(encoding="utf-8")
    assert "import random" not in source and "from random" not in source


@pytest.mark.parametrize("depth", [200, 1500, 1999, 2000, 2001, 4000])
def test_clamp_low_vaf_boundaries(depth):
    lowest, highest = -(-depth // 200), (depth - 1) // 20
    assert H.clamp_low_vaf(depth, 0) == lowest and H.clamp_low_vaf(depth, 10**6) == highest
    assert H.clamp_low_vaf(depth, lowest - 1) == lowest
    assert lowest * 200 >= depth and (lowest - 1) * 200 < depth  # VAF >= 0.005 exactly at the bound
    assert highest * 20 < depth and (highest + 1) * 20 >= depth  # VAF < 0.05 exactly at the bound
    for alt in range(lowest, min(highest, lowest + 40) + 1):
        assert H.clamp_low_vaf(depth, alt) == alt


def test_draw_ctdna_counts_always_low_vaf_and_pass_qc():
    low, high = H.CTDNA_DEPTH_RANGE
    seen = set()
    for i in range(600):
        patient = f"P-{i:04d}"
        depth, alt = H.draw_ctdna_counts(42, patient)
        assert (depth, alt) == H.draw_ctdna_counts(42, patient)
        assert low <= depth <= high and alt * 200 >= depth and alt * 20 < depth
        assert tr.qc_assess(depth - alt, alt) == ("PASS", "OK")
        assert tr.vaf_band(depth - alt, alt) == "LOW"
        seen.add((depth, alt))
    assert len(seen) > 500
    assert H.draw_ctdna_counts(42, "P-007") == (2055, 81)  # pin
    assert H.draw_ctdna_counts(43, "P-007") != (2055, 81)


@pytest.mark.parametrize("n, expected", [(0, {}), (1, {"poor": 1}), (5, {"poor": 1, "intermediate": 1, "normal": 3}),
                                         (20, {"poor": 1, "intermediate": 3, "normal": 16}),
                                         (46, {"poor": 2, "intermediate": 7, "normal": 37})])
def test_allocate_phenotypes_counts(n, expected):
    labels = H.allocate_phenotypes(n, H.PGX_SHARES["DPYD"], 42, "pgx-DPYD")
    assert dict(Counter(labels)) == expected and len(labels) == n
    assert labels == H.allocate_phenotypes(n, H.PGX_SHARES["DPYD"], 42, "pgx-DPYD")


def test_allocate_phenotypes_order_depends_on_seed_and_stream():
    a = H.allocate_phenotypes(40, H.PGX_SHARES["UGT1A1"], 42, "pgx-UGT1A1")
    assert a != H.allocate_phenotypes(40, H.PGX_SHARES["UGT1A1"], 43, "pgx-UGT1A1")
    assert a != H.allocate_phenotypes(40, H.PGX_SHARES["UGT1A1"], 42, "pgx-DPYD")
    assert H.allocate_phenotypes(5, (0.05, 0.15), 42, "pgx-DPYD") == ["normal", "normal", "normal", "poor", "intermediate"]


# --------------------------------------------------------------------------- #
# Constants agree with the rest of the pipeline
# --------------------------------------------------------------------------- #
def test_resistance_variants_are_tier_ii_and_match_the_verified_toy_coordinates():
    toy = {"EGFR T790M": gen.EGFR_T790M, "EGFR C797S": gen.EGFR_C797S, "KRAS G12D": gen.KRAS_G12D}
    assert [v.name for v in H.RESISTANCE_VARIANTS] == list(toy)
    for variant in H.RESISTANCE_VARIANTS:
        reference = toy[variant.name]
        assert (variant.gene, variant.chrom, variant.start, variant.ref, variant.alt, variant.hgvsp) == (
            reference["gene"], reference["chrom"], reference["start"], reference["ref"], reference["alt"], reference["hgvsp"])
        assert variant.hgvs_g_hg19 == P.build_hgvs_g_hg19(variant.chrom, variant.start, variant.start, variant.ref,
                                                          variant.alt, "SNP")
        assert variant.transcript == gen.TRANSCRIPTS[variant.gene]
        assert tr.variant_tier(variant.gene, variant.hgvsp, "Missense_Mutation", tr.RECORD_SNV_INDEL, "PASS") == "II"


def test_pgx_profiles_flag_only_poor_metabolizers():
    for gene, profiles in H.PGX_PROFILES.items():
        flags = {label: tr.pgx_flag(gene, phenotype, tr.RECORD_PGX) for label, (_d, phenotype) in profiles.items()}
        assert flags == {"poor": "CHEMO_TOXICITY_HIGH_RISK", "intermediate": "NONE", "normal": "NONE"}
    assert set(H.PGX_PROFILES) == set(tr.PGX_GENES)


def test_columns_match_the_parser():
    assert H.EXTENSION_COLUMNS == ("record_type", "data_origin", "sv_partner_gene", "pgx_diplotype", "pgx_phenotype")
    assert set(H.EXTENSION_COLUMNS) <= set(P.VARIANT_COLUMNS)
    assert H.REQUIRED_MAF_COLUMNS == P.MAF_REQUIRED
    assert H.SOURCE_COHORT == LUAD and H.CTDNA_SUFFIX == "-ctDNA-SYN"


# --------------------------------------------------------------------------- #
# Planning rules
# --------------------------------------------------------------------------- #
def make_inputs():
    tiers = {
        "A": ("I", "OK"), "B": ("III", "OK"), "C": ("NONE", "ZERO_MONTHS"), "D": ("III", "MISSING_STATUS"),
        "E": ("II", "OK"), "F": ("III", "NEGATIVE_MONTHS"), "G": ("III", "OK"), "H": ("NONE", "MISSING_MONTHS"),
        "I": ("III", "OK"),
    }
    samples = {"A": ["A1"], "B": ["B2", "B1"], "C": ["C1"], "D": ["D1"], "E": ["E1"], "F": ["F1"], "H": ["H1"],
               "I": [], "Z": ["Z1"]}  # G has no sample table entry, Z is not in the tiers table
    return tiers, samples


def test_eligibility_excludes_tier_i_bad_os_missing_samples_and_unknown_patients():
    tiers, samples = make_inputs()
    plan = H.plan_spikeins(tiers, samples, 99, 0.0, 42)
    assert sorted(plan.eligible) == ["B", "C", "E"]  # II counts as non-Tier-I; ZERO_MONTHS is usable
    assert sorted(s.patient_id for s in plan.ctdna) == ["B", "C", "E"]
    assert plan.counts == {"patients_with_samples": 8, "non_tier_i": 6, "eligible": 3, "requested": 99, "ctdna": 3,
                           "pgx_patients": 0}
    assert plan.pgx == []


def test_requested_count_caps_zero_and_negative_values():
    tiers, samples = make_inputs()
    assert len(H.plan_spikeins(tiers, samples, 2, 0.0, 42).ctdna) == 2
    assert H.plan_spikeins(tiers, samples, 0, 0.0, 42).ctdna == []
    assert H.plan_spikeins(tiers, samples, -3, 0.0, 42).ctdna == []
    assert H.plan_spikeins({"A": ("I", "OK")}, {"A": ["A1"]}, 5, 0.0, 42).ctdna == []  # nobody eligible


def test_ctdna_spikes_cycle_variants_and_use_new_sample_ids():
    tiers = {f"P{i:02d}": ("III", "OK") for i in range(10)}
    samples = {p: [p + "-T01"] for p in tiers}
    plan = H.plan_spikeins(tiers, samples, 6, 0.0, 42)
    assert Counter(s.variant.name for s in plan.ctdna) == {"EGFR T790M": 2, "EGFR C797S": 2, "KRAS G12D": 2}
    for spike in plan.ctdna:
        assert spike.sample_id == spike.patient_id + "-ctDNA-SYN" and spike.sample_id not in sum(samples.values(), [])
        assert tr.qc_assess(spike.depth - spike.alt_count, spike.alt_count)[0] == "PASS"
    assert [s.patient_id for s in plan.ctdna] == sorted(s.patient_id for s in plan.ctdna)


def test_pgx_plan_places_both_genes_on_the_first_sample_with_poor_calls_for_each_gene():
    tiers = {f"P{i:03d}": ("I", "OK") for i in range(60)}
    samples = {p: [p + "-T02", p + "-T01"] for p in tiers}
    plan = H.plan_spikeins(tiers, samples, 0, 0.5, 42)
    patients = sorted({c.patient_id for c in plan.pgx})
    assert len(patients) == 30 == plan.counts["pgx_patients"]
    assert len(plan.pgx) == 60
    for patient in patients:
        calls = [c for c in plan.pgx if c.patient_id == patient]
        assert sorted(c.gene for c in calls) == ["DPYD", "UGT1A1"]
        assert {c.sample_id for c in calls} == {patient + "-T01"}
    for gene in ("DPYD", "UGT1A1"):
        phenotypes = Counter(c.phenotype for c in plan.pgx if c.gene == gene)
        assert phenotypes["Poor Metabolizer"] >= 1 and sum(phenotypes.values()) == 30
    assert [(c.patient_id, c.gene) for c in plan.pgx] == sorted((c.patient_id, c.gene) for c in plan.pgx)
    assert len(H.plan_spikeins(tiers, samples, 0, 1.0, 42).pgx) == 120
    assert H.plan_spikeins(tiers, samples, 0, 0.0, 42).pgx == []


def test_resistance_and_pgx_selections_are_independent_streams():
    tiers = {f"P{i:03d}": ("III", "OK") for i in range(40)}
    samples = {p: [p + "-T01"] for p in tiers}
    base = H.plan_spikeins(tiers, samples, 5, 0.5, 42)
    more_resistance = H.plan_spikeins(tiers, samples, 9, 0.5, 42)
    assert base.pgx == more_resistance.pgx  # changing n_resistance never reshuffles PGx
    assert {s.patient_id for s in base.ctdna} <= {s.patient_id for s in more_resistance.ctdna}  # prefix of one ranking
    other_fraction = H.plan_spikeins(tiers, samples, 5, 0.25, 42)
    assert base.ctdna == other_fraction.ctdna
    assert H.plan_spikeins(tiers, samples, 5, 0.5, 43).ctdna != base.ctdna


# --------------------------------------------------------------------------- #
# Written files
# --------------------------------------------------------------------------- #
def test_output_directory_contents_and_real_inputs_untouched(env):
    assert sorted(p.name for p in env["out"].iterdir()) == sorted(
        ["data_mutations.txt", "data_clinical_sample.txt", "data_clinical_patient.txt", "data_sv.txt", "spikein_manifest.tsv"])
    assert hash_tree(env["study"]) == env["real_hash"]  # real files are never modified
    for name in ("data_clinical_patient.txt", "data_sv.txt"):
        assert (env["out"] / name).read_bytes() == (env["study"] / name).read_bytes()


def test_output_files_are_lf_only_even_for_crlf_input(env, tmp_path):
    for path in env["out"].iterdir():
        if path.name not in ("data_clinical_patient.txt", "data_sv.txt"):
            assert b"\r" not in path.read_bytes(), path.name
    study = build_real_study(tmp_path, crlf=True)
    tiers = env["tiers"]
    out = tmp_path / "out"
    H.build_hybrid(study, out, tiers, 4, 0.5, 42)
    for name in ("data_mutations.txt", "data_clinical_sample.txt", "spikein_manifest.tsv"):
        raw = (out / name).read_bytes()
        assert b"\r" not in raw and raw.endswith(b"\n"), name
    # same content as the LF run
    for name in ("data_mutations.txt", "data_clinical_sample.txt", "spikein_manifest.tsv"):
        assert (out / name).read_bytes() == (env["out"] / name).read_bytes(), name


def test_mutation_file_real_rows_are_preserved_and_tagged_real(env):
    original = (env["study"] / "data_mutations.txt").read_text(encoding="utf-8").splitlines()
    produced = (env["out"] / "data_mutations.txt").read_text(encoding="utf-8").splitlines()
    assert produced[0] == original[0] == "#version 2.4"
    header = produced[1].split("\t")
    assert header == MAF_HEADER + list(H.EXTENSION_COLUMNS)
    n_real = len(original) - 2
    assert env["result"].stats["real_rows"] == n_real
    for before, after in zip(original[2:], produced[2:2 + n_real]):
        assert after == before + "\t" + "\t".join(["SOMATIC_SNV_INDEL", "REAL", "", "", ""])
    synthetic = produced[2 + n_real:]
    plan = env["result"].plan
    assert len(synthetic) == len(plan.ctdna) + len(plan.pgx)
    assert all(len(line.split("\t")) == len(header) for line in produced[2:])


def test_synthetic_mutation_rows_are_complete_and_tagged_synthetic(env):
    lines = (env["out"] / "data_mutations.txt").read_text(encoding="utf-8").splitlines()[1:]
    header = lines[0].split("\t")
    rows = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
    synthetic = [r for r in rows if r["data_origin"] == "SYNTHETIC"]
    real = [r for r in rows if r["data_origin"] == "REAL"]
    assert len(synthetic) + len(real) == len(rows) and not [r for r in rows if r["data_origin"] not in ("REAL", "SYNTHETIC")]
    plan = env["result"].plan
    ctdna = [r for r in synthetic if r["record_type"] == "SOMATIC_SNV_INDEL"]
    assert len(ctdna) == len(plan.ctdna) == 4
    for row, spike in zip(sorted(ctdna, key=lambda r: r["Tumor_Sample_Barcode"]), plan.ctdna):
        v = spike.variant
        assert (row["Hugo_Symbol"], row["Chromosome"], row["Start_Position"], row["End_Position"], row["Reference_Allele"],
                row["Tumor_Seq_Allele2"], row["HGVSp_Short"], row["Transcript_ID"], row["NCBI_Build"]) == (
            v.gene, v.chrom, str(v.start), str(v.start), v.ref, v.alt, v.hgvsp, v.transcript, "GRCh37")
        assert row["Tumor_Sample_Barcode"] == spike.sample_id and row["Center"] == "SYNTHETIC_SPIKE_IN"
        assert (row["Variant_Classification"], row["Variant_Type"], row["Mutation_Status"]) == ("Missense_Mutation", "SNP", "SOMATIC")
        assert int(row["t_ref_count"]) + int(row["t_alt_count"]) == spike.depth and int(row["t_alt_count"]) == spike.alt_count
        assert row["Tumor_Seq_Allele1"] == v.ref and row["n_ref_count"] == ""
    pgx = [r for r in synthetic if r["record_type"] == "GERMLINE_PGX"]
    assert len(pgx) == len(plan.pgx) == 16
    for row in pgx:
        assert row["Hugo_Symbol"] in ("DPYD", "UGT1A1") and row["pgx_diplotype"] and row["pgx_phenotype"]
        assert row["Chromosome"] == "" and row["t_alt_count"] == ""
    assert all(r["sv_partner_gene"] == "" for r in rows)
    real_samples = {s for _p, (_c, _st, _m, samples) in REAL_PATIENTS.items() for s in samples}
    assert {r["Tumor_Sample_Barcode"] for r in pgx} <= real_samples  # germline calls sit on real samples


def test_sample_file_appends_ctdna_samples_only(env):
    original = (env["study"] / "data_clinical_sample.txt").read_text(encoding="utf-8").splitlines()
    produced = (env["out"] / "data_clinical_sample.txt").read_text(encoding="utf-8").splitlines()
    n = len(original)
    assert produced[:n] == original  # comments, header and every real row verbatim
    header = original[2].split("\t")
    added = [dict(zip(header, line.split("\t"))) for line in produced[n:]]
    assert len(added) == 4
    for row, spike in zip(sorted(added, key=lambda r: r["PATIENT_ID"]), env["result"].plan.ctdna):
        assert (row["PATIENT_ID"], row["SAMPLE_ID"], row["SAMPLE_TYPE"], row["ONCOTREE_CODE"], row["GENE_PANEL"]) == (
            spike.patient_id, spike.sample_id, "Plasma ctDNA (SYNTHETIC)", "LUAD", "")


def test_manifest_lists_every_synthetic_record(env):
    cols, rows = read_tsv(env["out"] / "spikein_manifest.tsv")
    assert cols == H.MANIFEST_COLUMNS
    assert Counter(r["kind"] for r in rows) == {"CTDNA_RESISTANCE": 4, "PGX": 16}
    assert {r["data_origin"] for r in rows} == {"SYNTHETIC"} and {r["seed"] for r in rows} == {"42"}
    for row in rows:
        if row["kind"] == "CTDNA_RESISTANCE":
            vaf = int(row["t_alt_count"]) / int(row["t_depth"])
            assert 0.005 <= vaf < 0.05 and float(row["vaf"]) == vaf and row["hgvs_g_hg19"].startswith("chr")
        else:
            assert row["variant"] == row["t_depth"] == "NA" and row["pgx_phenotype"] != "NA"


def test_eligible_patients_in_the_fixture(env):
    plan = env["result"].plan
    assert sorted(plan.eligible) == ELIGIBLE
    assert plan.counts == {"patients_with_samples": 15, "non_tier_i": 8, "eligible": 7, "requested": 4, "ctdna": 4,
                           "pgx_patients": 8}
    assert not ({s.patient_id for s in plan.ctdna} & TIER_I)
    assert not ({s.patient_id for s in plan.ctdna} & {"P11", "P16"})


def test_rebuild_is_byte_identical_and_seed_changes_output(env, tmp_path):
    again = tmp_path / "again"
    H.build_hybrid(env["study"], again, env["tiers"], 4, 0.5, 42)
    assert hash_tree(again) == hash_tree(env["out"])
    other = tmp_path / "other"
    H.build_hybrid(env["study"], other, env["tiers"], 4, 0.5, 43)
    assert hash_tree(other)["spikein_manifest.tsv"] != hash_tree(env["out"])["spikein_manifest.tsv"]
    assert hash_tree(other)["data_clinical_patient.txt"] == hash_tree(env["out"])["data_clinical_patient.txt"]


def test_stale_outputs_are_removed_on_rebuild(env, tmp_path):
    out = tmp_path / "out"
    H.build_hybrid(env["study"], out, env["tiers"], 4, 0.5, 42)
    assert (out / "data_sv.txt").exists()
    no_sv = build_real_study(tmp_path, with_sv=False, name="real_no_sv")
    H.build_hybrid(no_sv, out, env["tiers"], 4, 0.5, 42)
    assert not (out / "data_sv.txt").exists()
    assert sorted(x.name for x in out.iterdir()) == sorted(
        ["data_mutations.txt", "data_clinical_sample.txt", "data_clinical_patient.txt", "spikein_manifest.tsv"])


def test_zero_resistance_and_zero_pgx_still_produce_a_valid_cohort(env, tmp_path):
    out = tmp_path / "none"
    result = H.build_hybrid(env["study"], out, env["tiers"], 0, 0.0, 42)
    assert result.plan.ctdna == [] and result.plan.pgx == []
    assert (out / "spikein_manifest.tsv").read_text(encoding="utf-8").strip() == "\t".join(H.MANIFEST_COLUMNS)
    parsed = P.parse_cohort("hybrid", out)
    assert {r["data_origin"] for r in parsed.variants} == {"REAL"}
    assert (out / "data_clinical_sample.txt").read_text(encoding="utf-8") == \
        (env["study"] / "data_clinical_sample.txt").read_text(encoding="utf-8")


def test_fewer_eligible_patients_than_requested_is_logged(env, tmp_path):
    result = H.build_hybrid(env["study"], tmp_path / "out", env["tiers"], 50, 0.0, 42)
    assert len(result.plan.ctdna) == 7
    text = dict(result.decisions)["05-hybrid-ctdna"]
    assert "requested 50" in text and "Fewer calls than requested: only 7 patient(s) were eligible." in text


# --------------------------------------------------------------------------- #
# Errors
# --------------------------------------------------------------------------- #
def test_input_validation_errors(env, tmp_path):
    study, tiers = env["study"], env["tiers"]
    with pytest.raises(H.HybridError, match="input directory not found"):
        H.build_hybrid(tmp_path / "nowhere", tmp_path / "o", tiers)
    with pytest.raises(H.HybridError, match="must differ from --input-dir"):
        H.build_hybrid(study, study, tiers)
    with pytest.raises(H.HybridError, match="--n-resistance must be >= 0"):
        H.build_hybrid(study, tmp_path / "o", tiers, n_resistance=-1)
    for bad in (-0.1, 1.5):
        with pytest.raises(H.HybridError, match="--pgx-fraction must be between 0 and 1"):
            H.build_hybrid(study, tmp_path / "o", tiers, pgx_fraction=bad)
    with pytest.raises(H.HybridError, match=r"luad_mskimpact_2021_patient_tiers\.tsv: not found; run luad_mskimpact_2021"):
        H.build_hybrid(study, tmp_path / "o", tmp_path / "missing" / f"{LUAD}_patient_tiers.tsv")
    for name in ("data_mutations.txt", "data_clinical_patient.txt", "data_clinical_sample.txt"):
        broken = build_real_study(tmp_path, name=f"broken_{name}")
        (broken / name).unlink()
        with pytest.raises(H.HybridError, match=f"{name}: file not found"):
            H.build_hybrid(broken, tmp_path / "o", tiers)


def test_malformed_tables_are_rejected(env, tmp_path):
    tiers = env["tiers"]
    bad_tiers = tmp_path / "bad_tiers.tsv"
    bad_tiers.write_text("patient_id\tos_qc\nP1\tOK\n", encoding="utf-8")
    with pytest.raises(H.HybridError, match="missing required column.s.: highest_tier"):
        H.read_patient_tiers(bad_tiers)
    bad_tiers.write_text("", encoding="utf-8")
    with pytest.raises(H.HybridError, match="file is empty"):
        H.read_patient_tiers(bad_tiers)
    bad_tiers.write_text("patient_id\thighest_tier\tos_qc\nP1\tI\n", encoding="utf-8")
    with pytest.raises(H.HybridError, match="line 2: field count"):
        H.read_patient_tiers(bad_tiers)

    study = build_real_study(tmp_path, name="s1")
    maf = study / "data_mutations.txt"
    maf.write_text(maf.read_text(encoding="utf-8").replace("\tt_alt_count\t", "\tt_alt_cnt\t", 1), encoding="utf-8")
    with pytest.raises(H.HybridError, match=r"data_mutations\.txt: missing required column\(s\): t_alt_count"):
        H.build_hybrid(study, tmp_path / "o", tiers)

    study = build_real_study(tmp_path, name="s2")
    sample = study / "data_clinical_sample.txt"
    sample.write_text(sample.read_text(encoding="utf-8").replace("SAMPLE_ID", "SAMPLE_IDENT", 1), encoding="utf-8")
    with pytest.raises(H.HybridError, match=r"data_clinical_sample\.txt: missing required column\(s\): SAMPLE_ID"):
        H.build_hybrid(study, tmp_path / "o", tiers)

    study = build_real_study(tmp_path, name="s3")
    maf = study / "data_mutations.txt"
    maf.write_text(maf.read_text(encoding="utf-8") + "#late comment\n", encoding="utf-8")
    with pytest.raises(H.HybridError, match="comment line after the header"):
        H.build_hybrid(study, tmp_path / "o", tiers)

    study = build_real_study(tmp_path, name="s4")
    maf = study / "data_mutations.txt"
    maf.write_text(maf.read_text(encoding="utf-8") + "x\t" * 40 + "x\n", encoding="utf-8")
    with pytest.raises(H.HybridError, match="fields but the header has"):
        H.build_hybrid(study, tmp_path / "o", tiers)


def test_hybrid_directory_is_refused_as_input(env, tmp_path):
    with pytest.raises(H.HybridError, match="already contains hybrid column.s. record_type"):
        H.build_hybrid(env["out"], tmp_path / "again", env["tiers"])


def test_ctdna_sample_id_collision_is_refused(env, tmp_path):
    study = build_real_study(tmp_path, name="collide")
    sample = study / "data_clinical_sample.txt"
    plan = env["result"].plan
    victim = plan.ctdna[0].patient_id
    sample.write_text(sample.read_text(encoding="utf-8") + f"{victim}\t{victim}-ctDNA-SYN\tPrimary\tLUAD\tIMPACT468\n",
                      encoding="utf-8")
    with pytest.raises(H.HybridError, match="already exist in the real sample table"):
        H.build_hybrid(study, tmp_path / "o", env["tiers"], 4, 0.5, 42)


def test_short_real_rows_are_padded(env, tmp_path):
    study = build_real_study(tmp_path, name="short")
    maf = study / "data_mutations.txt"
    lines = maf.read_text(encoding="utf-8").splitlines()
    lines[2] = "\t".join(lines[2].split("\t")[:-1])  # drop the trailing n_ref_count cell
    maf.write_text("\n".join(lines) + "\n", encoding="utf-8")
    result = H.build_hybrid(study, tmp_path / "o", env["tiers"], 0, 0.0, 42)
    assert result.stats["padded_rows"] == 1
    produced = (tmp_path / "o" / "data_mutations.txt").read_text(encoding="utf-8").splitlines()
    assert len(produced[2].split("\t")) == len(MAF_HEADER) + 5


# --------------------------------------------------------------------------- #
# End to end: hybrid files -> 01 -> 02 selection -> 03 -> 04
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def flow(env):
    tables = env["base"] / "hybrid_tables"
    parsed = P.parse_cohort("hybrid", env["out"])
    P.write_outputs(parsed, "hybrid", tables)
    assert T.main(["--cohort", "hybrid", "--tables-dir", str(tables), "--no-decisions"]) == 0  # writes the 03 tables
    result = T.run_tiering("hybrid", tables)
    real = T.run_tiering(LUAD, env["tables"])
    return {"parsed": parsed, "tiered": result, "real": real, "tables": tables}


def test_parser_tags_every_synthetic_row_and_no_real_row_is_synthetic(env, flow):
    plan = env["result"].plan
    rows = flow["parsed"].variants
    synthetic = [r for r in rows if r["data_origin"] == "SYNTHETIC"]
    assert len(synthetic) == len(plan.ctdna) + len(plan.pgx) == 20
    assert {r["sample_id"] for r in synthetic if r["record_type"] == "SOMATIC_SNV_INDEL"} == {s.sample_id for s in plan.ctdna}
    assert all(r["record_type"] in ("SOMATIC_SNV_INDEL", "GERMLINE_PGX") for r in synthetic)
    real = [r for r in rows if r["data_origin"] == "REAL"]
    assert len(real) == env["result"].stats["real_rows"] + 1  # + the real EML4-ALK fusion from data_sv.txt
    assert not [r for r in real if r["sample_id"].endswith("-ctDNA-SYN") or r["record_type"] == "GERMLINE_PGX"]
    assert {r["cohort"] for r in rows} == {"hybrid"}
    assert all(r["patient_id"] != "NA" for r in rows)  # every synthetic sample maps to a patient


def test_clinical_table_gains_ctdna_samples_but_no_patients(env, flow):
    clinical = {r["patient_id"]: r for r in flow["parsed"].clinical}
    assert len(clinical) == 16
    for spike in env["result"].plan.ctdna:
        row = clinical[spike.patient_id]
        assert spike.sample_id in row["sample_ids"].split(";")
        assert "Plasma ctDNA (SYNTHETIC)" in row["sample_types"].split(";")
    spiked = {s.patient_id for s in env["result"].plan.ctdna}
    assert all(clinical[p]["n_samples"] == "1" for p in clinical if p not in spiked and p not in ("P13", "P16"))
    assert clinical["P13"]["n_samples"] == ("3" if "P13" in spiked else "2")
    real_clinical = {r["patient_id"]: r for r in P.parse_cohort(LUAD, env["study"]).clinical}
    for patient, row in clinical.items():  # survival is exactly the real survival
        for field in ("os_months", "os_status_raw", "os_event", "os_qc", "sex"):
            assert row[field] == real_clinical[patient][field]


def test_spiked_patients_become_tier_ii_and_nothing_else_changes(env, flow):
    spiked = {s.patient_id: s for s in env["result"].plan.ctdna}
    before = {p["patient_id"]: p for p in flow["real"].patients}
    after = {p["patient_id"]: p for p in flow["tiered"].patients}
    assert set(before) == set(after) and len(after) == 16
    for patient, row in after.items():
        if patient in spiked:
            assert before[patient]["highest_tier"] in ("III", "NONE") and row["highest_tier"] == "II"
            assert row["top_variant"] == f"{spiked[patient].variant.gene} {spiked[patient].variant.hgvsp}"
            assert int(row["n_variants_pass"]) == int(before[patient]["n_variants_pass"]) + 1
            assert row["n_variants_filtered"] == before[patient]["n_variants_filtered"]
        else:
            assert row["highest_tier"] == before[patient]["highest_tier"], patient
            assert row["top_variant"] == before[patient]["top_variant"]
        for field in ("os_months", "os_event", "os_qc"):
            assert row[field] == before[patient][field]
    assert Counter(p["highest_tier"] for p in after.values())["II"] == 4
    assert all(after[p]["highest_tier"] == "I" for p in TIER_I)


def test_spike_in_rows_pass_qc_and_are_low_vaf_tier_ii(env, flow):
    rows = [r for r in flow["tiered"].variants if r["data_origin"] == "SYNTHETIC" and r["record_type"] == "SOMATIC_SNV_INDEL"]
    assert len(rows) == 4
    for row in rows:
        assert (row["qc_flag"], row["qc_reason"], row["variant_tier"], row["vaf_band"]) == ("PASS", "OK", "II", "LOW")
        assert 0.005 <= float(row["vaf"]) < 0.05 and int(row["t_depth"]) >= 1500
        assert row["n_samples_with_variant"] == "1"


def test_pgx_flags_follow_the_synthetic_poor_metabolizers(env, flow):
    plan = env["result"].plan
    expected = {}
    for call in plan.pgx:
        if call.phenotype == "Poor Metabolizer":
            expected.setdefault(call.patient_id, set()).add(call.gene)
    flagged = {p["patient_id"]: p for p in flow["tiered"].patients if p["pgx_flag"] == "CHEMO_TOXICITY_HIGH_RISK"}
    assert set(flagged) == set(expected) and expected
    for patient, genes in expected.items():
        assert flagged[patient]["pgx_genes"] == ";".join(sorted(genes))
    assert all(p["pgx_flag"] == "NONE" for p in flow["real"].patients)  # the real cohort has no PGx rows
    assert all(r["pgx_flag"] == "NA" for r in flow["tiered"].variants if r["record_type"] != "GERMLINE_PGX")


def test_annotator_selects_the_three_resistance_variants_without_querying_pgx_rows(env, flow):
    variants, _n = A.load_query_variants(flow["tables"] / "hybrid_variants_parsed.tsv")
    for spike in env["result"].plan.ctdna:
        v = spike.variant
        assert variants[v.hgvs_g_hg19] == A.QueryVariant(v.hgvs_g_hg19, v.start, v.ref, v.alt, "SNP")
    assert not [h for h in variants if h == "NA"]
    real_ids = set(A.load_query_variants(env["tables"] / f"{LUAD}_variants_parsed.tsv")[0])
    assert set(variants) - real_ids == {s.variant.hgvs_g_hg19 for s in env["result"].plan.ctdna}  # only new IDs hit the API


def _r_available():
    if not shutil.which("Rscript"):
        return False
    probe = subprocess.run(["Rscript", "-e", "quit(status = !requireNamespace('survival', quietly = TRUE))"],
                           capture_output=True)
    return probe.returncode == 0


@pytest.mark.skipif(not _r_available(), reason="Rscript with the survival package is not available")
def test_kaplan_meier_step_sees_a_populated_tier_ii_stratum(env, flow, tmp_path):
    tables = tmp_path / "tables"
    shutil.copytree(flow["tables"], tables)
    proc = subprocess.run(
        ["Rscript", str(SCRIPTS / "04_km_survival.R"), "--cohort", "hybrid", "--tables-dir", str(tables),
         "--figures-dir", str(tmp_path / "figs"), "--no-decisions"],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    _cols, rows = read_tsv(tables / "hybrid_km_summary.tsv")
    by_group = {r["group"]: r for r in rows}
    spiked_analysable = [p for p in flow["tiered"].patients if p["highest_tier"] == "II" and p["os_qc"] in ("OK", "ZERO_MONTHS")]
    assert int(by_group["Tier II"]["n"]) == len(spiked_analysable) == 4
    assert by_group["Tier II"]["dropped_reason"] == "NA"
    assert (tmp_path / "figs" / "hybrid_km_os.png").stat().st_size > 5000
    real_proc = subprocess.run(
        ["Rscript", str(SCRIPTS / "04_km_survival.R"), "--cohort", LUAD, "--tables-dir", str(env["tables"]),
         "--figures-dir", str(tmp_path / "figs_real"), "--no-decisions"], capture_output=True, text=True)
    assert real_proc.returncode == 0, real_proc.stderr
    _c, real_rows = read_tsv(env["tables"] / f"{LUAD}_km_summary.tsv")
    assert {r["group"]: r["dropped_reason"] for r in real_rows}["Tier II"] == "EMPTY_STRATUM"


# --------------------------------------------------------------------------- #
# Audit trail and CLI
# --------------------------------------------------------------------------- #
def test_decision_texts_state_the_synthetic_nature(env):
    texts = dict(env["result"].decisions)
    assert set(texts) == {"05-hybrid-design", "05-hybrid-ctdna", "05-hybrid-pgx", "05-hybrid-rows"}
    design = texts["05-hybrid-design"]
    assert "data_origin=SYNTHETIC" in design and "not clinical findings" in design and "seed=42" in design
    assert "biologically artificial by design" in design and "spikein_manifest.tsv" in design
    ctdna = texts["05-hybrid-ctdna"]
    assert "4 synthetic ctDNA resistance call(s) (requested 4, 7 eligible of 8 non-Tier-I patients" in ctdna
    assert "Tier II (Q1)" in ctdna and "EGFR T790M=" in ctdna
    assert "synthetic germline PGx calls for 8 of 15 patients" in texts["05-hybrid-pgx"]
    assert "13 real mutation row(s)" in texts["05-hybrid-rows"] or "real mutation row(s) kept" in texts["05-hybrid-rows"]


def cli(env, tmp_path, *extra, decisions=None):
    args = ["--input-dir", str(env["study"]), "--output-dir", str(tmp_path / "cli_out"),
            "--patient-tiers", str(env["tiers"])]
    args += ["--decisions", str(decisions)] if decisions else ["--no-decisions"]
    return H.main(args + list(extra))


def test_cli_success_decisions_idempotent_lf_and_appending(env, tmp_path, capsys):
    decisions = tmp_path / "DECISIONS.md"
    decisions.write_bytes(b"# DECISIONS.md\r\n\r\n- [03-x] (03_tier_variants.py) kept\r\n")  # CRLF, as Python writes on Windows
    assert cli(env, tmp_path, decisions=decisions) == 0
    out = capsys.readouterr().out
    assert "synthetic ctDNA calls: 4 (eligible patients: 7); synthetic PGx rows: 16 (8 patients)" in out
    assert "DECISIONS.md: 4 new entries" in out
    raw = decisions.read_bytes()
    assert b"\r" not in raw and raw.endswith(b"\n")
    text = raw.decode("utf-8")
    assert "- [03-x] (03_tier_variants.py) kept\n- [05-hybrid-design]" in text
    assert cli(env, tmp_path, decisions=decisions) == 0
    assert decisions.read_bytes() == raw
    assert "DECISIONS.md: 0 new entries" in capsys.readouterr().out


def test_cli_no_decisions_and_errors(env, tmp_path, capsys):
    decisions = tmp_path / "D.md"
    assert cli(env, tmp_path) == 0 and not decisions.exists()
    capsys.readouterr()
    code = H.main(["--input-dir", str(env["study"]), "--output-dir", str(tmp_path / "o2"),
                   "--patient-tiers", str(tmp_path / "nope.tsv"), "--no-decisions"])
    assert code == 1 and "nope.tsv: not found; run luad_mskimpact_2021" in capsys.readouterr().err
    assert not (tmp_path / "o2").exists()
    with pytest.raises(SystemExit):
        H.main(["--n-resistance", "abc"])
    assert cli(env, tmp_path, "--n-resistance", "-1") == 1
    assert cli(env, tmp_path, "--pgx-fraction", "2") == 1


def test_cli_warns_when_fewer_eligible_than_requested(env, tmp_path, capsys):
    assert cli(env, tmp_path, "--n-resistance", "20") == 0
    assert "WARNING: requested 20 ctDNA calls but only 7 patient(s) were eligible" in capsys.readouterr().err


def test_cli_seed_and_counts_are_honoured(env, tmp_path):
    assert cli(env, tmp_path, "--seed", "7", "--n-resistance", "2", "--pgx-fraction", "0") == 0
    _cols, rows = read_tsv(tmp_path / "cli_out" / "spikein_manifest.tsv")
    assert Counter(r["kind"] for r in rows) == {"CTDNA_RESISTANCE": 2} and {r["seed"] for r in rows} == {"7"}


def test_defaults_are_project_relative_and_resolve_the_real_study_location(tmp_path):
    assert H.PROJECT_ROOT == ROOT
    assert H._resolve("data/hybrid") == ROOT / "data" / "hybrid"
    assert H.default_input_dir(tmp_path) == tmp_path / "data" / "raw" / LUAD
    (tmp_path / "data" / "raw").mkdir(parents=True)
    (tmp_path / "data" / "raw" / "data_mutations.txt").write_text("x", encoding="utf-8")
    assert H.default_input_dir(tmp_path) == tmp_path / "data" / "raw"
    (tmp_path / "data" / "raw" / LUAD).mkdir()
    (tmp_path / "data" / "raw" / LUAD / "data_mutations.txt").write_text("x", encoding="utf-8")
    assert H.default_input_dir(tmp_path) == tmp_path / "data" / "raw" / LUAD
    assert P.default_input_dir("hybrid", ROOT)[0] == ROOT / "data" / "hybrid"  # 01 reads the 05 default output


def test_source_has_no_hardcoded_absolute_paths_or_keys():
    source = (SCRIPTS / "05_make_hybrid_cohort.py").read_text(encoding="utf-8")
    for needle in ("/home/", "/Users/", "C:\\", "api_key", "API_KEY"):
        assert needle not in source, needle
