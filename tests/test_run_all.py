"""Tests for scripts/run_all.py: planning, pre-flight checks, failure handling, the CLI, and two genuine
end-to-end runs (toy only, and toy + a small synthetic real study + hybrid) in an isolated copy of the scripts."""

from __future__ import annotations

import csv
import importlib.util
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"


def _load_script(module_name: str, filename: str):
    spec = importlib.util.spec_from_file_location(module_name, SCRIPTS / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


R = _load_script("run_all", "run_all.py")
LUAD = "luad_mskimpact_2021"
PY = "python"


def names(steps):
    return [(s.cohort, s.name) for s in steps]


def plan(cohorts, **kw):
    kw.setdefault("python", PY)
    return R.plan_steps(cohorts, **kw)


# --------------------------------------------------------------------------- #
# Planning
# --------------------------------------------------------------------------- #
def test_full_plan_order_and_commands():
    steps = plan(["hybrid", LUAD, "toy"])  # request order is irrelevant
    assert names(steps) == [
        ("toy", "00_make_toy_data"), ("toy", "01_parse_cbioportal"), ("toy", "02_annotate_myvariant"),
        ("toy", "03_tier_variants"), ("toy", "04_km_survival"),
        (LUAD, "01_parse_cbioportal"), (LUAD, "02_annotate_myvariant"), (LUAD, "03_tier_variants"), (LUAD, "04_km_survival"),
        ("hybrid", "05_make_hybrid_cohort"), ("hybrid", "01_parse_cbioportal"), ("hybrid", "02_annotate_myvariant"),
        ("hybrid", "03_tier_variants"), ("hybrid", "04_km_survival"),
    ]
    assert steps[0].cmd == [PY, "scripts/00_make_toy_data.py"]
    assert steps[1].cmd == [PY, "scripts/01_parse_cbioportal.py", "--cohort", "toy"]
    assert steps[4].cmd == ["Rscript", "scripts/04_km_survival.R", "--cohort", "toy"]
    assert steps[9].cmd == [PY, "scripts/05_make_hybrid_cohort.py"]
    assert [s.kind for s in steps[:5]] == ["python"] * 4 + ["r"]


def test_each_cohort_alone():
    assert [n for _c, n in names(plan(["toy"]))][0] == "00_make_toy_data"
    assert [n for _c, n in names(plan([LUAD]))] == ["01_parse_cbioportal", "02_annotate_myvariant", "03_tier_variants", "04_km_survival"]
    assert [n for _c, n in names(plan(["hybrid"]))][0] == "05_make_hybrid_cohort"
    assert plan([]) == []


def test_flags_are_applied_to_the_right_steps():
    offline = plan(["toy", "hybrid"], offline=True)
    assert all(("--offline" in s.cmd) == (s.name == "02_annotate_myvariant") for s in offline)
    assert [n for _c, n in names(plan([LUAD], skip_r=True))] == ["01_parse_cbioportal", "02_annotate_myvariant", "03_tier_variants"]
    assert "02_annotate_myvariant" not in [n for _c, n in names(plan(["toy"], skip_annotate=True))]
    quiet = plan(["toy", LUAD, "hybrid"], no_decisions=True)
    assert all(s.cmd[-1] == "--no-decisions" for s in quiet)
    assert not any("--no-decisions" in s.cmd for s in plan(["toy"]))
    assert plan(["toy"], rscript="/opt/R/bin/Rscript")[-1].cmd[0] == "/opt/R/bin/Rscript"


def test_every_planned_script_exists_and_accepts_the_flags_we_pass():
    for step in plan(["toy", LUAD, "hybrid"], offline=True, no_decisions=True):
        script = step.cmd[1]
        assert (ROOT / script).is_file(), script
        text = (ROOT / script).read_text(encoding="utf-8")
        for flag in [a for a in step.cmd[2:] if a.startswith("--")]:
            assert flag in text, f"{script} does not define {flag}"


def test_display_uses_plain_python_and_quotes_arguments():
    step = R.Step("toy", "x", ["/very/long/venv/bin/python3", "scripts/a b.py", "--cohort", "toy"], "python")
    assert R.display(step) == "python 'scripts/a b.py' --cohort toy"
    assert R.display(R.Step("toy", "y", ["Rscript", "scripts/04_km_survival.R"], "r")) == "Rscript scripts/04_km_survival.R"


# --------------------------------------------------------------------------- #
# Cohort selection and pre-flight
# --------------------------------------------------------------------------- #
def make_raw(root, nested=True, files=R.RAW_FILES):
    folder = Path(root) / "data" / "raw" / (LUAD if nested else "")
    folder.mkdir(parents=True, exist_ok=True)
    for name in files:
        (folder / name).write_text("x", encoding="utf-8")
    return folder


def test_real_study_dir_prefers_the_study_folder_and_falls_back_to_data_raw(tmp_path):
    assert R.real_study_dir(tmp_path) is None
    flat = make_raw(tmp_path, nested=False)
    assert R.real_study_dir(tmp_path) == flat
    nested = make_raw(tmp_path, nested=True)
    assert R.real_study_dir(tmp_path) == nested


def test_automatic_cohort_selection(tmp_path):
    cohorts, notes = R.resolve_cohorts(None, tmp_path)
    assert cohorts == ["toy"] and "skipping luad_mskimpact_2021 and hybrid" in notes[0]
    make_raw(tmp_path, nested=False)
    assert R.resolve_cohorts(None, tmp_path) == (["toy", LUAD, "hybrid"], [])


def test_explicit_cohorts_are_ordered_and_deduplicated(tmp_path):
    assert R.resolve_cohorts(["hybrid", "toy", "toy"], tmp_path) == (["toy", "hybrid"], [])


def test_preflight_requirements(tmp_path):
    which_r = lambda name: "/usr/bin/Rscript"
    which_none = lambda name: None
    assert R.preflight(["toy"], skip_r=False, root=tmp_path, which=which_r) == []
    assert R.preflight(["toy"], skip_r=True, root=tmp_path, which=which_none) == []
    assert "Rscript not found: install R (>= 4.2) or pass --skip-r" in R.preflight(["toy"], skip_r=False, root=tmp_path, which=which_none)
    for cohorts in ([LUAD], ["hybrid"], ["toy", LUAD, "hybrid"]):
        problems = R.preflight(cohorts, skip_r=True, root=tmp_path, which=which_r)
        assert any("raw cBioPortal files not found" in p and "--cohorts toy" in p for p in problems)
    make_raw(tmp_path, files=R.RAW_FILES[:1])
    problems = R.preflight([LUAD], skip_r=True, root=tmp_path, which=which_r)
    assert problems == [f"{LUAD}/: missing data_clinical_patient.txt, data_clinical_sample.txt"]
    make_raw(tmp_path)
    assert R.preflight([LUAD], skip_r=True, root=tmp_path, which=which_r) == []


def test_hybrid_alone_needs_the_real_cohort_tiers_table(tmp_path):
    make_raw(tmp_path)
    problems = R.preflight(["hybrid"], skip_r=True, root=tmp_path)
    assert problems == [f"hybrid needs {LUAD}_patient_tiers.tsv: add {LUAD} to --cohorts or run that cohort first"]
    assert R.preflight(["hybrid", LUAD], skip_r=True, root=tmp_path) == []
    tiers = R.real_tiers_path(tmp_path)
    tiers.parent.mkdir(parents=True)
    tiers.write_text("x", encoding="utf-8")
    assert R.preflight(["hybrid"], skip_r=True, root=tmp_path) == []


# --------------------------------------------------------------------------- #
# Execution
# --------------------------------------------------------------------------- #
class FakeRunner:
    def __init__(self, fail_on=None, code=3):
        self.calls, self.fail_on, self.code = [], fail_on, code

    def __call__(self, step):
        self.calls.append((step.cohort, step.name))
        return self.code if (step.cohort, step.name) == self.fail_on else 0


def test_run_pipeline_success_reports_every_step():
    steps = plan(["toy"])
    lines, runner = [], FakeRunner()
    ticks = iter(range(0, 1000, 2))
    results = R.run_pipeline(steps, runner, out=lines.append, clock=lambda: float(next(ticks)))
    assert runner.calls == names(steps)
    assert [r.status for r in results] == ["ok"] * 5 and all(r.seconds == 2.0 for r in results)
    text = "\n".join(lines)
    assert "[1/5] toy: 00_make_toy_data" in text and "$ python scripts/00_make_toy_data.py" in text
    assert text.count("-> ok (2.0s)") == 5


def test_run_pipeline_stops_at_the_first_failure():
    steps = plan(["toy", LUAD])
    runner = FakeRunner(fail_on=("toy", "02_annotate_myvariant"), code=7)
    lines = []
    results = R.run_pipeline(steps, runner, out=lines.append)
    assert runner.calls == [("toy", "00_make_toy_data"), ("toy", "01_parse_cbioportal"), ("toy", "02_annotate_myvariant")]
    assert [r.status for r in results] == ["ok", "ok", "FAILED"] + ["not run"] * 6
    assert results[2].returncode == 7 and "FAILED with exit code 7" in "\n".join(lines)
    summary = "\n".join(R.summary_lines(results))
    assert "02_annotate_myvariant  FAILED" in summary and "not run" in summary and "2/9 steps succeeded" in summary


def test_summary_lines_for_empty_results():
    assert R.summary_lines([])[-1] == "0/0 steps succeeded"


def test_subprocess_runner_runs_in_the_given_root_and_returns_the_exit_code(tmp_path):
    runner = R.subprocess_runner(tmp_path)
    ok = R.Step("toy", "t", [sys.executable, "-c", "import os, pathlib; pathlib.Path('marker.txt').write_text(os.getcwd())"], "python")
    assert runner(ok) == 0 and (tmp_path / "marker.txt").read_text(encoding="utf-8") == str(tmp_path.resolve())
    assert runner(R.Step("toy", "t", [sys.executable, "-c", "raise SystemExit(5)"], "python")) == 5


# --------------------------------------------------------------------------- #
# CLI with a fake runner
# --------------------------------------------------------------------------- #
def cli(argv, tmp_path, runner=None, which=lambda n: "/usr/bin/Rscript"):
    return R.main(argv, runner=runner, root=tmp_path, which=which)


def test_cli_default_runs_toy_only_without_raw_data(tmp_path, capsys):
    runner = FakeRunner()
    assert cli([], tmp_path, runner) == 0
    out = capsys.readouterr().out
    assert [c for c, _n in runner.calls] == ["toy"] * 5
    assert "note: skipping luad_mskimpact_2021 and hybrid" in out and "5/5 steps succeeded" in out


def test_cli_default_runs_everything_when_raw_data_exists(tmp_path):
    make_raw(tmp_path)
    runner = FakeRunner()
    assert cli([], tmp_path, runner) == 0
    assert len(runner.calls) == 14


def test_cli_cohort_argument_forms(tmp_path):
    make_raw(tmp_path)
    for argv in (["--cohorts", "toy", LUAD], ["--cohorts", f"toy,{LUAD}"], ["--cohorts", "toy", f"{LUAD},toy"]):
        runner = FakeRunner()
        assert cli(argv + ["--skip-r", "--skip-annotate"], tmp_path, runner) == 0
        assert runner.calls == [("toy", "00_make_toy_data"), ("toy", "01_parse_cbioportal"), ("toy", "03_tier_variants"),
                                (LUAD, "01_parse_cbioportal"), (LUAD, "03_tier_variants")]


def test_cli_rejects_unknown_cohorts(tmp_path, capsys):
    with pytest.raises(SystemExit) as info:
        cli(["--cohorts", "toy", "bogus"], tmp_path, FakeRunner())
    assert info.value.code == 2 and "unknown cohort(s) bogus" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        cli(["--cohorts", ",", ], tmp_path, FakeRunner())


def test_cli_preflight_failure_exits_2_without_running_anything(tmp_path, capsys):
    runner = FakeRunner()
    assert cli(["--cohorts", LUAD, "--skip-r"], tmp_path, runner) == 2
    assert runner.calls == [] and "ERROR: raw cBioPortal files not found" in capsys.readouterr().err
    assert cli(["--cohorts", "toy"], tmp_path, runner, which=lambda n: None) == 2
    assert "Rscript not found" in capsys.readouterr().err and runner.calls == []
    assert cli(["--cohorts", "toy", "--skip-r"], tmp_path, runner, which=lambda n: None) == 0


def test_cli_step_failure_exits_1(tmp_path, capsys):
    runner = FakeRunner(fail_on=("toy", "03_tier_variants"))
    assert cli(["--cohorts", "toy"], tmp_path, runner) == 1
    assert runner.calls[-1] == ("toy", "03_tier_variants")
    assert "3/5 steps succeeded" in capsys.readouterr().out


def test_cli_dry_run_prints_the_plan_and_never_executes(tmp_path, capsys):
    runner = FakeRunner()
    assert cli(["--cohorts", "toy", LUAD, "--offline", "--dry-run"], tmp_path, runner, which=lambda n: None) == 0
    out = capsys.readouterr().out
    assert runner.calls == []
    assert "Planned 9 step(s) for: toy, luad_mskimpact_2021" in out
    assert "$ python scripts/02_annotate_myvariant.py --cohort toy --offline" in out
    assert "warning (a real run would stop here): raw cBioPortal files not found" in out
    assert "warning (a real run would stop here): Rscript not found" in out


def test_cli_offline_hybrid_note(tmp_path, capsys):
    make_raw(tmp_path)
    assert cli(["--cohorts", "hybrid", LUAD, "--offline", "--dry-run"], tmp_path) == 0
    assert "hybrid adds three synthetic resistance variants" in capsys.readouterr().out
    assert cli(["--cohorts", "hybrid", LUAD, "--offline", "--skip-annotate", "--dry-run"], tmp_path) == 0
    assert "hybrid adds three" not in capsys.readouterr().out


# --------------------------------------------------------------------------- #
# Genuine end-to-end runs in an isolated project copy
# --------------------------------------------------------------------------- #
def r_available():
    if not shutil.which("Rscript"):
        return False
    probe = subprocess.run(["Rscript", "-e", "quit(status = !requireNamespace('survival', quietly = TRUE))"], capture_output=True)
    return probe.returncode == 0


HAS_R = r_available()
MAF_HEADER = ["Hugo_Symbol", "Entrez_Gene_Id", "Center", "NCBI_Build", "Chromosome", "Start_Position", "End_Position",
              "Strand", "Variant_Classification", "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1",
              "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "Mutation_Status", "HGVSp_Short", "Transcript_ID",
              "t_ref_count", "t_alt_count"]


def build_project(tmp_path, with_real=False):
    project = tmp_path / "project"
    shutil.copytree(SCRIPTS, project / "scripts", ignore=shutil.ignore_patterns("__pycache__"))
    if with_real:
        study = project / "data" / "raw" / LUAD
        study.mkdir(parents=True)
        maf, patients, samples = ["#version 2.4", "\t".join(MAF_HEADER)], [], []
        for i in range(1, 13):
            tier1 = i <= 6
            row = ["EGFR" if tier1 else "TP53", "0", "MSK", "GRCh37", "7" if tier1 else "17", "55259515" if tier1 else "7578406",
                   "55259515" if tier1 else "7578406", "+", "Missense_Mutation", "SNP", "T" if tier1 else "C", "T" if tier1 else "C",
                   "G" if tier1 else "T", f"S{i:02d}", "SOMATIC", "p.L858R" if tier1 else "p.R175H", "ENST1", "700", "300"]
            maf.append("\t".join(row))
            patients.append(f"P{i:02d}\tFemale\t{i % 2}:{'LIVING' if i % 2 == 0 else 'DECEASED'}\t{10 + i}.5")
            samples.append(f"P{i:02d}\tS{i:02d}\tPrimary\tLUAD")
        (study / "data_mutations.txt").write_text("\n".join(maf) + "\n", encoding="utf-8")
        (study / "data_clinical_patient.txt").write_text("#a\n#b\nPATIENT_ID\tSEX\tOS_STATUS\tOS_MONTHS\n" + "\n".join(patients) + "\n", encoding="utf-8")
        (study / "data_clinical_sample.txt").write_text("#a\n#b\nPATIENT_ID\tSAMPLE_ID\tSAMPLE_TYPE\tONCOTREE_CODE\n" + "\n".join(samples) + "\n", encoding="utf-8")
    return project


def run_all(project, *args):
    return subprocess.run([sys.executable, str(project / "scripts" / "run_all.py"), *args], capture_output=True, text=True)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader)


def test_end_to_end_toy_through_the_real_scripts(tmp_path):
    project = build_project(tmp_path)
    args = ["--cohorts", "toy", "--skip-annotate", "--no-decisions"] + ([] if HAS_R else ["--skip-r"])
    proc = run_all(project, *args)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert f"{'4/4' if HAS_R else '3/3'} steps succeeded" in proc.stdout  # 00, 01, 03 (+ 04 with R); 02 is skipped
    tables = project / "results" / "tables"
    assert (project / "data" / "toy" / "toy_mutations.tsv").is_file()
    tiers = {r["patient_id"]: r["highest_tier"] for r in read_tsv(tables / "toy_patient_tiers.tsv")}
    assert len(tiers) == 25 and sum(t == "I" for t in tiers.values()) == 12 and sum(t == "II" for t in tiers.values()) == 6
    if HAS_R:
        summary = {r["group"]: r for r in read_tsv(tables / "toy_km_summary.tsv")}
        assert [summary[g]["n"] for g in ("Tier I", "Tier II", "Tier III/None")] == ["12", "6", "5"]
        assert (project / "results" / "figures" / "toy_km_os.png").stat().st_size > 5000
    assert not (project / "DECISIONS.md").exists()


def test_end_to_end_all_cohorts_with_a_small_real_study_and_idempotent_audit_trail(tmp_path):
    project = build_project(tmp_path, with_real=True)
    args = ["--skip-annotate"] + ([] if HAS_R else ["--skip-r"])
    proc = run_all(project, *args)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    n_steps = 11 if HAS_R else 8  # toy 00/01/03(/04), luad 01/03(/04), hybrid 05/01/03(/04); 02 is skipped
    assert f"{n_steps}/{n_steps} steps succeeded" in proc.stdout
    tables = project / "results" / "tables"
    real = {r["patient_id"]: r for r in read_tsv(tables / f"{LUAD}_patient_tiers.tsv")}
    hybrid = {r["patient_id"]: r for r in read_tsv(tables / "hybrid_patient_tiers.tsv")}
    assert sorted(real) == sorted(hybrid) and len(real) == 12
    assert sorted(set(r["highest_tier"] for r in real.values())) == ["I", "III"]
    spiked = sorted(p for p in hybrid if hybrid[p]["highest_tier"] == "II")
    assert len(spiked) == 4 and all(real[p]["highest_tier"] == "III" for p in spiked)
    assert all(hybrid[p]["highest_tier"] == real[p]["highest_tier"] for p in real if p not in spiked)
    assert (project / "data" / "hybrid" / "spikein_manifest.tsv").is_file()
    variants = read_tsv(tables / "hybrid_variants_parsed.tsv")
    assert {r["data_origin"] for r in variants} == {"REAL", "SYNTHETIC"}
    if HAS_R:
        real_km = {r["group"]: r for r in read_tsv(tables / f"{LUAD}_km_summary.tsv")}
        hybrid_km = {r["group"]: r for r in read_tsv(tables / "hybrid_km_summary.tsv")}
        assert real_km["Tier II"]["dropped_reason"] == "EMPTY_STRATUM" and hybrid_km["Tier II"]["n"] == "4"
        assert int(hybrid_km["Tier III/None"]["n"]) == int(real_km["Tier III/None"]["n"]) - 4

    decisions = (project / "DECISIONS.md").read_text(encoding="utf-8")
    for script in ("00_make_toy_data.py", "01_parse_cbioportal.py", "03_tier_variants.py", "05_make_hybrid_cohort.py"):
        assert f"({script})" in decisions, script
    assert ("(04_km_survival.R)" in decisions) == HAS_R
    snapshot = {p.name: p.read_bytes() for p in tables.iterdir()}
    again = run_all(project, *args)
    assert again.returncode == 0, again.stdout + again.stderr
    assert (project / "DECISIONS.md").read_text(encoding="utf-8") == decisions  # a full rerun appends nothing
    assert {p.name: p.read_bytes() for p in tables.iterdir()} == snapshot  # and every table is byte-identical


def test_end_to_end_failure_is_reported_and_exit_code_is_1(tmp_path):
    project = build_project(tmp_path)
    (project / "scripts" / "03_tier_variants.py").write_text("import sys\nsys.exit(9)\n", encoding="utf-8")
    proc = run_all(project, "--cohorts", "toy", "--skip-annotate", "--skip-r", "--no-decisions")
    assert proc.returncode == 1
    assert "-> FAILED with exit code 9" in proc.stdout
    assert re.search(r"03_tier_variants\s+FAILED", proc.stdout)
    assert "2/3 steps succeeded" in proc.stdout


def test_end_to_end_preflight_failure_without_raw_data(tmp_path):
    project = build_project(tmp_path)
    proc = run_all(project, "--cohorts", LUAD, "--skip-r")
    assert proc.returncode == 2 and "raw cBioPortal files not found" in proc.stderr
    assert not (project / "results").exists()
