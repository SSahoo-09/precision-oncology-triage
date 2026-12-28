#!/usr/bin/env python3
"""Run the whole pipeline with one command.

    python scripts/run_all.py                      # toy, plus the real and hybrid cohorts when the raw data is present
    python scripts/run_all.py --cohorts toy        # just the synthetic fixture
    python scripts/run_all.py --offline            # 02 uses only the local MyVariant.info cache
    python scripts/run_all.py --skip-r             # stop after the Python steps (no Rscript needed)

Steps per cohort (every step is an ordinary command you can also run yourself):

    toy                  00 make toy data -> 01 parse -> 02 annotate -> 03 tier -> 04 Kaplan-Meier (R)
    luad_mskimpact_2021  01 parse -> 02 annotate -> 03 tier -> 04 Kaplan-Meier (R)
    hybrid               05 build hybrid cohort -> 01 -> 02 -> 03 -> 04

Cohorts always run in the order toy, luad_mskimpact_2021, hybrid, because the hybrid cohort is built from the
real cohort's patient_tiers table (step 03 of luad_mskimpact_2021). Selecting hybrid without luad requires that
table to exist already. Without --cohorts, toy always runs; the real and hybrid cohorts run only when the raw
cBioPortal files are found (data/raw/luad_mskimpact_2021/ or directly in data/raw/); skipped cohorts are reported.

Extra switches: --skip-annotate (no network and no cache needed; annotation columns stay NA),
--no-decisions (leave DECISIONS.md untouched), --dry-run (print the plan and exit).

The first step that fails stops the run. Exit codes: 0 all steps succeeded, 1 a step failed, 2 the run could
not start (bad arguments, missing inputs, Rscript not found).
"""

from __future__ import annotations

import argparse
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Callable, List, NamedTuple, Optional, Sequence, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[1]
REAL_COHORT = "luad_mskimpact_2021"
COHORT_ORDER = ("toy", REAL_COHORT, "hybrid")
RAW_FILES = ("data_mutations.txt", "data_clinical_patient.txt", "data_clinical_sample.txt")


class Step(NamedTuple):
    cohort: str
    name: str
    cmd: List[str]
    kind: str  # "python" or "r"


class StepResult(NamedTuple):
    step: Step
    status: str  # "ok", "FAILED" or "not run"
    seconds: float
    returncode: int


# --------------------------------------------------------------------------- #
# Inputs and planning
# --------------------------------------------------------------------------- #
def real_study_dir(root: Path = PROJECT_ROOT) -> Optional[Path]:
    """Directory holding the real cBioPortal files, or None (same lookup as 01 and 05)."""
    for candidate in (root / "data" / "raw" / REAL_COHORT, root / "data" / "raw"):
        if (candidate / "data_mutations.txt").is_file():
            return candidate
    return None


def real_tiers_path(root: Path = PROJECT_ROOT) -> Path:
    return root / "results" / "tables" / f"{REAL_COHORT}_patient_tiers.tsv"


def resolve_cohorts(requested: Optional[Sequence[str]], root: Path = PROJECT_ROOT) -> Tuple[List[str], List[str]]:
    """(cohorts in run order, notes). requested=None means automatic selection."""
    if requested:
        return [c for c in COHORT_ORDER if c in set(requested)], []
    cohorts, notes = ["toy"], []
    if real_study_dir(root) is None:
        notes.append(
            f"skipping {REAL_COHORT} and hybrid: raw cBioPortal files not found in data/raw/{REAL_COHORT}/ or data/raw/"
        )
    else:
        cohorts += [REAL_COHORT, "hybrid"]
    return cohorts, notes


def preflight(
    cohorts: Sequence[str],
    *,
    skip_r: bool,
    root: Path = PROJECT_ROOT,
    which: Callable[[str], Optional[str]] = shutil.which,
) -> List[str]:
    """Problems that would make the run fail, found before anything is executed."""
    problems: List[str] = []
    if REAL_COHORT in cohorts or "hybrid" in cohorts:
        study = real_study_dir(root)
        if study is None:
            problems.append(
                f"raw cBioPortal files not found: put {', '.join(RAW_FILES)} in data/raw/{REAL_COHORT}/ or data/raw/ "
                "(or run with --cohorts toy)"
            )
        else:
            missing = [f for f in RAW_FILES if not (study / f).is_file()]
            if missing:
                problems.append(f"{study.name}/: missing {', '.join(missing)}")
    if "hybrid" in cohorts and REAL_COHORT not in cohorts and not real_tiers_path(root).is_file():
        problems.append(
            f"hybrid needs {real_tiers_path(root).name}: add {REAL_COHORT} to --cohorts or run that cohort first"
        )
    if not skip_r and which("Rscript") is None:
        problems.append("Rscript not found: install R (>= 4.2) or pass --skip-r")
    return problems


def plan_steps(
    cohorts: Sequence[str],
    *,
    offline: bool = False,
    skip_r: bool = False,
    skip_annotate: bool = False,
    no_decisions: bool = False,
    python: str = sys.executable,
    rscript: str = "Rscript",
) -> List[Step]:
    """The ordered commands (run from the project root, script paths are project-relative)."""
    extra = ["--no-decisions"] if no_decisions else []
    steps: List[Step] = []
    for cohort in COHORT_ORDER:
        if cohort not in cohorts:
            continue
        if cohort == "toy":
            steps.append(Step(cohort, "00_make_toy_data", [python, "scripts/00_make_toy_data.py", *extra], "python"))
        if cohort == "hybrid":
            steps.append(Step(cohort, "05_make_hybrid_cohort", [python, "scripts/05_make_hybrid_cohort.py", *extra], "python"))
        steps.append(Step(cohort, "01_parse_cbioportal",
                          [python, "scripts/01_parse_cbioportal.py", "--cohort", cohort, *extra], "python"))
        if not skip_annotate:
            annotate = [python, "scripts/02_annotate_myvariant.py", "--cohort", cohort]
            steps.append(Step(cohort, "02_annotate_myvariant", annotate + (["--offline"] if offline else []) + extra, "python"))
        steps.append(Step(cohort, "03_tier_variants",
                          [python, "scripts/03_tier_variants.py", "--cohort", cohort, *extra], "python"))
        if not skip_r:
            steps.append(Step(cohort, "04_km_survival",
                              [rscript, "scripts/04_km_survival.R", "--cohort", cohort, *extra], "r"))
    return steps


def display(step: Step) -> str:
    """The command as a user would type it."""
    shown = ["python" if step.kind == "python" else step.cmd[0]] + step.cmd[1:]
    return shlex.join(shown)


# --------------------------------------------------------------------------- #
# Execution
# --------------------------------------------------------------------------- #
Runner = Callable[[Step], int]


def subprocess_runner(root: Path = PROJECT_ROOT) -> Runner:
    def run(step: Step) -> int:
        return subprocess.run(step.cmd, cwd=root).returncode

    return run


def run_pipeline(
    steps: Sequence[Step],
    runner: Runner,
    out: Callable[[str], None] = print,
    clock: Callable[[], float] = time.monotonic,
) -> List[StepResult]:
    """Run steps in order and stop at the first failure; later steps are reported as 'not run'."""
    results: List[StepResult] = []
    failed = False
    total = len(steps)
    for index, step in enumerate(steps, start=1):
        if failed:
            results.append(StepResult(step, "not run", 0.0, 0))
            continue
        out(f"\n[{index}/{total}] {step.cohort}: {step.name}\n$ {display(step)}")
        started = clock()
        code = runner(step)
        elapsed = clock() - started
        if code == 0:
            results.append(StepResult(step, "ok", elapsed, 0))
            out(f"-> ok ({elapsed:.1f}s)")
        else:
            failed = True
            results.append(StepResult(step, "FAILED", elapsed, code))
            out(f"-> FAILED with exit code {code} ({elapsed:.1f}s); stopping")
    return results


def summary_lines(results: Sequence[StepResult]) -> List[str]:
    width = max((len(r.step.cohort) for r in results), default=6)
    name_width = max((len(r.step.name) for r in results), default=4)
    lines = ["", "Summary", "-------"]
    for r in results:
        timing = f"{r.seconds:6.1f}s" if r.status != "not run" else "       "
        lines.append(f"{r.step.cohort:<{width}}  {r.step.name:<{name_width}}  {r.status:<7} {timing}")
    ok = sum(1 for r in results if r.status == "ok")
    lines.append(f"{ok}/{len(results)} steps succeeded")
    return lines


def main(
    argv: Optional[List[str]] = None,
    *,
    runner: Optional[Runner] = None,
    root: Path = PROJECT_ROOT,
    which: Callable[[str], Optional[str]] = shutil.which,
) -> int:
    parser = argparse.ArgumentParser(
        description="Run the whole pipeline (00/01-05 steps, plus the R survival analysis) with one command."
    )
    parser.add_argument("--cohorts", nargs="+", metavar="COHORT",
                        help="Cohorts to run (space or comma separated): toy, luad_mskimpact_2021, hybrid. "
                             "Default: toy, plus the real and hybrid cohorts when the raw data is present.")
    parser.add_argument("--offline", action="store_true", help="Step 02 reads only the local MyVariant.info cache.")
    parser.add_argument("--skip-r", action="store_true", help="Skip the R Kaplan-Meier step (no Rscript needed).")
    parser.add_argument("--skip-annotate", action="store_true",
                        help="Skip step 02 (no network or cache needed; annotation columns stay NA).")
    parser.add_argument("--no-decisions", action="store_true", help="Pass --no-decisions to every step.")
    parser.add_argument("--dry-run", action="store_true", help="Print the planned commands and exit.")
    args = parser.parse_args(argv)

    requested = None
    if args.cohorts:
        requested = [c.strip() for item in args.cohorts for c in item.split(",") if c.strip()]
        unknown = sorted(set(requested) - set(COHORT_ORDER))
        if unknown or not requested:
            parser.error(f"unknown cohort(s) {', '.join(unknown) or '(none given)'}; choose from {', '.join(COHORT_ORDER)}")

    cohorts, notes = resolve_cohorts(requested, root)
    for note in notes:
        print(f"note: {note}")
    problems = preflight(cohorts, skip_r=args.skip_r, root=root, which=which)
    steps = plan_steps(cohorts, offline=args.offline, skip_r=args.skip_r, skip_annotate=args.skip_annotate,
                       no_decisions=args.no_decisions)
    if args.offline and "hybrid" in cohorts and not args.skip_annotate:
        print("note: hybrid adds three synthetic resistance variants that may not be in the MyVariant.info cache yet; "
              "if step 02 reports a cache miss, run it once without --offline")

    if args.dry_run:
        print(f"Planned {len(steps)} step(s) for: {', '.join(cohorts)}")
        for index, step in enumerate(steps, start=1):
            print(f"[{index}/{len(steps)}] {step.cohort}: $ {display(step)}")
        for problem in problems:
            print(f"warning (a real run would stop here): {problem}")
        return 0
    if problems:
        for problem in problems:
            print(f"ERROR: {problem}", file=sys.stderr)
        return 2

    results = run_pipeline(steps, runner or subprocess_runner(root))
    for line in summary_lines(results):
        print(line)
    return 0 if all(r.status == "ok" for r in results) else 1


if __name__ == "__main__":
    sys.exit(main())
