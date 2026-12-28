#!/usr/bin/env Rscript
# tests/test_survival.R -- tests for scripts/04_km_survival.R
#
# Run from anywhere:  Rscript tests/test_survival.R
# Exit status 0 when every test passes (skips are allowed), 1 otherwise.
# Self-contained: only base R, 'survival' and the script's own optional packages (survminer, ggplot2) are used;
# testthat is NOT required. Outputs are written to temporary directories only.

args_all <- commandArgs(trailingOnly = FALSE)
this_file <- normalizePath(sub("^--file=", "", args_all[grep("^--file=", args_all)][1]))
ROOT <- dirname(dirname(this_file))
source(file.path(ROOT, "scripts", "04_km_survival.R"))

# --------------------------------------------------------------------------- #
# Mini test harness
# --------------------------------------------------------------------------- #
.state <- new.env()
.state$assertions <- 0L
.state$passed <- 0L
.state$failed <- list()
.state$skipped <- list()

check <- function(ok, msg = "assertion failed") {
  .state$assertions <- .state$assertions + 1L
  if (!isTRUE(ok)) stop(msg, call. = FALSE)
  invisible(TRUE)
}
expect_true <- function(x, label = "expected TRUE") check(isTRUE(x), label)
expect_false <- function(x, label = "expected FALSE") check(identical(x, FALSE), label)
expect_equal <- function(actual, expected, label = "", tolerance = 1e-8) {
  res <- all.equal(actual, expected, tolerance = tolerance, check.attributes = FALSE)
  check(isTRUE(res), sprintf("%s expected %s, got %s (%s)", label, paste(deparse(expected), collapse = ""),
                             paste(deparse(actual), collapse = ""), paste(res, collapse = "; ")))
}
expect_identical <- function(actual, expected, label = "") {
  check(identical(actual, expected), sprintf("%s expected %s, got %s", label, paste(deparse(expected), collapse = ""),
                                              paste(deparse(actual), collapse = "")))
}
expect_match <- function(text, pattern, label = "") {
  check(any(grepl(pattern, text, fixed = FALSE)), sprintf("%s: '%s' does not match /%s/", label,
                                                          paste(utils::head(text, 3), collapse = " | "), pattern))
}
expect_fixed <- function(text, needle, label = "") {
  check(any(grepl(needle, text, fixed = TRUE)), sprintf("%s: '%s' not found in '%s'", label, needle,
                                                        substr(paste(text, collapse = " | "), 1, 300)))
}
expect_null <- function(x, label = "expected NULL") check(is.null(x), label)
expect_error <- function(expr, pattern = NULL) {
  msg <- tryCatch({
    force(expr)
    NULL
  }, error = function(e) conditionMessage(e))
  check(!is.null(msg), "expected an error but none was raised")
  if (!is.null(pattern)) check(grepl(pattern, msg), sprintf("error '%s' does not match /%s/", msg, pattern))
  invisible(msg)
}
skip_test <- function(reason) {
  stop(structure(class = c("test_skip", "error", "condition"), list(message = reason, call = NULL)))
}
test <- function(name, expr) {
  outcome <- tryCatch({
    force(expr)
    "pass"
  }, test_skip = function(s) {
    .state$skipped[[name]] <- conditionMessage(s)
    "skip"
  }, error = function(e) {
    .state$failed[[name]] <- conditionMessage(e)
    "fail"
  })
  if (outcome == "pass") .state$passed <- .state$passed + 1L
  cat(sprintf("%s %s\n", c(pass = "PASS", fail = "FAIL", skip = "SKIP")[[outcome]], name))
  invisible(outcome)
}

# --------------------------------------------------------------------------- #
# Fixtures and helpers
# --------------------------------------------------------------------------- #
new_dir <- function() {
  path <- tempfile("km_test_")
  dir.create(path, recursive = TRUE)
  path
}

mk <- function(tier, months, event, qc = rep("OK", length(tier)), ids = sprintf("P%03d", seq_along(tier))) {
  data.frame(patient_id = ids, os_months = months, os_event = event, os_qc = qc, highest_tier = tier,
             stringsAsFactors = FALSE)
}

write_tiers <- function(dir, cohort, df) {
  full <- data.frame(patient_id = df$patient_id, os_months = df$os_months, os_event = df$os_event, os_qc = df$os_qc,
                     highest_tier = df$highest_tier, n_variants_pass = 1L, n_variants_filtered = 0L,
                     top_variant = "EGFR p.L858R", pgx_flag = "NONE", pgx_genes = NA_character_,
                     stringsAsFactors = FALSE)
  path <- file.path(dir, paste0(cohort, "_patient_tiers.tsv"))
  utils::write.table(full, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  path
}

read_lines <- function(path) readLines(path, warn = FALSE)
read_table <- function(path) {
  utils::read.delim(path, sep = "\t", stringsAsFactors = FALSE, na.strings = "NA", check.names = FALSE)
}

quiet <- function(expr) {
  invisible(utils::capture.output(result <- force(expr)))
  result
}

with_packages <- function(available, expr) {
  old <- has_package
  assign("has_package", function(pkg) pkg %in% available, envir = globalenv())
  on.exit(assign("has_package", old, envir = globalenv()))
  force(expr)
}

# hand-checkable example: Tier I S(t) = .8, .6, (censor), .3 -> median 8; Tier III/None S = 2/3, 1/3 -> median 3
HAND <- mk(c(rep("I", 5), rep("III", 3)), c(2, 4, 6, 8, 10, 1, 3, 5), c(1, 1, 0, 1, 0, 1, 1, 1))

# three strata with ties, zero-time-free, III and NONE mixed
THREE <- rbind(
  mk(rep("I", 7), c(5, 8, 12, 15, 20, 20, 25), c(1, 0, 1, 1, 0, 1, 0), ids = sprintf("A%02d", 1:7)),
  mk(rep("II", 5), c(3, 6, 9, 9, 14), c(1, 1, 1, 0, 1), ids = sprintf("B%02d", 1:5)),
  mk(c("III", "NONE", "III", "NONE", "III", "NONE"), c(2, 4, 4, 7, 10, 16), c(1, 1, 1, 0, 1, 0), ids = sprintf("C%02d", 1:6))
)

manual_logrank_2 <- function(time, event, group) {
  # Standard two-group log-rank statistic written out by hand (independent of survival::survdiff).
  g1 <- levels(group)[1L]
  observed <- 0
  expected <- 0
  variance <- 0
  for (t in sort(unique(time[event == 1]))) {
    at_risk <- time >= t
    n <- sum(at_risk)
    n1 <- sum(at_risk & group == g1)
    d <- sum(time == t & event == 1)
    d1 <- sum(time == t & event == 1 & group == g1)
    observed <- observed + d1
    expected <- expected + d * n1 / n
    if (n > 1) variance <- variance + d * (n1 / n) * (1 - n1 / n) * (n - d) / (n - 1)
  }
  (observed - expected)^2 / variance
}

be32 <- function(bytes) sum(as.numeric(as.integer(bytes)) * 256^(3:0))
find_raw <- function(bytes, pattern) {
  for (i in which(bytes == pattern[1L])) {
    if (i + length(pattern) - 1L <= length(bytes) && all(bytes[i:(i + length(pattern) - 1L)] == pattern)) return(i)
  }
  NA_integer_
}
png_info <- function(path) {
  bytes <- readBin(path, "raw", file.size(path))
  signature <- as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a))
  info <- list(valid = identical(bytes[1:8], signature), width = be32(bytes[17:20]), height = be32(bytes[21:24]),
               dpi = NA_real_)
  phys <- find_raw(bytes, charToRaw("pHYs"))
  if (!is.na(phys) && as.integer(bytes[phys + 12L]) == 1L) info$dpi <- be32(bytes[(phys + 4L):(phys + 7L)]) * 0.0254
  info
}
pdf_pages <- function(path) {
  bytes <- readBin(path, "raw", file.size(path))
  text <- rawToChar(bytes[bytes != as.raw(0)])
  hits <- gregexpr("/Type /Page[^s]", text, useBytes = TRUE)[[1L]]
  if (hits[1L] == -1L) 0L else length(hits)
}

TOY_FILE <- file.path(ROOT, "results", "tables", "toy_patient_tiers.tsv")

# --------------------------------------------------------------------------- #
# Command line
# --------------------------------------------------------------------------- #
cat("== command line ==\n")

test("parse_args: defaults", {
  a <- parse_args(c("--cohort", "toy"))
  expect_identical(a$cohort, "toy")
  expect_identical(a$tables_dir, "results/tables")
  expect_identical(a$figures_dir, "results/figures")
  expect_identical(a$decisions, "DECISIONS.md")
  expect_false(a$no_decisions)
  expect_false(a$help)
})

test("parse_args: every flag, both separators", {
  a <- parse_args(c("--cohort", "luad_mskimpact_2021", "--tables-dir", "t", "--figures-dir", "f", "--decisions", "d.md",
                    "--no-decisions"))
  expect_identical(c(a$cohort, a$tables_dir, a$figures_dir, a$decisions), c("luad_mskimpact_2021", "t", "f", "d.md"))
  expect_true(a$no_decisions)
  b <- parse_args(c("--cohort=hybrid", "--tables-dir=/abs/t", "--figures-dir=f=g", "--decisions=x/y.md"))
  expect_identical(c(b$cohort, b$tables_dir, b$figures_dir, b$decisions), c("hybrid", "/abs/t", "f=g", "x/y.md"))
})

test("parse_args: all three cohorts accepted, help needs no cohort", {
  for (cohort in c("toy", "luad_mskimpact_2021", "hybrid")) expect_identical(parse_args(c("--cohort", cohort))$cohort, cohort)
  expect_true(parse_args("--help")$help)
  expect_true(parse_args(c("-h"))$help)
})

test("parse_args: errors are clear", {
  expect_error(parse_args(character(0)), "--cohort is required")
  expect_error(parse_args(c("--cohort", "bogus")), "invalid --cohort 'bogus'")
  expect_error(parse_args(c("--cohort", "toy", "--frobnicate")), "unknown argument '--frobnicate'")
  expect_error(parse_args(c("--cohort", "toy", "stray")), "unknown argument 'stray'")
  expect_error(parse_args(c("--cohort")), "missing value for --cohort")
  expect_error(parse_args(c("--cohort", "--no-decisions")), "missing value for --cohort")
  expect_error(parse_args(c("--cohort", "toy", "--tables-dir")), "missing value for --tables-dir")
  expect_error(parse_args(c("--cohort=")), "empty value for --cohort")
  expect_error(parse_args(c("--cohort", "toy", "--no-decisions=1")), "unknown argument")
})

test("main: usage errors return 2, help returns 0", {
  err <- utils::capture.output(status <- main(c("--cohort", "bogus")), type = "message")
  expect_identical(status, 2L)
  expect_fixed(err, "ERROR: invalid --cohort")
  expect_fixed(err, "Usage: Rscript scripts/04_km_survival.R")
  out <- utils::capture.output(status <- main("--help"))
  expect_identical(status, 0L)
  expect_fixed(out, "Defaults: --tables-dir results/tables")
})

test("resolve_path: relative paths hang off the project root, absolute ones are kept", {
  expect_identical(resolve_path("results/tables"), file.path(ROOT, "results/tables"))
  expect_identical(resolve_path("/abs/dir"), "/abs/dir")
  expect_identical(project_root(), ROOT)
})

# --------------------------------------------------------------------------- #
# Reading
# --------------------------------------------------------------------------- #
cat("== reading ==\n")

test("read_patient_tiers: parses the 03 output layout", {
  d <- new_dir()
  df <- mk(c("I", "II", "NONE"), c(12.5, 0, NA), c(1, 0, NA), c("OK", "ZERO_MONTHS", "MISSING_MONTHS"))
  path <- write_tiers(d, "toy", df)
  got <- read_patient_tiers(path)
  expect_identical(names(got), REQUIRED_COLUMNS)
  expect_identical(got$patient_id, c("P001", "P002", "P003"))
  expect_equal(got$os_months, c(12.5, 0, NA))
  expect_equal(got$os_event, c(1, 0, NA))
  expect_identical(got$os_qc, c("OK", "ZERO_MONTHS", "MISSING_MONTHS"))
  expect_true(is.numeric(got$os_months) && is.numeric(got$os_event))
})

test("read_patient_tiers: blank cells become NA", {
  d <- new_dir()
  path <- file.path(d, "toy_patient_tiers.tsv")
  writeLines(c(paste(REQUIRED_COLUMNS, collapse = "\t"), "P1\t\t\tMISSING_STATUS\tI", "P2\t3\t1\tOK\tII"), path)
  got <- read_patient_tiers(path)
  expect_true(is.na(got$os_months[1]) && is.na(got$os_event[1]))
  expect_equal(got$os_months[2], 3)
})

test("read_patient_tiers: missing file and missing columns", {
  d <- new_dir()
  expect_error(read_patient_tiers(file.path(d, "toy_patient_tiers.tsv")), "toy_patient_tiers.tsv: not found; run 03_tier_variants.py")
  path <- file.path(d, "toy_patient_tiers.tsv")
  writeLines(c("patient_id\tos_months", "P1\t1"), path)
  expect_error(read_patient_tiers(path), "missing required column\\(s\\): os_event, os_qc, highest_tier")
})

# --------------------------------------------------------------------------- #
# Analysis
# --------------------------------------------------------------------------- #
cat("== analysis ==\n")

test("analyze_km: stratum mapping merges III and NONE and keeps level order", {
  a <- analyze_km(THREE)
  expect_identical(levels(a$km_data$tier_group), c("Tier I", "Tier II", "Tier III/None"))
  expect_identical(as.character(a$km_data$tier_group[a$km_data$patient_id %in% sprintf("C%02d", 1:6)]), rep("Tier III/None", 6))
  expect_identical(unname(TIER_TO_STRATUM[c("I", "II", "III", "NONE")]), c("Tier I", "Tier II", "Tier III/None", "Tier III/None"))
  expect_identical(a$summary$group, KM_STRATA)
  expect_identical(a$summary$n, c(7L, 5L, 6L))
})

test("analyze_km: counts, medians and columns on a hand-checkable example", {
  a <- analyze_km(HAND)
  s <- a$summary
  expect_identical(names(s), SUMMARY_COLUMNS)
  expect_identical(s$stratify_by, rep("tier", 3))
  expect_identical(s$n, c(5L, 0L, 3L))
  expect_identical(s$n_events, c(3L, 0L, 3L))
  expect_identical(s$n_censored, c(2L, 0L, 0L))
  expect_equal(s$median_os[1], 8)
  expect_equal(s$median_os[3], 3)
  expect_true(all(is.na(s[2, c("median_os", "median_lcl", "median_ucl")])))
  expect_identical(s$dropped_reason, c(NA, "EMPTY_STRATUM", NA))
  expect_identical(a$present, c("Tier I", "Tier III/None"))
  expect_identical(a$n_analyzed, 8L)
})

test("analyze_km: fit uses survfit(Surv(os_months, os_event) ~ tier_group)", {
  a <- analyze_km(THREE)
  expect_true(inherits(a$fit, "survfit"))
  expect_fixed(paste(deparse(a$fit$call$formula), collapse = ""), "Surv(os_months, os_event) ~ tier_group")
  expect_identical(names(a$fit$strata), c("tier_group=Tier I", "tier_group=Tier II", "tier_group=Tier III/None"))
  expect_equal(unname(a$fit$n), c(7, 5, 6))  # patients per stratum (fit$strata counts time points)
  single <- analyze_km(mk(rep("I", 4), c(1, 2, 3, 4), c(1, 0, 1, 0)))
  expect_true(inherits(single$fit, "survfit") && is.null(single$fit$strata))
})

test("analyze_km: global log-rank equals survdiff and an independent hand calculation", {
  a <- analyze_km(HAND)
  g <- a$logrank[a$logrank$comparison == "global", ]
  expect_identical(names(a$logrank), LOGRANK_COLUMNS)
  manual <- manual_logrank_2(a$km_data$os_months, a$km_data$os_event, a$km_data$tier_group)
  expect_equal(g$chisq, manual, "chisq vs manual")
  direct <- survival::survdiff(Surv(os_months, os_event) ~ tier_group, data = a$km_data)
  expect_equal(g$chisq, unname(direct$chisq))
  expect_equal(g$df, 1)
  expect_equal(g$p_value, pchisq(manual, 1, lower.tail = FALSE))
  expect_true(is.na(g$p_adj_BH) && is.na(g$note))
  expect_identical(nrow(a$logrank), 1L)  # two strata: no pairwise rows
})

test("analyze_km: three strata give global df 2 and BH-adjusted pairwise tests matching hand calculations", {
  a <- analyze_km(THREE)
  lr <- a$logrank
  expect_identical(lr$comparison, c("global", "Tier I vs Tier II", "Tier I vs Tier III/None", "Tier II vs Tier III/None"))
  expect_equal(lr$df, c(2, 1, 1, 1))
  d <- a$km_data
  pairs <- list(c("Tier I", "Tier II"), c("Tier I", "Tier III/None"), c("Tier II", "Tier III/None"))
  manual_p <- numeric(0)
  for (i in seq_along(pairs)) {
    sub <- d[d$tier_group %in% pairs[[i]], ]
    grp <- factor(as.character(sub$tier_group), levels = pairs[[i]])
    chisq <- manual_logrank_2(sub$os_months, sub$os_event, grp)
    expect_equal(lr$chisq[i + 1L], chisq, paste("pair", i))
    manual_p[i] <- pchisq(chisq, 1, lower.tail = FALSE)
  }
  expect_equal(lr$p_value[-1], manual_p)
  expect_equal(lr$p_adj_BH[-1], p.adjust(manual_p, "BH"))
  expect_true(all(lr$p_adj_BH[-1] >= lr$p_value[-1] - 1e-12))
  expect_true(is.na(lr$p_adj_BH[1]))
  expect_equal(lr$p_value[1], pchisq(lr$chisq[1], 2, lower.tail = FALSE))
})

test("analyze_km: exclusions, ZERO_MONTHS kept, unrecognised os_qc excluded", {
  df <- mk(
    tier = c("I", "I", "II", "III", "NONE", "I", "II"),
    months = c(5, 0, NA, -2, 7, 8, 9),
    event = c(1, 0, 1, 1, NA, 0, 1),
    qc = c("OK", "ZERO_MONTHS", "MISSING_MONTHS", "NEGATIVE_MONTHS", "MISSING_STATUS", "SURPRISE", NA),
    ids = c("a", "b", "c", "d", "e", "f", "g")
  )
  a <- analyze_km(df)
  expect_identical(a$km_data$patient_id, c("a", "b"))
  expect_true(0 %in% a$km_data$os_months)
  expect_identical(a$n_zero_months, 1L)
  ex <- a$exclusions
  expect_identical(names(ex), EXCLUSION_COLUMNS)
  expect_identical(ex$patient_id, c("c", "d", "e", "f", "g"))
  expect_identical(ex$os_qc, c("MISSING_MONTHS", "NEGATIVE_MONTHS", "MISSING_STATUS", "SURPRISE", "NA"))
  expect_identical(ex$reason[1:3], unname(EXCLUSION_REASONS[c("MISSING_MONTHS", "NEGATIVE_MONTHS", "MISSING_STATUS")]))
  expect_identical(ex$reason[4:5], c("unrecognised os_qc 'SURPRISE'", "unrecognised os_qc 'NA'"))
  expect_identical(a$n_total, 7L)
})

test("analyze_km: invalid input fails loudly", {
  expect_error(analyze_km(rbind(mk("I", 1, 1, ids = "x"), mk("II", 2, 1, ids = "x"))), "duplicate patient_id.*x")
  expect_error(analyze_km(mk("IV", 1, 1)), "unrecognised highest_tier 'IV' for patient P001")
  expect_error(analyze_km(mk("I", NA, 1)), "numeric os_months >= 0 and os_event 0/1; 1 do not, e.g. P001")
  expect_error(analyze_km(mk("I", -3, 1)), "os_months >= 0")
  expect_error(analyze_km(mk("I", 3, 2)), "os_event 0/1")
  expect_error(analyze_km(mk("I", 3, NA)), "os_event 0/1")
  bad <- mk(c("I", "II"), c(1, 2), c(1, 1))
  bad$patient_id[2] <- NA
  expect_error(analyze_km(bad), "without patient_id")
})

test("analyze_km: real-cohort shape (Tier II empty, one MISSING_STATUS) still tests Tier I vs Tier III/None", {
  set.seed(42)
  n <- 93
  df <- mk(c(rep("I", 86), rep("III", 7)), round(rexp(n, 1 / 30), 1) + 0.1, rbinom(n, 1, 0.5))
  df$os_qc[1] <- "MISSING_STATUS"
  df$os_months[1] <- NA
  df$os_event[1] <- NA
  a <- analyze_km(df)
  expect_identical(a$n_analyzed, 92L)
  expect_identical(a$summary$n, c(85L, 0L, 7L))
  expect_identical(a$summary$dropped_reason, c(NA, "EMPTY_STRATUM", NA))
  expect_identical(a$present, c("Tier I", "Tier III/None"))
  g <- a$logrank
  expect_identical(nrow(g), 1L)
  expect_equal(g$df, 1)
  expect_true(!is.na(g$p_value) && g$p_value >= 0 && g$p_value <= 1)
  expect_identical(a$exclusions$patient_id, "P001")
})

test("analyze_km: single stratum, no analysable patients, no events, single patient, all time zero", {
  one <- analyze_km(mk(rep("II", 6), c(2, 4, 6, 8, 10, 12), c(1, 0, 1, 0, 1, 0)))
  expect_identical(one$present, "Tier II")
  expect_identical(one$summary$n, c(0L, 6L, 0L))
  expect_true(is.na(one$logrank$p_value))
  expect_identical(one$logrank$note, "NOT_COMPUTED: SINGLE_STRATUM")
  expect_true(!is.na(one$summary$median_os[2]) || one$summary$n_events[2] == 3L)

  nobody <- analyze_km(mk(c("I", "II"), c(NA, -1), c(NA, 1), c("MISSING_STATUS", "NEGATIVE_MONTHS")))
  expect_identical(nobody$present, character(0))
  expect_null(nobody$fit)
  expect_identical(nobody$summary$n, c(0L, 0L, 0L))
  expect_identical(nobody$summary$dropped_reason, rep("EMPTY_STRATUM", 3))
  expect_identical(nobody$logrank$note, "NOT_COMPUTED: NO_ANALYZABLE_PATIENTS")
  expect_identical(nrow(nobody$exclusions), 2L)

  empty <- analyze_km(mk(character(0), numeric(0), numeric(0)))
  expect_identical(empty$n_total, 0L)
  expect_identical(empty$present, character(0))

  censored <- analyze_km(mk(c(rep("I", 4), rep("II", 4)), 1:8 + 0.5, rep(0, 8)))
  expect_identical(censored$logrank$note, "NOT_COMPUTED: NO_EVENTS")
  expect_true(all(is.na(censored$summary$median_os[1:2])))
  expect_identical(censored$summary$n_censored[1:2], c(4L, 4L))

  solo <- analyze_km(mk("II", 12.5, 1))
  expect_identical(solo$summary$n, c(0L, 1L, 0L))
  expect_equal(solo$summary$median_os[2], 12.5)

  zero <- analyze_km(mk(c(rep("I", 3), rep("NONE", 3)), rep(0, 6), c(1, 0, 1, 0, 1, 0), rep("ZERO_MONTHS", 6)))
  expect_identical(zero$n_analyzed, 6L)
  expect_identical(zero$n_zero_months, 6L)
  expect_true(!is.na(zero$logrank$p_value))
})

test("logrank_test: formula, df and p-value", {
  d <- analyze_km(THREE)$km_data
  res <- logrank_test(d)
  direct <- survival::survdiff(Surv(os_months, os_event) ~ tier_group, data = d)
  expect_equal(res$chisq, unname(direct$chisq))
  expect_equal(res$df, 2)
  expect_equal(res$p, pchisq(direct$chisq, 2, lower.tail = FALSE))
  d$os_event[] <- 0
  expect_identical(logrank_test(d)$note, "NOT_COMPUTED: NO_EVENTS")
  one <- d[d$tier_group == "Tier I", ]
  expect_identical(logrank_test(one)$note, "NOT_COMPUTED: SINGLE_STRATUM")
})

# --------------------------------------------------------------------------- #
# Tables
# --------------------------------------------------------------------------- #
cat("== tables ==\n")

test("write_tsv: LF, NA tokens, number formatting, zero rows", {
  d <- new_dir()
  df <- data.frame(a = c("x", NA), b = c(31, 0.00000000123), c = c(1L, NA), e = c(NA_real_, 13.45), stringsAsFactors = FALSE)
  path <- file.path(d, "t.tsv")
  write_tsv(df, path)
  raw <- readBin(path, "raw", file.size(path))
  expect_false(as.raw(13) %in% raw)
  expect_identical(read_lines(path), c("a\tb\tc\te", "x\t31\t1\tNA", "NA\t0.00000000123\tNA\t13.45"))
  write_tsv(df[0, ], path)
  expect_identical(read_lines(path), "a\tb\tc\te")
})

test("run_km: writes three tables with exact columns, byte-identical on rerun", {
  d <- new_dir()
  write_tiers(d, "toy", HAND)
  figs <- file.path(d, "figs")
  quiet(run_km("toy", d, figs, file.path(d, "DECISIONS.md"), no_decisions = TRUE))
  s <- read_lines(file.path(d, "toy_km_summary.tsv"))
  expect_identical(s[1], paste(SUMMARY_COLUMNS, collapse = "\t"), "summary header")
  expect_identical(length(s), 4L)
  fields <- lapply(s[-1], function(line) strsplit(line, "\t", fixed = TRUE)[[1]])
  expect_identical(fields[[1]][c(1:6, 8:9)], c("tier", "Tier I", "5", "3", "2", "8", "NA", "NA"), "Tier I row")
  expect_identical(fields[[2]], c("tier", "Tier II", "0", "0", "0", "NA", "NA", "NA", "EMPTY_STRATUM"), "empty Tier II row")
  expect_identical(fields[[3]][c(1:6, 8:9)], c("tier", "Tier III/None", "3", "3", "0", "3", "NA", "NA"), "Tier III/None row")
  expect_true(!is.na(suppressWarnings(as.numeric(fields[[1]][7]))), "Tier I lower confidence limit is numeric")
  expect_identical(strsplit(read_lines(file.path(d, "toy_km_logrank.tsv"))[1], "\t")[[1]], LOGRANK_COLUMNS)
  expect_identical(read_lines(file.path(d, "toy_km_exclusions.tsv")), paste(EXCLUSION_COLUMNS, collapse = "\t"))
  first <- lapply(c("summary", "logrank", "exclusions"), function(k) {
    p <- file.path(d, sprintf("toy_km_%s.tsv", k))
    readBin(p, "raw", file.size(p))
  })
  quiet(run_km("toy", d, figs, file.path(d, "DECISIONS.md"), no_decisions = TRUE))
  second <- lapply(c("summary", "logrank", "exclusions"), function(k) {
    p <- file.path(d, sprintf("toy_km_%s.tsv", k))
    readBin(p, "raw", file.size(p))
  })
  expect_identical(first, second)
})

# --------------------------------------------------------------------------- #
# Figures
# --------------------------------------------------------------------------- #
cat("== figures ==\n")

check_png <- function(path) {
  expect_true(file.exists(path) && file.size(path) > 5000, "png exists and is non-trivial")
  info <- png_info(path)
  expect_true(info$valid, "png signature")
  expect_equal(c(info$width, info$height), c(FIG_WIDTH_IN * FIG_DPI, FIG_HEIGHT_IN * FIG_DPI), "png pixel size")
  if (!is.na(info$dpi)) expect_true(abs(info$dpi - 300) < 0.5, sprintf("png dpi is %.2f", info$dpi))
  info
}

test("run_km: PNG is 2400x2100 px at 300 dpi and PDF is a single page", {
  d <- new_dir()
  write_tiers(d, "toy", THREE)
  figs <- file.path(d, "figs")
  quiet(run_km("toy", d, figs, file.path(d, "D.md"), no_decisions = TRUE))
  info <- check_png(file.path(figs, "toy_km_os.png"))
  expect_false(is.na(info$dpi), "png carries a pHYs (dpi) chunk")
  expect_identical(pdf_pages(file.path(figs, "toy_km_os.pdf")), 1L)
})

test("select_engine: auto prefers survminer, then ggplot2, then base graphics", {
  expect_identical(with_packages(c("survminer", "ggplot2"), select_engine("auto")), "survminer")
  expect_identical(with_packages(c("ggplot2"), select_engine("auto")), "ggplot2")
  expect_identical(with_packages(character(0), select_engine("auto")), "base")
  expect_identical(with_packages(character(0), select_engine("base")), "base")
  expect_error(with_packages(c("ggplot2"), select_engine("survminer")), "survminer/ggplot2 .* not installed")
  expect_error(with_packages(character(0), select_engine("ggplot2")), "ggplot2 \\(>= 3.4.0\\) is not installed")
  expect_error(select_engine("bogus"))
})

engine_cases <- list(
  three_strata = THREE,
  tier_ii_empty = HAND,
  single_stratum = mk(rep("I", 6), c(2, 4, 6, 8, 10, 12), c(1, 0, 1, 0, 1, 0)),
  all_censored = mk(c(rep("I", 4), rep("II", 4)), 1:8 + 0.5, rep(0, 8)),
  all_time_zero = mk(c(rep("I", 3), rep("NONE", 3)), rep(0, 6), c(1, 0, 1, 0, 1, 0), rep("ZERO_MONTHS", 6)),
  single_patient = mk("II", 12.5, 1)
)

for (engine in c("survminer", "ggplot2", "base")) {
  local({
    engine <- engine
    test(sprintf("engine %s: draws every edge-case cohort at 300 dpi", engine), {
      if (engine == "survminer" && !has_package("survminer")) skip_test("survminer is not installed")
      if (engine == "ggplot2" && !ggplot2_ok()) skip_test("ggplot2 >= 3.4.0 is not installed")
      for (case in names(engine_cases)) {
        a <- analyze_km(engine_cases[[case]])
        built <- build_km_drawer(a, "toy", engine)
        expect_identical(built$engine, engine)
        path <- file.path(new_dir(), paste0(case, ".png"))
        save_km_figure(built$draw, path)
        check_png(path)
      }
    })
  })
}

test("auto engine falls back cleanly when survminer is absent", {
  a <- analyze_km(THREE)
  built <- with_packages(c("ggplot2"), build_km_drawer(a, "toy", "auto"))
  expect_identical(built$engine, "ggplot2")
  path <- file.path(new_dir(), "fallback.png")
  save_km_figure(built$draw, path, sub("png$", "pdf", path))
  check_png(path)
  expect_identical(pdf_pages(sub("png$", "pdf", path)), 1L)
  base_built <- with_packages(character(0), build_km_drawer(a, "toy", "auto"))
  expect_identical(base_built$engine, "base")
  path2 <- file.path(new_dir(), "base.png")
  save_km_figure(base_built$draw, path2, sub("png$", "pdf", path2))
  check_png(path2)
  expect_identical(pdf_pages(sub("png$", "pdf", path2)), 1L)
})

test("figure labels and helpers", {
  a <- analyze_km(HAND)
  expect_identical(stratum_labels(a$summary, a$present), c("Tier I (n=5, median 8.0 mo)", "Tier III/None (n=3, median 3.0 mo)"))
  c0 <- analyze_km(mk(c(rep("I", 3), rep("II", 3)), 1:6 + 0.5, rep(0, 6)))
  expect_identical(stratum_labels(c0$summary, c0$present), c("Tier I (n=3, median NR mo)", "Tier II (n=3, median NR mo)"))
  expect_match(logrank_label(a$logrank), "^Log-rank p = 0\\.[0-9]{4}$")
  expect_true(is.na(logrank_label(c0$logrank)))
  expect_identical(fmt_p(c(NA, 0.00001, 0.5)), c("NA", "<0.0001", "0.5000"))
  expect_identical(fmt_months(c(NA, 13.456)), c("NR", "13.5"))
  b <- time_breaks(analyze_km(THREE)$km_data)
  expect_true(b[1] == 0 && max(b) >= 25 && length(unique(diff(b))) == 1L)
  z <- time_breaks(data.frame(os_months = c(0, 0)))
  expect_true(z[1] == 0 && length(z) >= 2 && max(z) > 0)
})

test("save_km_figure: a failing draw leaves no files behind", {
  d <- new_dir()
  png_path <- file.path(d, "x.png")
  pdf_path <- file.path(d, "x.pdf")
  before <- length(grDevices::dev.list())
  expect_error(save_km_figure(function() stop("boom"), png_path, pdf_path), "figure could not be written: boom")
  expect_false(file.exists(png_path) || file.exists(pdf_path))
  expect_identical(length(grDevices::dev.list()), before, "no graphics device leaked")
})

# --------------------------------------------------------------------------- #
# Audit trail
# --------------------------------------------------------------------------- #
cat("== DECISIONS.md ==\n")

test("append_decisions: header, idempotence, preservation of existing text", {
  d <- new_dir()
  path <- file.path(d, "DECISIONS.md")
  e1 <- list(list(key = "04-x-km-a", text = "x: one"), list(key = "04-x-km-b", text = "x: two"))
  expect_identical(append_decisions(path, e1), 2L)
  lines <- read_lines(path)
  expect_identical(lines[1:3], c("# DECISIONS.md", "", "Human-in-the-loop audit trail of assumptions (missing values, deduplication, transcript selection, survival censoring)."))
  expect_identical(lines[5:6], c("- [04-x-km-a] (04_km_survival.R) x: one", "- [04-x-km-b] (04_km_survival.R) x: two"))
  expect_identical(append_decisions(path, e1), 0L)
  expect_identical(read_lines(path), lines)
  expect_identical(append_decisions(path, list(list(key = "04-x-km-a", text = "x: one"), list(key = "04-x-km-c", text = "x: three"))), 1L)
  expect_identical(length(read_lines(path)), length(lines) + 1L)

  other <- file.path(d, "other.md")
  writeLines("# DECISIONS.md\n\n- [02-toy-build-guard] (02_annotate_myvariant.py) kept", other, sep = "")
  expect_identical(append_decisions(other, e1[1]), 1L)
  got <- read_lines(other)
  expect_identical(got[3], "- [02-toy-build-guard] (02_annotate_myvariant.py) kept")
  expect_identical(got[4], "- [04-x-km-a] (04_km_survival.R) x: one")
})

test("km_decisions: population, medians, log-rank and figure text", {
  a <- analyze_km(rbind(THREE, mk("I", NA, NA, "MISSING_STATUS", "Z1"), mk("II", -1, 1, "NEGATIVE_MONTHS", "Z2")))
  e <- km_decisions("toy", a, list(path = "results/figures/toy_km_os.png", engine = "survminer"))
  keys <- vapply(e, function(x) x$key, character(1))
  expect_identical(keys, paste0("04-toy-km-", c("rules", "population", "medians", "logrank", "figure")))
  txt <- vapply(e, function(x) x$text, character(1))
  names(txt) <- keys
  expect_fixed(txt[["04-toy-km-population"]], "KM population: 18 of 20 patient(s) analysed (os_qc OK=18, ZERO_MONTHS=0 kept); excluded 2: MISSING_STATUS=1 (Z1); NEGATIVE_MONTHS=1 (Z2)")
  expect_fixed(txt[["04-toy-km-population"]], "Tier I n=7 (events=4, censored=3)")
  expect_match(txt[["04-toy-km-medians"]], "^toy: median OS in months \\(NR = not reached\\): Tier I [0-9.]+ \\(95% CI [0-9.NR]+-[0-9.NR]+\\); Tier II")
  expect_match(txt[["04-toy-km-logrank"]], "global log-rank test chisq=[0-9.]+, df=2, p=[0-9.]+; pairwise \\(BH-adjusted p\\): Tier I vs Tier II p=")
  expect_fixed(txt[["04-toy-km-figure"]], "results/figures/toy_km_os.png written at 300 dpi (8 x 7 in) with the survminer engine")
  expect_fixed(txt[["04-toy-km-rules"]], "ZERO_MONTHS (os_months = 0 is kept, Q8)")
  expect_true(all(startsWith(txt, "toy: ")))
})

test("km_decisions: empty strata, small strata, not-reached medians and missing log-rank", {
  a <- analyze_km(HAND)
  txt <- vapply(km_decisions("toy", a, NULL), function(x) x$text, character(1))
  expect_fixed(txt, "Tier II n=0 (empty, dropped)")
  expect_fixed(txt, "stratum(s) with fewer than 5 patients: Tier III/None; log-rank results are unreliable.")  # Tier I has n = 5
  expect_false(any(grepl("figure ", txt, fixed = TRUE) & grepl("written", txt, fixed = TRUE)))
  c0 <- analyze_km(mk(c(rep("I", 5), rep("II", 5)), 1:10 + 0.5, rep(0, 10)))
  txt0 <- vapply(km_decisions("toy", c0, NULL), function(x) x$text, character(1))
  expect_fixed(txt0, "Tier I NR (95% CI NR-NR)")
  expect_fixed(txt0, "global log-rank test not computed (NO_EVENTS).")
  nobody <- analyze_km(mk("I", NA, NA, "MISSING_STATUS"))
  txtn <- vapply(km_decisions("toy", nobody, NULL), function(x) x$text, character(1))
  expect_fixed(txtn, "no analysable patients: no model was fitted and no figure was drawn.")
  expect_fixed(txtn, "global log-rank test not computed (NO_ANALYZABLE_PATIENTS).")
})

test("km_decisions: long exclusion lists are truncated", {
  df <- mk(rep("I", 30), rep(NA, 30), rep(NA, 30), rep("MISSING_STATUS", 30))
  txt <- vapply(km_decisions("toy", analyze_km(df), NULL), function(x) x$text, character(1))
  expect_fixed(txt, "MISSING_STATUS=30 (P001, P002, P003, P004, P005, P006, P007, P008, P009, P010, ... (+20 more))")
})

test("run_km: DECISIONS.md is idempotent, additive, and skippable", {
  d <- new_dir()
  write_tiers(d, "toy", THREE)
  decisions <- file.path(d, "DECISIONS.md")
  figs <- file.path(d, "figs")
  out <- quiet(run_km("toy", d, figs, decisions))
  first <- read_lines(decisions)
  expect_identical(sum(grepl("^- \\[04-toy-km-", first)), 5L)
  quiet(run_km("toy", d, figs, decisions))
  expect_identical(read_lines(decisions), first)
  # new data -> new lines appended, old lines untouched
  write_tiers(d, "toy", rbind(THREE, mk("I", 30, 1, ids = "NEW1")))
  quiet(run_km("toy", d, figs, decisions))
  third <- read_lines(decisions)
  expect_true(length(third) > length(first))
  expect_identical(third[seq_along(first)], first)
  skip_path <- file.path(d, "skipped.md")
  quiet(run_km("toy", d, figs, skip_path, no_decisions = TRUE))
  expect_false(file.exists(skip_path))
})

# --------------------------------------------------------------------------- #
# End to end
# --------------------------------------------------------------------------- #
cat("== end to end ==\n")

test("main: toy-shaped cohort succeeds with custom directories", {
  d <- new_dir()
  write_tiers(d, "hybrid", THREE)
  figs <- file.path(d, "my_figs")
  decisions <- file.path(d, "dec.md")
  out <- utils::capture.output(status <- main(c("--cohort", "hybrid", "--tables-dir", d, "--figures-dir", figs,
                                                 "--decisions", decisions)))
  expect_identical(status, 0L)
  expect_true(file.exists(file.path(figs, "hybrid_km_os.png")))
  expect_true(file.exists(file.path(d, "hybrid_km_summary.tsv")))
  expect_fixed(out, "DECISIONS.md: 5 new entries")
  expect_fixed(read_lines(decisions), sprintf("(04_km_survival.R) hybrid: figure %s written at 300 dpi", file.path(figs, "hybrid_km_os.png")))
  out2 <- utils::capture.output(status2 <- main(c("--cohort", "hybrid", "--tables-dir", d, "--figures-dir", figs,
                                                   "--decisions", decisions)))
  expect_identical(status2, 0L)
  expect_fixed(out2, "DECISIONS.md: 0 new entries")
})

test("main: --no-decisions and missing input", {
  d <- new_dir()
  write_tiers(d, "toy", HAND)
  decisions <- file.path(d, "dec.md")
  quiet(status <- main(c("--cohort", "toy", "--tables-dir", d, "--figures-dir", file.path(d, "f"), "--decisions", decisions,
                         "--no-decisions")))
  expect_identical(status, 0L)
  expect_false(file.exists(decisions))
  empty <- new_dir()
  err <- utils::capture.output(status <- main(c("--cohort", "toy", "--tables-dir", empty, "--figures-dir", file.path(empty, "f"),
                                                 "--no-decisions")), type = "message")
  expect_identical(status, 1L)
  expect_fixed(err, "toy_patient_tiers.tsv: not found; run 03_tier_variants.py")
  expect_identical(length(list.files(empty)), 0L, "nothing is written when the input is missing")
})

test("main: no analysable patients writes tables and decisions but no figure", {
  d <- new_dir()
  write_tiers(d, "toy", mk(c("I", "II"), c(NA, -1), c(NA, 1), c("MISSING_STATUS", "NEGATIVE_MONTHS")))
  decisions <- file.path(d, "dec.md")
  out <- utils::capture.output(status <- main(c("--cohort", "toy", "--tables-dir", d, "--figures-dir", file.path(d, "f"),
                                                 "--decisions", decisions)))
  expect_identical(status, 0L)
  expect_fixed(out, "no analysable patients: figure not drawn")
  expect_false(dir.exists(file.path(d, "f")))
  s <- read_table(file.path(d, "toy_km_summary.tsv"))
  expect_identical(s$n, c(0L, 0L, 0L))
  expect_identical(nrow(read_table(file.path(d, "toy_km_exclusions.tsv"))), 2L)
  expect_fixed(read_lines(decisions), "no analysable patients")
  expect_false(any(grepl("04-toy-km-figure", read_lines(decisions), fixed = TRUE)))
})

test("main: invalid data in patient_tiers returns 1 with a message", {
  d <- new_dir()
  write_tiers(d, "toy", mk(c("I", "IV"), c(1, 2), c(1, 1)))
  err <- utils::capture.output(status <- main(c("--cohort", "toy", "--tables-dir", d, "--figures-dir", file.path(d, "f"),
                                                 "--no-decisions")), type = "message")
  expect_identical(status, 1L)
  expect_fixed(err, "ERROR: unrecognised highest_tier 'IV'")
})

test("toy patient_tiers from the Python pipeline: n=23 (12/6/5), exclusions, medians, log-rank", {
  if (!file.exists(TOY_FILE)) skip_test("results/tables/toy_patient_tiers.tsv not generated yet")
  d <- new_dir()
  file.copy(TOY_FILE, file.path(d, "toy_patient_tiers.tsv"))
  quiet(run_km("toy", d, file.path(d, "f"), file.path(d, "dec.md")))
  s <- read_table(file.path(d, "toy_km_summary.tsv"))
  expect_identical(s$group, KM_STRATA)
  expect_identical(s$n, c(12L, 6L, 5L))
  expect_identical(s$n_events, c(6L, 4L, 3L))
  expect_identical(s$n_censored, c(6L, 2L, 2L))
  expect_equal(s$median_os[1], 31)
  expect_true(s$median_os[2] >= 12.3 && s$median_os[2] <= 14.6)
  expect_equal(s$median_os[3], 11.9)
  ex <- read_table(file.path(d, "toy_km_exclusions.tsv"))
  expect_identical(ex$patient_id, c("TOY_P018", "TOY_P019"))
  expect_identical(ex$os_qc, c("MISSING_MONTHS", "NEGATIVE_MONTHS"))
  p <- read_table(file.path(d, "toy_patient_tiers.tsv"))
  kept <- p[p$os_qc %in% KEPT_OS_QC, ]
  expect_identical(nrow(kept), 23L)
  expect_true(0 %in% kept$os_months, "TOY_P024 (os_months = 0) is analysed")
  lr <- read_table(file.path(d, "toy_km_logrank.tsv"))
  expect_equal(round(lr$chisq[lr$comparison == "global"], 4), 4.7715, "regression value from survdiff")
  grp <- ifelse(kept$highest_tier == "I", "Tier I", ifelse(kept$highest_tier == "II", "Tier II", "Tier III/None"))
  pair <- kept[grp %in% c("Tier I", "Tier II"), ]
  g <- factor(ifelse(pair$highest_tier == "I", "Tier I", "Tier II"), levels = c("Tier I", "Tier II"))
  expect_equal(lr$chisq[lr$comparison == "Tier I vs Tier II"], manual_logrank_2(pair$os_months, pair$os_event, g))
  expect_true(all(lr$p_adj_BH[-1] >= lr$p_value[-1] - 1e-12))
  check_png(file.path(d, "f", "toy_km_os.png"))
})

# --------------------------------------------------------------------------- #
# Source hygiene
# --------------------------------------------------------------------------- #
cat("== source ==\n")

test("script uses base-R argument parsing, survival::survfit/survdiff, and no hard-coded paths", {
  src <- readLines(file.path(ROOT, "scripts", "04_km_survival.R"), warn = FALSE)
  code <- src[!grepl("^\\s*#", src)]
  expect_false(any(grepl("optparse|argparse|getopt|docopt|library\\((optparse|argparse|getopt)", code)), "no CLI packages")
  expect_true(any(grepl("commandArgs(trailingOnly = TRUE)", code, fixed = TRUE)))
  expect_true(any(grepl("survival::survfit(Surv(os_months, os_event) ~ tier_group", code, fixed = TRUE)))
  expect_true(any(grepl("survival::survdiff(Surv(os_months, os_event) ~ tier_group", code, fixed = TRUE)))
  expect_false(any(grepl("/home/|/Users/|C:\\\\", code)), "no absolute paths")
  expect_false(any(grepl("expected_", code, fixed = TRUE)), "oracle columns are never read")
})

# --------------------------------------------------------------------------- #
# Summary
# --------------------------------------------------------------------------- #
n_failed <- length(.state$failed)
cat(sprintf("\n%d tests: %d passed, %d failed, %d skipped (%d assertions)\n", .state$passed + n_failed + length(.state$skipped),
            .state$passed, n_failed, length(.state$skipped), .state$assertions))
for (name in names(.state$skipped)) cat(sprintf("  skipped: %s (%s)\n", name, .state$skipped[[name]]))
for (name in names(.state$failed)) cat(sprintf("  FAILED: %s\n    %s\n", name, .state$failed[[name]]))
quit(status = if (n_failed) 1L else 0L, save = "no")
