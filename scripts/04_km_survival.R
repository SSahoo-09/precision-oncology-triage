#!/usr/bin/env Rscript
# 04_km_survival.R -- Kaplan-Meier overall survival by clinical tier (PLAN.md section 4).
#
# Usage:
#   Rscript scripts/04_km_survival.R --cohort {toy,luad_mskimpact_2021,hybrid}
#           [--tables-dir results/tables] [--figures-dir results/figures]
#           [--decisions DECISIONS.md] [--no-decisions]
#
# Input : <tables-dir>/{cohort}_patient_tiers.tsv   (from 03_tier_variants.py)
# Output: <tables-dir>/{cohort}_km_summary.tsv      one row per stratum (Tier I, Tier II, Tier III/None)
#         <tables-dir>/{cohort}_km_logrank.tsv      global log-rank (+ pairwise, BH-adjusted, with >= 3 strata)
#         <tables-dir>/{cohort}_km_exclusions.tsv   patients left out of the KM analysis, with the reason
#         <figures-dir>/{cohort}_km_os.png          300 dpi Kaplan-Meier plot (+ .pdf with the same name)
#         DECISIONS.md                              idempotent audit entries (skipped with --no-decisions)
#
# Rules
#   * Patients are kept when os_qc is OK or ZERO_MONTHS (os_months == 0 is kept, Q8). MISSING_STATUS,
#     MISSING_MONTHS, NEGATIVE_MONTHS and any unrecognised os_qc are excluded and listed.
#   * Strata: highest_tier I -> "Tier I", II -> "Tier II", III or NONE -> "Tier III/None".
#   * Empty strata keep a row in km_summary (n = 0, dropped_reason = EMPTY_STRATUM) and are left out of the
#     model. With a single non-empty stratum the log-rank test is not computed (note SINGLE_STRATUM) and the
#     curve is still drawn. With no analysable patient no model or figure is produced.
#   * The model is survfit(Surv(os_months, os_event) ~ tier_group); the log-rank test is survdiff on the same
#     formula. No minimum stratum size is enforced; strata with n < 5 are flagged in the log.
#   * Plot engine: survminer::ggsurvplot when installed (risk table, censor ticks, median OS in the legend,
#     log-rank p-value), otherwise ggplot2 (>= 3.4.0) with the same elements, otherwise base graphics.
#   * OS_MONTHS time origin is dataset-defined and is not verified here (Q8).
#
# Exit status: 0 success, 1 runtime error (missing/invalid input, figure failure), 2 usage error.
# Only base R plus the 'survival' package are needed to run; survminer and ggplot2 are optional.

if (!requireNamespace("survival", quietly = TRUE)) {
  stop("The 'survival' package is required (it ships with R; install.packages('survival')).", call. = FALSE)
}
suppressPackageStartupMessages(library(survival))

COHORTS <- c("toy", "luad_mskimpact_2021", "hybrid")
KM_STRATA <- c("Tier I", "Tier II", "Tier III/None")
TIER_TO_STRATUM <- c(I = "Tier I", II = "Tier II", III = "Tier III/None", NONE = "Tier III/None")
KEPT_OS_QC <- c("OK", "ZERO_MONTHS")
EXCLUSION_REASONS <- c(
  MISSING_STATUS = "OS_STATUS missing or not 0:LIVING / 1:DECEASED",
  MISSING_MONTHS = "OS_MONTHS missing or non-numeric",
  NEGATIVE_MONTHS = "OS_MONTHS negative"
)
REQUIRED_COLUMNS <- c("patient_id", "os_months", "os_event", "os_qc", "highest_tier")
SUMMARY_COLUMNS <- c("stratify_by", "group", "n", "n_events", "n_censored", "median_os", "median_lcl",
                     "median_ucl", "dropped_reason")
LOGRANK_COLUMNS <- c("stratify_by", "comparison", "chisq", "df", "p_value", "p_adj_BH", "note")
EXCLUSION_COLUMNS <- c("patient_id", "os_qc", "reason")
SMALL_STRATUM_N <- 5L
MAX_IDS_LOGGED <- 10L
PALETTE <- c("Tier I" = "#0072B2", "Tier II" = "#D55E00", "Tier III/None" = "#009E73")  # Okabe-Ito
FIG_WIDTH_IN <- 8
FIG_HEIGHT_IN <- 7
FIG_DPI <- 300

# --------------------------------------------------------------------------- #
# Small helpers
# --------------------------------------------------------------------------- #
km_stop <- function(...) stop(paste0(...), call. = FALSE)

has_package <- function(pkg) requireNamespace(pkg, quietly = TRUE)

ggplot2_ok <- function() has_package("ggplot2") && utils::packageVersion("ggplot2") >= "3.4.0"

script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(file_arg)) normalizePath(file_arg[1], mustWork = FALSE) else NA_character_
}

project_root <- function() {
  path <- script_path()
  if (is.na(path)) getwd() else dirname(dirname(path))
}

resolve_path <- function(path) {
  if (grepl("^(/|~|[A-Za-z]:[/\\\\])", path)) path.expand(path) else file.path(project_root(), path)
}

num_str <- function(x) {
  vapply(x, function(v) {
    if (length(v) == 0L || is.na(v)) "NA" else format(signif(v, 8), digits = 8, scientific = FALSE, trim = TRUE)
  }, character(1))
}

fmt_months <- function(x) {
  vapply(x, function(v) if (is.na(v)) "NR" else sprintf("%.1f", v), character(1), USE.NAMES = FALSE)
}

fmt_p <- function(p) {
  vapply(p, function(v) if (is.na(v)) "NA" else if (v < 1e-4) "<0.0001" else sprintf("%.4f", v),
         character(1), USE.NAMES = FALSE)
}

cell_str <- function(x) {
  if (length(x) == 0L || is.na(x)) {
    "NA"
  } else if (is.numeric(x) && !is.integer(x)) {
    num_str(x)
  } else {
    as.character(x)
  }
}

write_tsv <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  out <- lapply(df, function(column) vapply(column, cell_str, character(1), USE.NAMES = FALSE))
  lines <- paste(names(df), collapse = "\t")
  if (nrow(df) > 0L) lines <- c(lines, do.call(paste, c(unname(out), sep = "\t")))
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  writeLines(lines, con, sep = "\n", useBytes = TRUE)
  invisible(path)
}


# --------------------------------------------------------------------------- #
# Command line (base R only)
# --------------------------------------------------------------------------- #
usage_text <- function() {
  paste0(
    "Usage: Rscript scripts/04_km_survival.R --cohort {", paste(COHORTS, collapse = ","), "}\n",
    "         [--tables-dir DIR] [--figures-dir DIR] [--decisions FILE] [--no-decisions]\n",
    "Defaults: --tables-dir results/tables  --figures-dir results/figures  --decisions DECISIONS.md\n"
  )
}

parse_args <- function(argv) {
  out <- list(cohort = NA_character_, tables_dir = "results/tables", figures_dir = "results/figures",
              decisions = "DECISIONS.md", no_decisions = FALSE, help = FALSE)
  value_flags <- c("--cohort" = "cohort", "--tables-dir" = "tables_dir", "--figures-dir" = "figures_dir",
                   "--decisions" = "decisions")
  i <- 1L
  while (i <= length(argv)) {
    token <- argv[i]
    if (token %in% c("-h", "--help")) {
      out$help <- TRUE
      i <- i + 1L
      next
    }
    if (token == "--no-decisions") {
      out$no_decisions <- TRUE
      i <- i + 1L
      next
    }
    inline <- grepl("^--[^=]+=", token)
    flag <- if (inline) sub("=.*$", "", token) else token
    if (!(flag %in% names(value_flags))) km_stop("unknown argument '", token, "'")
    if (inline) {
      value <- sub("^[^=]*=", "", token)
      i <- i + 1L
    } else {
      if (i == length(argv) || grepl("^--", argv[i + 1L])) km_stop("missing value for ", flag)
      value <- argv[i + 1L]
      i <- i + 2L
    }
    if (!nzchar(value)) km_stop("empty value for ", flag)
    out[[value_flags[[flag]]]] <- value
  }
  if (out$help) return(out)
  if (is.na(out$cohort)) km_stop("--cohort is required")
  if (!(out$cohort %in% COHORTS)) {
    km_stop("invalid --cohort '", out$cohort, "' (choose from ", paste(COHORTS, collapse = ", "), ")")
  }
  out
}

# --------------------------------------------------------------------------- #
# Input
# --------------------------------------------------------------------------- #
read_patient_tiers <- function(path) {
  if (!file.exists(path)) {
    km_stop(basename(path), ": not found; run 03_tier_variants.py for this cohort first")
  }
  raw <- utils::read.delim(path, sep = "\t", header = TRUE, quote = "", comment.char = "",
                           na.strings = "NA", stringsAsFactors = FALSE, check.names = FALSE,
                           colClasses = "character")
  missing <- setdiff(REQUIRED_COLUMNS, names(raw))
  if (length(missing)) km_stop(basename(path), ": missing required column(s): ", paste(missing, collapse = ", "))
  blank_to_na <- function(x) {
    x <- trimws(x)
    x[!nzchar(x)] <- NA_character_
    x
  }
  data.frame(
    patient_id = blank_to_na(raw$patient_id),
    os_months = suppressWarnings(as.numeric(blank_to_na(raw$os_months))),
    os_event = suppressWarnings(as.numeric(blank_to_na(raw$os_event))),
    os_qc = blank_to_na(raw$os_qc),
    highest_tier = blank_to_na(raw$highest_tier),
    stringsAsFactors = FALSE
  )
}

# --------------------------------------------------------------------------- #
# Analysis
# --------------------------------------------------------------------------- #
stratum_table <- function(fit, present) {
  # One row per present stratum with the fit's median and confidence limits.
  tab <- summary(fit)$table
  if (is.null(dim(tab))) tab <- matrix(tab, nrow = 1L, dimnames = list(present[1L], names(tab)))
  rows <- sub("^tier_group=", "", rownames(tab))
  tab <- tab[match(present, rows), , drop = FALSE]
  data.frame(group = present, median = unname(tab[, "median"]), lcl = unname(tab[, "0.95LCL"]),
             ucl = unname(tab[, "0.95UCL"]), stringsAsFactors = FALSE)
}

logrank_test <- function(km_data) {
  # Returns list(chisq, df, p, note) for a data frame whose tier_group has the compared strata.
  km_data$tier_group <- droplevels(km_data$tier_group)
  k <- nlevels(km_data$tier_group)
  if (k < 2L) return(list(chisq = NA_real_, df = NA_real_, p = NA_real_, note = "NOT_COMPUTED: SINGLE_STRATUM"))
  if (sum(km_data$os_event) == 0) {
    return(list(chisq = NA_real_, df = NA_real_, p = NA_real_, note = "NOT_COMPUTED: NO_EVENTS"))
  }
  result <- tryCatch(survival::survdiff(Surv(os_months, os_event) ~ tier_group, data = km_data),
                     error = function(e) conditionMessage(e))
  if (is.character(result)) {
    return(list(chisq = NA_real_, df = NA_real_, p = NA_real_, note = paste0("NOT_COMPUTED: ", result)))
  }
  df <- length(result$n) - 1L
  list(chisq = unname(result$chisq), df = as.numeric(df),
       p = stats::pchisq(result$chisq, df = df, lower.tail = FALSE), note = NA_character_)
}

analyze_km <- function(patients) {
  # patients: data frame with the REQUIRED_COLUMNS (as returned by read_patient_tiers).
  if (anyDuplicated(patients$patient_id[!is.na(patients$patient_id)])) {
    dup <- unique(patients$patient_id[duplicated(patients$patient_id)])
    km_stop("duplicate patient_id in the patient_tiers table, e.g. ", dup[1L])
  }
  if (anyNA(patients$patient_id)) km_stop("patient_tiers table has rows without patient_id")
  bad_tier <- !(patients$highest_tier %in% names(TIER_TO_STRATUM))
  if (any(bad_tier)) {
    km_stop("unrecognised highest_tier '", patients$highest_tier[bad_tier][1L], "' for patient ",
            patients$patient_id[bad_tier][1L], " (expected I, II, III or NONE)")
  }

  kept <- patients$os_qc %in% KEPT_OS_QC
  excluded <- patients[!kept, , drop = FALSE]
  reason <- unname(EXCLUSION_REASONS[excluded$os_qc])
  reason[is.na(reason)] <- paste0("unrecognised os_qc '", excluded$os_qc[is.na(reason)], "'")
  exclusions <- data.frame(patient_id = excluded$patient_id,
                           os_qc = ifelse(is.na(excluded$os_qc), "NA", excluded$os_qc),
                           reason = reason, stringsAsFactors = FALSE)
  exclusions <- exclusions[order(exclusions$patient_id), , drop = FALSE]
  rownames(exclusions) <- NULL

  km_data <- patients[kept, , drop = FALSE]
  invalid <- is.na(km_data$os_months) | km_data$os_months < 0 | !(km_data$os_event %in% c(0, 1))
  if (any(invalid)) {
    km_stop("patients with os_qc OK/ZERO_MONTHS must have numeric os_months >= 0 and os_event 0/1; ",
            sum(invalid), " do not, e.g. ", km_data$patient_id[invalid][1L])
  }
  km_data$tier_group <- unname(TIER_TO_STRATUM[km_data$highest_tier])
  km_data <- km_data[order(km_data$patient_id), c("patient_id", "os_months", "os_event", "tier_group")]
  rownames(km_data) <- NULL

  n_by <- vapply(KM_STRATA, function(s) sum(km_data$tier_group == s), numeric(1))
  present <- KM_STRATA[n_by > 0]
  km_data$tier_group <- factor(km_data$tier_group, levels = present)

  fit <- NULL
  stats <- data.frame(group = character(0), median = numeric(0), lcl = numeric(0), ucl = numeric(0))
  if (length(present) >= 2L) {
    fit <- survival::survfit(Surv(os_months, os_event) ~ tier_group, data = km_data)
  } else if (length(present) == 1L) {
    fit <- survival::survfit(Surv(os_months, os_event) ~ 1, data = km_data)
  }
  if (!is.null(fit)) stats <- stratum_table(fit, present)

  summary_rows <- lapply(KM_STRATA, function(s) {
    in_stratum <- km_data$tier_group == s & !is.na(km_data$tier_group)
    n <- sum(in_stratum)
    events <- sum(km_data$os_event[in_stratum])
    row <- stats[stats$group == s, , drop = FALSE]
    data.frame(
      stratify_by = "tier", group = s, n = as.integer(n), n_events = as.integer(events),
      n_censored = as.integer(n - events),
      median_os = if (nrow(row)) row$median else NA_real_,
      median_lcl = if (nrow(row)) row$lcl else NA_real_,
      median_ucl = if (nrow(row)) row$ucl else NA_real_,
      dropped_reason = if (n == 0L) "EMPTY_STRATUM" else NA_character_,
      stringsAsFactors = FALSE
    )
  })
  summary_tbl <- do.call(rbind, summary_rows)

  if (length(present) == 0L) {
    global <- list(chisq = NA_real_, df = NA_real_, p = NA_real_, note = "NOT_COMPUTED: NO_ANALYZABLE_PATIENTS")
  } else {
    global <- logrank_test(km_data)
  }
  logrank_rows <- list(data.frame(stratify_by = "tier", comparison = "global", chisq = global$chisq,
                                  df = global$df, p_value = global$p, p_adj_BH = NA_real_, note = global$note,
                                  stringsAsFactors = FALSE))
  if (length(present) >= 3L) {
    pairs <- utils::combn(present, 2L, simplify = FALSE)
    pair_rows <- lapply(pairs, function(pair) {
      sub_data <- km_data[km_data$tier_group %in% pair, , drop = FALSE]
      sub_data$tier_group <- factor(as.character(sub_data$tier_group), levels = pair)
      res <- logrank_test(sub_data)
      data.frame(stratify_by = "tier", comparison = paste(pair, collapse = " vs "), chisq = res$chisq,
                 df = res$df, p_value = res$p, p_adj_BH = NA_real_, note = res$note, stringsAsFactors = FALSE)
    })
    pair_tbl <- do.call(rbind, pair_rows)
    pair_tbl$p_adj_BH <- stats::p.adjust(pair_tbl$p_value, method = "BH")
    logrank_rows <- c(logrank_rows, list(pair_tbl))
  }
  logrank_tbl <- do.call(rbind, logrank_rows)
  rownames(logrank_tbl) <- NULL

  list(km_data = km_data, exclusions = exclusions, summary = summary_tbl, logrank = logrank_tbl, fit = fit,
       present = present, n_total = nrow(patients), n_analyzed = nrow(km_data),
       n_zero_months = sum(patients$os_qc == "ZERO_MONTHS", na.rm = TRUE),
       qc_counts = table(factor(ifelse(is.na(patients$os_qc), "NA", patients$os_qc))))
}

# --------------------------------------------------------------------------- #
# Plot
# --------------------------------------------------------------------------- #
stratum_labels <- function(summary_tbl, present) {
  vapply(present, function(s) {
    row <- summary_tbl[summary_tbl$group == s, ]
    sprintf("%s (n=%d, median %s mo)", s, row$n, fmt_months(row$median_os))
  }, character(1), USE.NAMES = FALSE)
}

logrank_label <- function(logrank_tbl) {
  global <- logrank_tbl[logrank_tbl$comparison == "global", ]
  if (nrow(global) == 0L || is.na(global$p_value)) return(NA_character_)
  paste0("Log-rank p = ", fmt_p(global$p_value))
}

time_breaks <- function(km_data) {
  max_time <- max(km_data$os_months)
  if (!is.finite(max_time) || max_time <= 0) max_time <- 1
  pretty(c(0, max_time), n = 6)
}

select_engine <- function(engine = "auto") {
  engine <- match.arg(engine, c("auto", "survminer", "ggplot2", "base"))
  if (engine == "auto") {
    if (has_package("survminer") && ggplot2_ok()) return("survminer")
    if (ggplot2_ok()) return("ggplot2")
    return("base")
  }
  if (engine == "survminer" && !(has_package("survminer") && ggplot2_ok())) {
    km_stop("plot engine 'survminer' requested but survminer/ggplot2 (>= 3.4.0) are not installed")
  }
  if (engine == "ggplot2" && !ggplot2_ok()) km_stop("plot engine 'ggplot2' requested but ggplot2 (>= 3.4.0) is not installed")
  engine
}

km_curve_frame <- function(fit, present) {
  sm <- summary(fit, censored = TRUE)
  stratum <- if (is.null(sm$strata)) rep(present[1L], length(sm$time)) else sub("^tier_group=", "", as.character(sm$strata))
  curve <- data.frame(stratum = stratum, time = sm$time, surv = sm$surv, lower = sm$lower, upper = sm$upper,
                      n.censor = sm$n.censor, stringsAsFactors = FALSE)
  start <- data.frame(stratum = present, time = 0, surv = 1, lower = 1, upper = 1, n.censor = 0,
                      stringsAsFactors = FALSE)
  curve <- rbind(start, curve)
  curve <- curve[order(match(curve$stratum, present), curve$time, -curve$surv), ]
  curve$stratum <- factor(curve$stratum, levels = present)
  curve
}

risk_frame <- function(fit, present, breaks) {
  rs <- summary(fit, times = breaks, extend = TRUE)
  stratum <- if (is.null(rs$strata)) rep(present[1L], length(rs$time)) else sub("^tier_group=", "", as.character(rs$strata))
  data.frame(stratum = factor(stratum, levels = present), time = rs$time, n.risk = rs$n.risk)
}

drawer_survminer <- function(fit, km_data, labels, colors, title, pval_text, breaks, any_median) {
  step <- breaks[2L] - breaks[1L]
  plot_obj <- survminer::ggsurvplot(
    fit, data = km_data, palette = unname(colors), size = 0.9,
    conf.int = TRUE, conf.int.alpha = 0.08,
    censor = TRUE, censor.shape = "|", censor.size = 3,
    risk.table = TRUE, risk.table.col = "strata", risk.table.height = 0.26, risk.table.y.text = FALSE,
    risk.table.title = "Number at risk",
    pval = if (is.na(pval_text)) FALSE else pval_text, pval.size = 4,
    surv.median.line = if (any_median) "hv" else "none",
    legend = "top", legend.title = "", legend.labs = labels,
    xlab = "Time (months)", ylab = "Overall survival probability", title = title,
    break.time.by = step, xlim = c(0, max(breaks)),
    ggtheme = ggplot2::theme_classic(base_size = 12), tables.theme = survminer::theme_cleantable()
  )
  function() print(plot_obj)
}

drawer_ggplot2 <- function(fit, present, labels, colors, title, pval_text, breaks) {
  curve <- km_curve_frame(fit, present)
  censored <- curve[curve$n.censor > 0, , drop = FALSE]
  risk <- risk_frame(fit, present, breaks)
  scale_colors <- colors[present]
  p_main <- ggplot2::ggplot(curve, ggplot2::aes(x = time, y = surv, colour = stratum)) +
    ggplot2::geom_step(ggplot2::aes(y = lower), linetype = "dashed", linewidth = 0.3, alpha = 0.6, na.rm = TRUE) +
    ggplot2::geom_step(ggplot2::aes(y = upper), linetype = "dashed", linewidth = 0.3, alpha = 0.6, na.rm = TRUE) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::geom_point(data = censored, shape = 124, size = 2.5) +
    ggplot2::scale_colour_manual(values = scale_colors, breaks = present, labels = labels, name = NULL) +
    ggplot2::scale_x_continuous(breaks = breaks, limits = c(0, max(breaks)), expand = c(0.01, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    ggplot2::labs(title = title, x = NULL, y = "Overall survival probability") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(legend.position = "top", plot.title = ggplot2::element_text(face = "bold"))
  if (!is.na(pval_text)) {
    p_main <- p_main + ggplot2::annotate("text", x = 0, y = 0.05, label = pval_text, hjust = 0, size = 4)
  }
  p_risk <- ggplot2::ggplot(risk, ggplot2::aes(x = time, y = stratum, label = n.risk, colour = stratum)) +
    ggplot2::geom_text(size = 3.4) +
    ggplot2::scale_colour_manual(values = scale_colors, guide = "none") +
    ggplot2::scale_x_continuous(breaks = breaks, limits = c(0, max(breaks)), expand = c(0.01, 0)) +
    ggplot2::scale_y_discrete(limits = rev(present)) +
    ggplot2::labs(title = "Number at risk", x = "Time (months)", y = NULL) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(size = 10, face = "bold"))
  g_main <- suppressMessages(ggplot2::ggplotGrob(p_main))
  g_risk <- suppressMessages(ggplot2::ggplotGrob(p_risk))
  shared <- grid::unit.pmax(g_main$widths[2:5], g_risk$widths[2:5])
  g_main$widths[2:5] <- shared
  g_risk$widths[2:5] <- shared
  function() {
    suppressMessages({
      grid::grid.newpage()
      grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1, heights = grid::unit(c(3, 1), "null"))))
      grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
      grid::grid.draw(g_main)
      grid::popViewport()
      grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
      grid::grid.draw(g_risk)
      grid::popViewport(2)
    })
  }
}

drawer_base <- function(fit, present, labels, colors, title, pval_text, breaks) {
  risk <- risk_frame(fit, present, breaks)
  k <- length(present)
  cols <- unname(colors[present])
  function() {
    op <- graphics::par(mar = c(5 + k + 1, 4.5, 4, 1))
    on.exit(graphics::par(op))
    plot(fit, col = cols, lwd = 2, conf.int = FALSE, mark.time = TRUE, pch = 3, cex = 0.6, xlab = "Time (months)",
         ylab = "Overall survival probability", main = title, xlim = c(0, max(breaks)), ylim = c(0, 1),
         las = 1, xaxt = "n")
    graphics::axis(1, at = breaks)
    graphics::legend("topright", legend = labels, col = cols, lwd = 2, bty = "n", cex = 0.85)
    if (!is.na(pval_text)) graphics::text(0, 0.04, pval_text, adj = c(0, 0), cex = 0.95)
    graphics::mtext("Number at risk", side = 1, line = 4, adj = 0, font = 2, cex = 0.85)
    for (i in seq_len(k)) {
      values <- risk$n.risk[risk$stratum == present[i]]
      graphics::mtext(present[i], side = 1, line = 4 + i, at = -0.02 * max(breaks), adj = 1, col = cols[i], cex = 0.8)
      graphics::mtext(as.character(values), side = 1, line = 4 + i, at = risk$time[risk$stratum == present[i]],
                      col = cols[i], cex = 0.8)
    }
  }
}

build_km_drawer <- function(analysis, cohort, engine = "auto") {
  # Returns list(draw = function() drawing on the current device, engine = name used).
  engine <- select_engine(engine)
  present <- analysis$present
  labels <- stratum_labels(analysis$summary, present)
  pval_text <- logrank_label(analysis$logrank)
  breaks <- time_breaks(analysis$km_data)
  title <- sprintf("Overall survival by clinical tier (%s)", cohort)
  any_median <- any(!is.na(analysis$summary$median_os))
  draw <- switch(
    engine,
    survminer = drawer_survminer(analysis$fit, analysis$km_data, labels, PALETTE[present], title, pval_text, breaks,
                                 any_median),
    ggplot2 = drawer_ggplot2(analysis$fit, present, labels, PALETTE, title, pval_text, breaks),
    base = drawer_base(analysis$fit, present, labels, PALETTE, title, pval_text, breaks)
  )
  list(draw = draw, engine = engine)
}

save_km_figure <- function(draw, png_path, pdf_path = NULL, width = FIG_WIDTH_IN, height = FIG_HEIGHT_IN,
                           res = FIG_DPI) {
  dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
  png_args <- list(filename = png_path, width = width, height = height, units = "in", res = res)
  if (isTRUE(capabilities("cairo"))) png_args$type <- "cairo"
  render <- function(open_device) {
    open_device()
    tryCatch(draw(), finally = grDevices::dev.off())
  }
  tryCatch({
    render(function() do.call(grDevices::png, png_args))
    # onefile = FALSE keeps a single page: grid.newpage() on a fresh pdf device would leave a blank first page.
    if (!is.null(pdf_path)) render(function() grDevices::pdf(pdf_path, width = width, height = height, onefile = FALSE))
  }, error = function(e) {
    unlink(c(png_path, pdf_path))
    km_stop("figure could not be written: ", conditionMessage(e))
  })
  invisible(c(png_path, pdf_path))
}

# --------------------------------------------------------------------------- #
# Audit trail
# --------------------------------------------------------------------------- #
DECISIONS_HEADER <- c(
  "# DECISIONS.md", "",
  paste0("Human-in-the-loop audit trail of assumptions (missing values, deduplication, ",
         "transcript selection, survival censoring)."),
  ""
)

append_decisions <- function(path, entries) {
  # entries: list of list(key=, text=). Appends lines not already present; returns the number appended.
  existing <- if (file.exists(path)) readLines(path, warn = FALSE, encoding = "UTF-8") else character(0)
  new_lines <- character(0)
  for (entry in entries) {
    line <- sprintf("- [%s] (04_km_survival.R) %s", entry$key, entry$text)
    if (!(line %in% existing) && !(line %in% new_lines)) new_lines <- c(new_lines, line)
  }
  if (!length(new_lines)) return(0L)
  if (!length(existing)) existing <- DECISIONS_HEADER
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  writeLines(c(existing, new_lines), con, sep = "\n", useBytes = TRUE)
  length(new_lines)
}

id_list <- function(ids, limit = MAX_IDS_LOGGED) {
  ids <- sort(ids)
  shown <- paste(utils::head(ids, limit), collapse = ", ")
  if (length(ids) > limit) paste0(shown, ", ... (+", length(ids) - limit, " more)") else shown
}

km_decisions <- function(cohort, analysis, figure) {
  # figure: list(path=, engine=) or NULL when no figure was drawn.
  prefix <- sprintf("04-%s-km-", cohort)
  summary_tbl <- analysis$summary
  present <- analysis$present
  entries <- list()
  add <- function(topic, text) entries[[length(entries) + 1L]] <<- list(key = paste0(prefix, topic), text = paste0(cohort, ": ", text))

  add("rules", paste0(
    "KM overall survival by clinical tier: survfit(Surv(os_months, os_event) ~ tier_group) with a global log-rank ",
    "test (survdiff) and, with 3 strata, BH-adjusted pairwise tests; kept os_qc OK and ZERO_MONTHS (os_months = 0 is ",
    "kept, Q8) and excluded MISSING_STATUS, MISSING_MONTHS, NEGATIVE_MONTHS and unrecognised os_qc; highest_tier I -> ",
    "Tier I, II -> Tier II, III or NONE -> Tier III/None; empty strata are dropped from the model; no minimum stratum ",
    "size is enforced (strata with n < ", SMALL_STRATUM_N, " are flagged); the time origin of OS_MONTHS is dataset-defined ",
    "and not verified here."
  ))

  excl <- analysis$exclusions
  excl_text <- "none"
  if (nrow(excl)) {
    by_qc <- split(excl$patient_id, excl$os_qc)
    excl_text <- paste(vapply(sort(names(by_qc)), function(q) sprintf("%s=%d (%s)", q, length(by_qc[[q]]), id_list(by_qc[[q]])),
                              character(1)), collapse = "; ")
  }
  strata_text <- paste(vapply(seq_len(nrow(summary_tbl)), function(i) {
    r <- summary_tbl[i, ]
    if (r$n == 0L) sprintf("%s n=0 (empty, dropped)", r$group) else sprintf("%s n=%d (events=%d, censored=%d)", r$group, r$n, r$n_events, r$n_censored)
  }, character(1)), collapse = "; ")
  add("population", sprintf(
    "KM population: %d of %d patient(s) analysed (os_qc OK=%d, ZERO_MONTHS=%d kept); excluded %d: %s; strata: %s.",
    analysis$n_analyzed, analysis$n_total, analysis$n_analyzed - analysis$n_zero_months, analysis$n_zero_months,
    nrow(excl), excl_text, strata_text
  ))

  small <- summary_tbl$group[summary_tbl$n > 0L & summary_tbl$n < SMALL_STRATUM_N]
  if (length(small)) {
    add("small-strata", sprintf("stratum(s) with fewer than %d patients: %s; log-rank results are unreliable.",
                                SMALL_STRATUM_N, paste(small, collapse = ", ")))
  }

  if (length(present)) {
    medians <- paste(vapply(present, function(s) {
      r <- summary_tbl[summary_tbl$group == s, ]
      sprintf("%s %s (95%% CI %s-%s)", s, fmt_months(r$median_os), fmt_months(r$median_lcl), fmt_months(r$median_ucl))
    }, character(1)), collapse = "; ")
    add("medians", sprintf("median OS in months (NR = not reached): %s.", medians))
  } else {
    add("medians", "no analysable patients: no model was fitted and no figure was drawn.")
  }

  lr <- analysis$logrank
  global <- lr[lr$comparison == "global", ]
  if (is.na(global$p_value)) {
    lr_text <- sprintf("global log-rank test not computed (%s).", sub("^NOT_COMPUTED: ", "", global$note))
  } else {
    lr_text <- sprintf("global log-rank test chisq=%s, df=%d, p=%s", num_str(round(global$chisq, 4)), as.integer(global$df),
                       fmt_p(global$p_value))
    pairs <- lr[lr$comparison != "global", ]
    if (nrow(pairs)) {
      lr_text <- paste0(lr_text, "; pairwise (BH-adjusted p): ", paste(sprintf("%s p=%s", pairs$comparison, fmt_p(pairs$p_adj_BH)),
                                                                        collapse = "; "))
    }
    lr_text <- paste0(lr_text, ".")
  }
  add("logrank", lr_text)

  if (!is.null(figure)) {
    add("figure", sprintf("figure %s written at %d dpi (%g x %g in) with the %s engine.", figure$path, FIG_DPI,
                          FIG_WIDTH_IN, FIG_HEIGHT_IN, figure$engine))
  }
  entries
}

# --------------------------------------------------------------------------- #
# Orchestration
# --------------------------------------------------------------------------- #
run_km <- function(cohort, tables_dir, figures_dir, decisions = "DECISIONS.md", no_decisions = FALSE,
                   engine = "auto", display_figures_dir = figures_dir) {
  patients <- read_patient_tiers(file.path(tables_dir, paste0(cohort, "_patient_tiers.tsv")))
  analysis <- analyze_km(patients)

  summary_path <- file.path(tables_dir, paste0(cohort, "_km_summary.tsv"))
  logrank_path <- file.path(tables_dir, paste0(cohort, "_km_logrank.tsv"))
  exclusions_path <- file.path(tables_dir, paste0(cohort, "_km_exclusions.tsv"))
  write_tsv(analysis$summary[, SUMMARY_COLUMNS], summary_path)
  write_tsv(analysis$logrank[, LOGRANK_COLUMNS], logrank_path)
  write_tsv(analysis$exclusions[, EXCLUSION_COLUMNS], exclusions_path)
  cat(sprintf("wrote %s\n", summary_path), sprintf("wrote %s\n", logrank_path),
      sprintf("wrote %s (%d excluded)\n", exclusions_path, nrow(analysis$exclusions)), sep = "")

  figure <- NULL
  if (length(analysis$present)) {
    png_path <- file.path(figures_dir, paste0(cohort, "_km_os.png"))
    pdf_path <- file.path(figures_dir, paste0(cohort, "_km_os.pdf"))
    built <- build_km_drawer(analysis, cohort, engine)
    save_km_figure(built$draw, png_path, pdf_path)
    figure <- list(path = file.path(display_figures_dir, paste0(cohort, "_km_os.png")), engine = built$engine)
    cat(sprintf("wrote %s (%s engine)\n", png_path, built$engine))
  } else {
    cat("no analysable patients: figure not drawn\n")
  }

  s <- analysis$summary
  for (i in seq_len(nrow(s))) {
    cat(sprintf("  %-14s n=%d events=%d median=%s\n", s$group[i], s$n[i], s$n_events[i], fmt_months(s$median_os[i])))
  }
  cat(sprintf("  analysed %d of %d patients; log-rank: %s\n", analysis$n_analyzed, analysis$n_total,
              ifelse(is.na(logrank_label(analysis$logrank)), "not computed", logrank_label(analysis$logrank))))

  if (!no_decisions) {
    appended <- append_decisions(decisions, km_decisions(cohort, analysis, figure))
    cat(sprintf("DECISIONS.md: %d new entr%s\n", appended, if (appended == 1L) "y" else "ies"))
  }
  invisible(analysis)
}

main <- function(argv = commandArgs(trailingOnly = TRUE), engine = "auto") {
  args <- tryCatch(parse_args(argv), error = function(e) {
    message("ERROR: ", conditionMessage(e))
    message(usage_text())
    NULL
  })
  if (is.null(args)) return(2L)
  if (isTRUE(args$help)) {
    cat(usage_text())
    return(0L)
  }
  tryCatch({
    run_km(args$cohort, resolve_path(args$tables_dir), resolve_path(args$figures_dir), resolve_path(args$decisions),
           args$no_decisions, engine, display_figures_dir = args$figures_dir)
    0L
  }, error = function(e) {
    message("ERROR: ", conditionMessage(e))
    1L
  })
}

if (sys.nframe() == 0L) quit(status = main(), save = "no")
