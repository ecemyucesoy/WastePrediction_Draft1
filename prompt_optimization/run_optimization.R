# =============================================================================
# run_optimization.R  -  the search. Run check_setup.R first.
# If it stops for any reason, run it again: finished calls are not repeated.
#
# Misfit M      : -sum over the 74 districts of the log marginal likelihood (bridge sampling).
# Noise         : sigma = SD of M over N_CALIB runs of the starting prompt.
# Accept        : candidate x' (one run) replaces the incumbent x (n runs) if
#                 M(x') < mean(M(x)) - 2 * sigma * sqrt(1 + 1/n).
# Stop          : PATIENCE rejections in a row, T_MAX revisions, or budget.
# Final choice  : x0 (starting prompt) against x_hat (last accepted prompt, re-run N_FINAL_REPS times).
# =============================================================================
source("config.R"); source("functions.R"); source("scoring.R"); source("llm.R")

ctx <- setup_context()
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
template0 <- read_text(PROMPT_FILE)
allowed_numbers <- unique(numbers_in(paste(unlist(get_blocks(template0)), collapse = "\n")))
get_stan_model()

history <- NULL
sigma <- NA_real_
add_history <- function(ev, stage, candidate, accepted, change_summary, breadth = NA_real_) {
  fs <- ev$fit_summary
  row <- data.frame(label = ev$label, stage = stage, candidate = candidate, accepted = accepted,
                    misfit = ev$misfit, n_words = ev$n_words, sigma = sigma, breadth = breadth,
                    bridge_max_pct_error = fs$bridge_max_pct_error, max_rhat = fs$max_rhat,
                    divergences = fs$divergences, minutes = fs$stan_minutes + fs$bridge_minutes + fs$elicit_minutes,
                    change_summary = change_summary)
  history <<- rbind(history, row)
  write.csv(history, file.path(OUT_DIR, "history.csv"), row.names = FALSE)
}
mean_misfit <- function(cand) mean(vapply(cand$evals, `[[`, 0, "misfit"))

# ---- 0b. Reuse the elicitations of the starting prompt from the first search ------------------
# Only the elicitation is copied (not result.rds): evaluate_prompt() re-scores it with the current
# Stan settings and makes no LLM call. Their cost is booked as 0, so the budget counts new spending only.
REUSE_FROM <- file.path("runs", paste0(STAGE, "_v2", suffix))
if (!dir.exists(file.path(OUT_DIR, "evals", "calib_01")) && dir.exists(file.path(REUSE_FROM, "evals", "calib_01"))) {
  keep <- c("elicited.rds", "priors.json", "raw_response.txt", "sources.txt", "prompt_with_markers.md", "prompt_sent.md")
  old_ledger <- file.path(REUSE_FROM, "costs.csv")
  old_costs <- if (file.exists(old_ledger)) read.csv(old_ledger, stringsAsFactors = FALSE) else NULL
  for (r in seq_len(N_CALIB)) {
    lab <- sprintf("calib_%02d", r)
    from <- file.path(REUSE_FROM, "evals", lab); to <- file.path(OUT_DIR, "evals", lab)
    dir.create(to, recursive = TRUE, showWarnings = FALSE)
    for (f in keep) if (file.exists(file.path(from, f))) file.copy(file.path(from, f), file.path(to, f), overwrite = FALSE)
    if (!is.null(old_costs)) {
      row <- old_costs[old_costs$purpose == lab, , drop = FALSE]
      if (nrow(row)) { row$purpose <- paste0(lab, " (reused)"); row$cost_usd <- 0; append_row(row, ledger_file()) }
    }
  }
  message("Reused the ", N_CALIB, " elicitations of the starting prompt from ", REUSE_FROM, " (cost booked as 0).")
}

# ---- 1. Noise: the starting prompt, repeated -----------------------------------
calib <- lapply(seq_len(N_CALIB), function(r) evaluate_prompt(template0, sprintf("calib_%02d", r), ctx))
sigma <- sd(vapply(calib, `[[`, 0, "misfit"))
for (ev in calib) add_history(ev, "calibration", 1, TRUE, "starting prompt")
message(sprintf("Noise between %d repeats of the starting prompt: sigma = %.1f nats", N_CALIB, sigma))

# The reviser starts from the calibration run whose misfit is closest to the mean.
m_calib <- vapply(calib, `[[`, 0, "misfit")
typical <- calib[[which.min(abs(m_calib - mean(m_calib)))]]
candidates <- list(list(id = 1, template = template0, evals = calib, accepted = TRUE, label = "starting"))
incumbent <- 1; inc_eval <- typical; no_improve <- 0

# ---- 2. Search ------------------------------------------------------------------
# Before each revision: the budget left must cover the revision (reviser call + one elicitation)
# and the N_FINAL_REPS final evaluations, using the mean cost so far.
can_afford_another <- function() {
  if (MODE == "dry_run") return(TRUE)
  costs <- read.csv(ledger_file())
  paid <- grepl("^(calib|iter|final)", costs$purpose) & !grepl("(reused)", costs$purpose, fixed = TRUE)
  one <- mean(costs$cost_usd[paid])   # reused (free) rows must not lower the cost estimate
  if (!is.finite(one)) {              # nothing paid yet (only reused rows): use the original cost of those elicitations
    old <- file.path(REUSE_FROM, "costs.csv")
    oc <- if (file.exists(old)) read.csv(old)$cost_usd[grepl("^calib", read.csv(old)$purpose)] else numeric(0)
    one <- if (length(oc)) mean(oc) else 0
  }
  rev <- costs$cost_usd[grepl("^reviser", costs$purpose)]
  rev <- if (length(rev)) mean(rev) else 0
  spent_usd() + rev + one * (1 + N_FINAL_REPS) <= BUDGET_USD
}

breadth_of <- function(cand_ev, inc_runs) {
  base <- rowMeans(sapply(inc_runs, function(e) setNames(e$per_district$logml_d, e$per_district$district)))
  delta <- setNames(cand_ev$per_district$logml_d, cand_ev$per_district$district)[names(base)] - base
  if (sum(delta) > 0) sum(head(sort(delta, decreasing = TRUE), 5)) / sum(delta) else NA_real_
}

stop_reason <- sprintf("reached T_MAX = %d", T_MAX)
for (it in seq_len(T_MAX)) {
  label <- sprintf("iter_%03d", it)
  done <- file.exists(file.path(OUT_DIR, "evals", label, "result.rds"))
  if (!done && !can_afford_another()) { stop_reason <- "budget"; break }
  inc <- candidates[[incumbent]]
  rev <- revise_prompt(inc$template, inc_eval, inc$evals, history, ctx, label, allowed_numbers, sigma, candidates)
  if (is.null(rev)) {
    no_improve <- no_improve + 1
  } else {
    ev <- evaluate_prompt(rev$template, label, ctx)
    n <- length(inc$evals)
    needed <- mean_misfit(inc) - 2 * sigma * sqrt(1 + 1 / n)
    accepted <- ev$misfit < needed
    id <- length(candidates) + 1
    breadth <- if (accepted) breadth_of(ev, inc$evals) else NA_real_
    candidates[[id]] <- list(id = id, template = rev$template, evals = list(ev), accepted = accepted, label = label)
    add_history(ev, "search", id, accepted, rev$change_summary, breadth)
    message(sprintf("    %s (needed < %.1f)", if (accepted) "ACCEPTED" else "rejected", needed))
    if (accepted) { incumbent <- id; inc_eval <- ev; no_improve <- 0 } else no_improve <- no_improve + 1
  }
  if (no_improve >= PATIENCE) { stop_reason <- sprintf("%d revisions without improvement", PATIENCE); break }
}
message("Search stopped: ", stop_reason)

# ---- 3. Final choice (design step 8) -----------------------------------------------
# x0 = the starting prompt with its N_CALIB runs; x_hat = the last accepted prompt.
x0 <- candidates[[1]]
x_hat <- if (incumbent == 1) NULL else candidates[[incumbent]]
if (is.null(x_hat)) {
  selected <- x0; decision <- "nothing accepted: starting prompt"
  mean_hat <- NA_real_; delta <- NA_real_; fresh <- list()
} else {
  # Fresh runs only, for the mean of x_hat (the search run is selected-for and is not used).
  fresh <- lapply(seq_len(N_FINAL_REPS), function(r) evaluate_prompt(x_hat$template, sprintf("final_rep%02d", r), ctx))
  for (ev in fresh) add_history(ev, "final", x_hat$id, TRUE, "final re-scoring")
  mean_hat <- mean(vapply(fresh, `[[`, 0, "misfit"))
  delta <- 2 * sigma * sqrt(1 / N_FINAL_REPS + 1 / N_CALIB)
  mean0 <- mean_misfit(x0)
  if (mean_hat < mean0 - delta) {
    selected <- x_hat; decision <- "x_hat clearly better than x0"
  } else if (abs(mean_hat - mean0) <= delta) {
    selected <- if (x_hat$evals[[1]]$n_words < x0$evals[[1]]$n_words) x_hat else x0
    decision <- "tied within noise: the shorter prompt"
  } else {
    selected <- x0; decision <- "x0 better than x_hat"
  }
}
mean0 <- mean_misfit(x0)
w0 <- x0$evals[[1]]$n_words
w_hat <- if (is.null(x_hat)) NA_real_ else x_hat$evals[[1]]$n_words

# Complexity path: which prompt minimises mean(M) + lambda * words, for several lambdas (nats per word).
lambdas <- c(0, 0.3, 1, 3)
path <- lapply(lambdas, function(l) {
  s0 <- mean0 + l * w0
  s1 <- if (is.null(x_hat)) Inf else mean_hat + l * w_hat
  list(lambda = l, score_x0 = s0, score_x_hat = if (is.null(x_hat)) NA else s1,
       best = if (s1 < s0) "x_hat" else "x0")
})

write_text(selected$template, file.path(OUT_DIR, "final_prompt_with_markers.md"))
write_text(strip_markers(selected$template), file.path(OUT_DIR, "final_prompt.md"))
dirs_of <- function(c) vapply(c$evals, `[[`, "", "dir")
write_json(list(selected = if ((selected$id == 1)) "x0" else "x_hat", decision = decision,
                stop_reason = stop_reason, sigma = sigma, delta = delta,
                mean_x0 = mean0, mean_x_hat_fresh_runs = mean_hat,
                words_x0 = w0, words_x_hat = w_hat, words_selected = selected$evals[[1]]$n_words,
                x_hat_search_label = if (is.null(x_hat)) NA else x_hat$label,
                lambda_path = path,
                # eval dirs: all runs of each prompt (used as a mixture of priors in report.R);
                # for x_hat that is the search run plus the fresh runs
                eval_dirs_x0 = dirs_of(x0),
                eval_dirs_x_hat = if (is.null(x_hat)) list() else c(dirs_of(x_hat), vapply(fresh, `[[`, "", "dir")),
                eval_dirs_selected = if ((selected$id == 1)) dirs_of(x0) else c(dirs_of(x_hat), vapply(fresh, `[[`, "", "dir"))),
           file.path(OUT_DIR, "final_choice.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE, na = "null")
message(sprintf("Final prompt: %s (%s). Next: report.R", if ((selected$id == 1)) "the starting prompt" else "the last accepted prompt", decision))
