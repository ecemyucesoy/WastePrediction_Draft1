# =============================================================================
# check_setup.R  -  run this first. Compiles the Stan model, scores the starting prompt ONCE
# (calib_01: elicitation, Stan fit, bridge sampling), checks that the per-district bridge-sampling
# total matches the whole-model bridge sampling, and projects the cost and time of a full run.
# run_optimization.R reuses calib_01.
# =============================================================================
source("config.R"); source("functions.R"); source("scoring.R"); source("llm.R")

ctx <- setup_context()
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
message(sprintf("%d districts, %d training transitions (%s, rounds 1-%d)", length(ctx$districts),
                sum(vapply(ctx$transitions, nrow, 1L)), DATA_FILE, N_TRAIN))
t0 <- Sys.time()
get_stan_model()
message(sprintf("Stan model compiled/loaded: %s (%.1f min)", STAN_FILE, as.numeric(difftime(Sys.time(), t0, units = "mins"))))

ev <- evaluate_prompt(read_text(PROMPT_FILE), "calib_01", ctx)
fs <- ev$fit_summary
message(sprintf("Elicitation: $%.2f, %.1f min.", fs$elicit_cost_usd, fs$elicit_minutes))
message(sprintf("Stan: %.1f min; max Rhat %.3f; min bulk ESS %.0f; %d divergences; %d max-treedepth hits.",
                fs$stan_minutes, fs$max_rhat, fs$min_bulk_ess, fs$divergences, fs$max_treedepth_hits))
message(sprintf("Bridge sampling: %.1f min; largest percentage error over districts %.2f%%.", fs$bridge_minutes, fs$bridge_max_pct_error))
chk <- read.csv(file.path(OUT_DIR, "bridge_check.csv"))
message(sprintf("Bridge check: per-district total %.1f, whole-model %.1f, difference %.2f nats%s.",
                chk$per_district_total, chk$whole_model, chk$difference,
                if (abs(chk$difference) > 2) "  <-- WARNING: more than 2 nats" else " (ok)"))
message(sprintf("Misfit of the starting prompt: %.1f nats; %d words.", ev$misfit, ev$n_words))

# Projection: calibration N_CALIB, then up to T_MAX revisions, then N_FINAL_REPS final evaluations.
n_evals <- N_CALIB + T_MAX + N_FINAL_REPS
min_one <- fs$elicit_minutes + fs$stan_minutes + fs$bridge_minutes
message(sprintf("Full run: up to %d evaluations (%d calibration + %d search + %d final), about %.0f min in total plus the reviser.",
                n_evals, N_CALIB, T_MAX, N_FINAL_REPS, n_evals * min_one))
if (MODE == "real") {
  rev_cost <- 0.1 * fs$elicit_cost_usd   # rough guess: the reviser call is much smaller than an elicitation
  message(sprintf("Projected cost: about $%.2f for %d elicitations (+ about $%.2f of reviser calls); budget $%.2f per run.",
                  n_evals * fs$elicit_cost_usd, n_evals, T_MAX * rev_cost, BUDGET_USD))
  message(sprintf("Spent so far in this run: $%.2f.", spent_usd()))
}
