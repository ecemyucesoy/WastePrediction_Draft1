# Task for Claude Code: update the prompt-optimization pipeline

Work only inside `prompt_optimization/` (this folder). Do not modify the main-analysis folders
(`no_pooling_LLM_informed_priors*`, `hierarchical_*`, `archive/`) and do not touch `runs/pilot_old_counts/`
or `runs/costs.csv`. Read every file in this folder before changing anything. Commit nothing; leave the
changes for me to review. Never print or write my OPENROUTER_API_KEY.

The design is described in the Notion page "Prompt optimization - structure". The summary below is the spec.

## What stays as it is

- `prompts/elicitor_prompt.md` and `prompts/reviser_instructions.md` are ALREADY updated. Do not edit them.
  `reviser_instructions.md` now has a new placeholder `{{SIGMA}}` and no length penalty (see below).
- `FORBIDDEN_TERMS` in `config.R` is ALREADY updated (new list, including "admission(s)", "wasting", "oedema",
  "SMART survey(s)"; bare "prevalence" removed). Keep it exactly as it is.
- The elicitation code (`call_llm`, `elicit_priors`, `validate_priors`, retries, `sources.txt`, mock replies for
  `MODE = "dry_run"`), the editable-block helpers, the guards on edits (`violations()`: FORBIDDEN_TERMS,
  VALUE_WORDS, PLACE_NAMES, district names, numbers not in the starting blocks), ELICITOR_MAX_SEARCHES = 5,
  the models, STAGE logic (pilot: train 1-6, test 7; final: train 1-7, test 8-9), DATA_FILE = data/sam_counts.csv,
  METRIC_EXCLUDE = "Rab Dhuure", the likelihood code `transition_moments()` / `transition_loglik()`.

## What to remove

1. The visible/hidden district split: `SHARE_HIDDEN`, `SPLIT_SEED`, `SPLIT_FILE`, `make_split()`, every
   `visible`/`hidden` grouping. All 74 districts are used everywhere.
2. The length penalty: `PENALTY_MODEL`, `PENALTY_CHECK_MODEL`, `PY_CODE`, `load_penalty()`, reticulate/torch.
3. The importance-sampling marginal likelihood (`is_sample`, `laplace_fit`, `draw_q`, `dmvt_log`,
   `score_district`, `insample_points`, `predictive_summary`, `IS_*` and `M_DRAWS` settings). Move them
   unchanged into `legacy_importance_sampling.R` (not sourced by anything) so they are kept for reference.
4. `N_FINAL_TOP` and the old "final choice on hidden districts" block.

## Settings (config.R)

- `N_CALIB <- 5`, `N_FINAL_REPS <- 3`, `PATIENCE <- 3`, `T_MAX <- 10`.
- `BUDGET_USD <- 9` and it is PER RUN: the spending ledger moves to `file.path(OUT_DIR, "costs.csv")`
  (`ledger_file()`), so earlier runs do not count. Also append every call to the global `runs/costs_all.csv`
  for my records (never read for the budget).
- `OUT_DIR <- file.path("runs", paste0(STAGE, "_v2", suffix))` so nothing old is overwritten.
- Stan settings identical to the main analysis: `MCMC <- list(chains = 4, warmup = 5000, iter = 10000, cores = 4)`,
  plus `STAN_SEED`. In dry_run use `chains = 2, warmup = 500, iter = 1000` to keep the test fast.
- Keep `P0_MEANLOG <- log(1000)`, `P0_SDLOG <- 2.5`; pass them to Stan as data.

## New Stan file: `stan/no_pooling_bridge.stan`

Start from `../no_pooling_LLM_informed_priors_popadj/no_pooling_LLM_informed_priors_monthly.stan` (same
parameters, same bounds, same mean and variance formulas) with these changes:

- Data are the transitions made by `make_transitions()` (one row per observation whose previous round is
  observed, plus each district's first observation, which starts from the latent P0): `N`, `D`,
  `district_id[N]`, `y[N]`, `y_prev[N]` (0 where `from_P0`), `from_P0[N]` (0/1), `pop[D]`,
  `P0_meanlog`, `P0_sdlog`.
- Priors: one Beta per district and parameter, as in the main model: data vectors
  `a_p, b_p, a_gamma, b_gamma, a_omega, b_omega` (length D);
  `target += beta_lpdf(p[d] | a_p[d], b_p[d])` and likewise for gamma and omega.
  P0: `target += lognormal_lpdf(P0[d] | P0_meanlog, P0_sdlog)`.
- Likelihood: `target += normal_lpdf(y[n] | mu, sd)` with `P_prev = from_P0[n] ? P0[d] : y_prev[n]`.
- Every term must use `target +=` with `_lpdf` (never `~`), because bridge sampling needs all normalizing constants.
- No generated quantities (predictions are made in R from the draws).

## Scoring one evaluation (replaces `score_all`)

1. Fit the Stan model with rstan on the training transitions and the elicited priors.
   Record per fit: minutes, max Rhat, min bulk ESS, number of divergences, max-treedepth hits.
   Warn (do not stop) if max Rhat > 1.01 or divergences > 0.
2. Log marginal likelihood per district by bridge sampling, using the `bridgesampling` matrix interface:
   for district d, `samples` = matrix of the posterior draws of p[d], gamma[d], omega[d], P0[d]
   (all chains, columns named), `log_posterior` = an R function returning the log prior (same
   Beta priors + lognormal P0, all with constants) plus the log likelihood of that district's transitions
   (use `transition_loglik()`), `lb = c(0, 0, 0, 0)`, `ub = c(1, 1, 1, Inf)`, `silent = TRUE`.
   Store `logml_d` and the bridge-sampling percentage error from `error_measures()`.
3. Misfit `M = -sum(logml_d)`. Also store per district: prior mean of each parameter (a/(a+b)), posterior mean of each parameter, `logml_d`, the elicitor's reasoning.
4. Once per run (on `calib_01`): also run `bridge_sampler()` on the whole stanfit and save both totals in
   `OUT_DIR/bridge_check.csv`. Print a warning if they differ by more than 2 nats.
5. Save per evaluation in `evals/<label>/`: `priors.json`, `per_district.csv`, `fit_summary.csv`
   (the diagnostics in step 1), `result.rds`, plus the existing prompt and raw-response files. A finished
   evaluation (result.rds exists) is never redone, as now.
6. Prompt length = number of words of the prompt text with the markers stripped
   (`length(strsplit(trimws(text), "\\s+")[[1]])`). Store it as `n_words`.

## Search (run_optimization.R)

1. Calibration: evaluate the starting prompt `N_CALIB` times. `sigma` = SD of M across these runs.
   The reviser starts from the calibration run whose M is closest to their mean.
2. Each iteration: the reviser gets the current prompt and fills these placeholders:
   - `{{SIGMA}}`: e.g. "97 nats"
   - `{{CURRENT_SCORE}}`: "mean misfit X nats over n runs; Y words"
   - `{{HISTORY}}`: last `N_HISTORY` search steps: label, misfit, words, ACCEPTED/rejected, change summary
   - `{{DIAGNOSTICS}}`: across all districts, the median prior and posterior mean of each parameter and in how
     many districts the posterior mean is above the prior mean; then the `N_WORST` districts with the lowest
     `logml_d`, BY NAME, each with logml_d, prior -> posterior mean of p, gamma, omega and the elicitor's
     reasoning (first 400 characters)
   - `{{BLOCK_NAMES}}`, `{{FORBIDDEN_TERMS}}`, `{{PROMPT_WITH_MARKERS}}` as now.
   No length limit on the revision.
3. Acceptance: candidate x' (evaluated once) replaces the incumbent x (evaluated n times) if
   `M(x') < mean(M(x)) - 2 * sigma * sqrt(1 + 1/n)`.
4. Breadth of each ACCEPTED edit: `delta_d = logml_d(candidate) - mean over incumbent runs of logml_d`;
   if `sum(delta_d) > 0`, breadth = sum of the 5 largest delta_d / sum(delta_d). Store in history.
5. Stop at PATIENCE rejections in a row, T_MAX revisions, or budget. Before each revision, check that the
   remaining budget covers it plus the `N_FINAL_REPS` final evaluations (use the mean cost of the
   elicitations so far).
6. history.csv columns: label, stage, candidate, accepted, misfit, n_words, sigma, breadth,
   bridge max % error, max Rhat, divergences, minutes, change_summary.

## Final choice (step 8 of the design)

- x0 = starting prompt (its N_CALIB runs). x_hat = the last accepted prompt. If nothing was accepted, select x0.
- Otherwise evaluate x_hat `N_FINAL_REPS` more times (labels `final_rep01`...). Use ONLY these fresh runs for
  its mean. `delta = 2 * sigma * sqrt(1/N_FINAL_REPS + 1/N_CALIB)`.
  - mean(x_hat) < mean(x0) - delta  -> select x_hat
  - |mean(x_hat) - mean(x0)| <= delta -> tied, select the one with fewer words
  - otherwise -> select x0
- Complexity path: for lambda in c(0, 0.3, 1, 3) (nats per word), which of x0 and x_hat minimizes
  mean(M) + lambda * n_words.
- Write `final_choice.json` (selected prompt, both means, delta, sigma, words, stop reason, lambda path,
  eval dirs of both prompts) and `final_prompt.md`, `final_prompt_with_markers.md`.

## Out-of-sample evaluation (report.R)

Models: flat Beta(1,1) priors, starting prompt, selected prompt, and the benchmarks Naive and HistAverage.
A prompt with several runs gets ONE prior by VERTICAL POOLING, exactly as in the main analysis: copy
`pool_priors_moment_match()` (and `POSITIVITY_FLOOR`) from
`../no_pooling_LLM_informed_priors_popadj/no_pooling_LLM_informed_priors.R` (equal-weight mixture of the runs'
Betas, moment-matched to one Beta per district and parameter). Starting prompt = vertical pool of its N_CALIB
runs; selected prompt = vertical pool of all its runs. Save the pooled priors as `pooled_priors_<model>.json`.

1. For each prior model: fit the Stan model on the training rounds (pooled prior), then predict each test
   transition from the OBSERVED previous round: for each posterior draw, mu and sd from `transition_moments()`,
   one normal draw -> predictive draws. Point forecast = predictive MEDIAN (as in the main analysis).
   CRPS = `scoringRules::crps_sample(y, draws)`. Log predictive density = log of the mean over draws of
   `dnorm(y, mu, sd)`.
2. Benchmarks on the same test points, defined as in the main analysis
   (`.benchmark_rows()` in `../no_pooling_LLM_informed_priors_popadj/no_pooling_LLM_informed_priors.R`):
   Naive = previous observed value; HistAverage = mean of all earlier observed values. CRPS of a point
   forecast = absolute error.
3. Save `oos_points.csv`: model, district, period, observed, pop, pred, error, crps, log_pred.
4. Metrics, excluding METRIC_EXCLUDE, using the SAME definitions as `compute_cv_relative_scores()` in the
   main script (lines ~880-985; read it and copy the formulas, do not reinvent them): CRPS (mean), RMSE,
   MAD (median absolute error), RMSE_per1000, MAD_per1000, relative RMSE and relative MAD vs Naive and vs
   HistAverage (per-district ratio, arithmetic and geometric mean over districts), plus mean log predictive
   density. Write `comparison_out_of_sample.csv`.
5. Per district: `oos_by_district.csv` (each model's district RMSE, MAD, CRPS, relative RMSE vs Naive and
   HistAverage) and `plots/relative_RMSE_by_district.png` (dot plot, log scale, districts ordered by
   population, dashed line at 1, as in the main analysis).
6. `search_path.png`: misfit per step (filled = accepted) and words per step.

## Re-scoring the old test run (separate script `rescore_test_run.R`)

For my advisor meeting I need district-level results of the old test run, with no new LLM calls:
use `data/sam_counts_old_counts.csv`, the priors in `runs/pilot_old_counts/evals/*/priors.json`
(starting prompt = calib_01..03 + final_cand001_rep01; revised prompt = iter_001 + final_cand002_rep01),
train rounds 1-6, test round 7, and the same out-of-sample code as report.R (Stan fit + metrics + per-district
files + plot). Write outputs to `runs/pilot_old_counts/rescored/`. Do not change anything else in that folder.

## Other files

- `check_setup.R`: compile the Stan model, run ONE evaluation (`calib_01`), print elicitation cost and time,
  Stan minutes, Rhat/divergences, bridge error, the whole-model vs per-district bridge check, and the
  projected cost and time of a full run.
- `README.md`: rewrite to describe the new method and the run order. Required packages:
  rstan, bridgesampling, scoringRules, jsonlite, httr2, ggplot2 (or base plots).

## Verification before you finish

1. Run the whole pipeline in `MODE = "dry_run"` (fake LLM replies, short Stan chains) end to end:
   `check_setup.R`, `run_optimization.R`, `report.R`. Fix every error.
2. Check on one dry-run evaluation that the per-district bridge-sampling total matches the whole-model total.
3. Run `rescore_test_run.R` (it makes no LLM calls) and show me `comparison_out_of_sample.csv`.
4. Give me a short list of every file changed, created or moved, and anything you could not do.
