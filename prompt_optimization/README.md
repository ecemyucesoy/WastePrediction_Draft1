# Prompt optimisation for LLM-elicited priors

## The method

- The **elicitor** LLM searches the web (up to `ELICITOR_MAX_SEARCHES` = 5 searches per call), uses its own
  knowledge, and returns Beta priors for p, gamma, omega for all 74 districts.
- **Misfit** `M = -sum over districts of ln p(training data | priors)`. For one set of priors, the no-pooling
  model (`stan/no_pooling_bridge.stan`) is fitted with Stan on the training transitions, and each district's
  log marginal likelihood is computed by bridge sampling (`bridgesampling` matrix interface: the district's
  posterior draws of p, gamma, omega, P0, its log prior with all constants, and the log likelihood of its
  transitions). All 74 districts are used everywhere; there is no visible/hidden split and no length penalty.
- **Noise.** The starting prompt is evaluated `N_CALIB` = 5 times; `sigma` is the SD of M over these runs.
- A **reviser** LLM rewrites the marked blocks of the prompt. It is told `sigma`, the current mean misfit and
  length, the last `N_HISTORY` steps, and diagnostics with the `N_WORST` worst-fitting districts by name (the
  guards forbid the revision from naming places, using outcome terms or adding numbers). There is no length limit.
- **Acceptance.** A candidate x' (evaluated once) replaces the incumbent x (evaluated n times) if
  `M(x') < mean(M(x)) - 2 * sigma * sqrt(1 + 1/n)`. For an accepted edit, `breadth` (in `history.csv`) is the
  share of the total improvement that comes from the 5 districts that improved most.
- **Stop** after `PATIENCE` = 3 rejections in a row, `T_MAX` = 10 revisions, or when the budget
  (`BUDGET_USD` = 9 **per run**) would not cover another revision plus the `N_FINAL_REPS` final evaluations.
- **Final choice.** x0 = starting prompt (its 5 runs), x_hat = last accepted prompt. If nothing was accepted, x0
  is selected. Otherwise x_hat is evaluated `N_FINAL_REPS` = 3 more times (`final_rep01`...) and only these fresh
  runs give its mean. With `delta = 2 * sigma * sqrt(1/N_FINAL_REPS + 1/N_CALIB)`: x_hat is selected if
  `mean(x_hat) < mean(x0) - delta`; they are tied if the difference is within `delta` (the prompt with fewer words
  is selected); otherwise x0. `final_choice.json` also gives a complexity path: which prompt minimises
  `mean(M) + lambda * words` for lambda = 0, 0.3, 1, 3 nats per word.
- **Out-of-sample** (`report.R`): flat Beta(1,1) priors, the starting prompt and the selected prompt (each a
  mixture of the prior sets of its runs) are fitted on the training rounds and predict each test transition
  from the observed previous round; Naive and HistAverage are the benchmarks. Metrics use the definitions of
  `compute_cv_relative_scores()` of the main script (copied unchanged into `oos.R`).

| STAGE | Training rounds | Out-of-sample |
|---|---|---|
| `pilot` | 1-6 | 7 |
| `final` | 1-7 | 8-9 |

In `pilot`, rounds 8 and 9 are never read.

## One-time setup

1. At openrouter.ai: add credit and set a spending limit on your key.
2. In RStudio: `file.edit("~/.Renviron")`, add `OPENROUTER_API_KEY=your-key`, save, restart R. Never put the key in the code.
3. Packages: `rstan`, `bridgesampling`, `scoringRules`, `jsonlite`, `httr2`, `ggplot2` (and `dplyr`, which the
   copied metric function uses).
4. rstan needs a C++ toolchain (Rtools on Windows). Note: rstan 2.32.x hard-codes C++14 on Windows while
   StanHeaders 2.39 needs C++17, so models do not compile. `scoring.R` (`patch_rstan_cpp17()`) patches this in the
   running R session only; installing a matching rstan/StanHeaders pair removes the need for it.

## Running

Set the working directory to this folder.

1. Free test (`MODE <- "dry_run"` in `config.R`, or `Sys.setenv(PO_MODE = "dry_run")`): `source("check_setup.R")`,
   `source("run_optimization.R")`, `source("report.R")`. Fake LLM replies, short Stan chains.
2. Set `MODE <- "real"`, then `source("check_setup.R")`. It compiles the Stan model, makes one paid evaluation
   (`calib_01`), prints elicitation cost and time, Stan minutes, Rhat/divergences, the bridge-sampling error, the
   whole-model against per-district bridge check, and the projected cost and time of a full run.
3. Read `runs/pilot_v2/evals/calib_01/sources.txt` to see which pages the model cited.
4. `source("run_optimization.R")`. If it stops, run it again: finished evaluations and paid elicitations are not repeated.
5. `source("report.R")`.
6. Optional, no LLM calls: `source("rescore_test_run.R")` gives district-level out-of-sample results of the old
   test run (`runs/pilot_old_counts/`), written to `runs/pilot_old_counts/rescored/`.

Keep `config.R` unchanged within a run. For a fresh run, rename the folder in `runs/` (`OUT_DIR` is
`runs/<STAGE>_v2`, plus `_dry` in dry_run, so nothing old is overwritten).

## Results (`runs/pilot_v2/`)

| File | Content |
|---|---|
| `history.csv` | every evaluation: label, stage, candidate, accepted, misfit, n_words, sigma, breadth, bridge max % error, max Rhat, divergences, minutes, change summary |
| `bridge_check.csv` | per-district total against whole-model bridge sampling, on `calib_01` (a warning is printed if they differ by more than 2 nats) |
| `final_choice.json`, `final_prompt.md`, `final_prompt_with_markers.md` | the selected prompt, both means, delta, sigma, words, stop reason, lambda path, eval dirs |
| `comparison_out_of_sample.csv`, `oos_points.csv`, `oos_by_district.csv` | out-of-sample metrics, every test point, per-district results |
| `plots/relative_RMSE_by_district.png`, `search_path.png` | relative RMSE by district; misfit and words per step |
| `evals/<label>/` | `priors.json`, `per_district.csv`, `fit_summary.csv`, `result.rds`, prompt and raw response, `sources.txt` |
| `reviser/` | every reviser message and reply |
| `costs.csv` | the cost of every call in this run (the budget is per run) |

`runs/costs_all.csv` collects the calls of all runs for your records; it is never read for the budget.

## Files

`config.R` settings and guards; `functions.R` utilities and the transition model; `scoring.R` Stan fit and bridge
sampling; `llm.R` OpenRouter calls, elicitation, evaluation and revision; `oos.R` out-of-sample code shared by
`report.R` and `rescore_test_run.R`; `legacy_importance_sampling.R` the old importance-sampling marginal
likelihood, kept for reference and not sourced by anything.

## Limits to state when reporting

- The LLM may already know Somalia's outcomes for these years from its own training.
- The elicitor searches the live web, which holds information from the test period and may hold outcome figures.
  The prompt forbids outcomes, but that cannot be enforced; check `sources.txt` in each evaluation.
- Search results differ between calls, which adds noise to the misfit (this is what `sigma` measures).
- The misfit is a training-data fit of all 74 districts, and the reviser sees district names in the diagnostics,
  so the search can overfit these districts; the out-of-sample comparison in `report.R` is the check.
- Districts share droughts and other shocks, so districts are not independent tests.

`runs/dry_run/` holds output from an earlier version of this code; `runs/pilot_old_counts/` the old test run.
