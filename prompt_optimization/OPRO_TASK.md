# Task for Claude Code: OPRO-style history for the reviser, and a second pilot search

Work only inside `prompt_optimization/`. Make NO LLM calls and do NOT run the search or any Stan fit:
I will run everything myself in RStudio. Commit nothing. Do not change `runs/pilot_v2/` (read only).

## Why

In the first pilot search (`runs/pilot_v2/`) the reviser saw only one-line summaries of earlier attempts, never
their text, so it could not build on its best attempts. OPRO (Yang et al., 2024) shows the optimizer its earlier
solutions in full, with their scores. The second search does the same.

## Changes

1. `prompts/reviser_instructions.md` is ALREADY updated: it has a new placeholder `{{TOP_ATTEMPTS}}`
   before the history section. Do not edit the file otherwise.
2. In `revise_prompt()` (llm.R), fill `{{TOP_ATTEMPTS}}` with the `N_TOP_ATTEMPTS` best attempts so far
   (new config setting, default 3), sorted from worst to best (best last, as in OPRO). Candidates are the
   starting prompt (scored by the mean misfit of its calibration runs) and every evaluated revision (its
   mean misfit over its runs). For each attempt show: a label, its misfit (and number of runs), its word
   count, and the FULL text of all its editable blocks, each block under its block name.
   If fewer attempts exist, show those available. Keep `{{HISTORY}}` (summaries of the last N_HISTORY
   attempts) as it is.
3. Everything else in the search stays as it is: the incumbent is still the last ACCEPTED prompt, the
   acceptance rule, the final check, the guards on edits, the diagnostics.
4. config.R:
   - `N_TOP_ATTEMPTS <- 3`
   - `PATIENCE <- 10`, `T_MAX <- 10` (all 10 revisions are tried unless the budget stops the run)
   - Do NOT change any Stan settings (no adapt_delta or other control changes): keep them exactly as in the first search.
   - `OUT_DIR <- file.path("runs", paste0(STAGE, "_v3", suffix))`
5. Reuse the five elicitations of the starting prompt, so they are not paid for again: add a step at the
   start of run_optimization.R that, if `runs/pilot_v3/evals/calib_0k/` does not exist, copies from
   `runs/pilot_v2/evals/calib_0k/` ONLY `elicited.rds`, `priors.json`, `raw_response.txt`, `sources.txt`
   and the two prompt files (not `result.rds`), for k = 1..5. `evaluate_prompt()` then re-scores them with
   the same Stan settings without calling the LLM (it already skips the call when `elicited.rds` exists).
   Copy their elicitation cost into the new run's ledger as rows with purpose `calib_0k (reused)` and
   cost 0, so the budget only counts new spending.
6. Write the reviser prompt of each iteration to `reviser/<label>/reviser_prompt.md` as now, so I can check
   what it saw.

## Checks (no LLM calls, no Stan)

- `Rscript -e "invisible(lapply(c('config.R','functions.R','scoring.R','llm.R','run_optimization.R'), parse))"`
- Build the filled reviser prompt for one iteration from the EXISTING `runs/pilot_v2/` results
  (calibration runs + iter_001..010, without calling the LLM) and save it as `opro_preview_reviser_prompt.md`
  so I can read what the reviser would see. Show me its top-attempts section.
- Run the dry-run mode only if it uses mock replies and short chains and finishes in a few minutes;
  otherwise skip it and tell me.
- List every file you changed or created, and the exact commands I should run.
