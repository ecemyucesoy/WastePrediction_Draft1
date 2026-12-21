# Task for Claude Code: final evaluation of the pilot's selected prompt (option B)

Do this only after `run_optimization.R` and `report.R` have finished for the pilot (`runs/pilot_v2/`).
Make NO LLM calls. Do not change anything under `runs/pilot_v2/` except reading it. Commit nothing.

## What to build

A script `final_eval.R` that evaluates the prompts already elicited in the pilot on the final split:
train on rounds 1-7, test on rounds 8 and 9 (January and July 2021), using `data/sam_counts.csv`.

1. Read `runs/pilot_v2/final_choice.json` to find the selected prompt and the eval folders of
   the starting prompt (its calibration runs) and of the selected prompt (all its runs).
   If the selected prompt IS the starting prompt, the "selected" model is the starting prompt; report it once.
2. Load the elicited priors from those runs' `priors.json` files. Elicited priors do not depend on the data,
   so they are reused exactly as they are.
3. Combine each prompt's runs into one prior in exactly the way `report.R` does for the pilot
   (use the same function, so the pilot and final results are comparable).
4. Models: flat Beta(1,1) priors, starting prompt, selected prompt (if different), Naive, HistAverage.
5. For each prior model, fit the Stan model on training rounds 1-7 with the same settings and code as the
   pilot report (`oos.R` / `report.R`), then predict round 8 from observed round 7 and round 9 from
   observed round 8. Same benchmarks, same metrics, same per-district outputs and plot as the pilot report,
   Rab Dhuure excluded as before.
6. Write everything to `runs/final_eval_v2/`: `comparison_out_of_sample.csv`, `oos_by_district.csv`,
   `oos_points.csv`, `plots/relative_RMSE_by_district.png`, the pooled priors used, and a
   `fit_summary.csv` with minutes, max Rhat, min ESS and divergences for each fit.
7. Reuse the existing functions; do not copy code that can be sourced.

## Do not run it

I will run `final_eval.R` myself in RStudio. Do NOT run it, and do not fit any Stan model.

- Only check that the file parses: `Rscript -e "invisible(parse('final_eval.R'))"`.
- Read the code back and confirm that it fits on training rounds 1-7 only, and that rounds 8-9 enter only
  as test points.
- Tell me the exact command to run it (`source("final_eval.R")` from the `prompt_optimization` folder),
  roughly how long it will take, and list the files you created.
