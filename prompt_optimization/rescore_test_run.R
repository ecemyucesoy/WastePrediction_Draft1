# =============================================================================
# rescore_test_run.R  -  district-level out-of-sample results of the OLD test run, with no LLM calls.
# Data: data/sam_counts_old_counts.csv; priors: runs/pilot_old_counts/evals/*/priors.json;
# train rounds 1-6, test round 7; same code as report.R. Writes to runs/pilot_old_counts/rescored/.
#   starting prompt = calib_01..03 + final_cand001_rep01
#   revised prompt  = iter_001 + final_cand002_rep01
# =============================================================================
source("config.R"); source("functions.R"); source("scoring.R"); source("llm.R"); source("oos.R")

old <- file.path("runs", "pilot_old_counts")
old_data <- "data/sam_counts_old_counts.csv"
districts <- sort(unique(load_data(old_data, max_period = 6)$district))
ev <- function(x) file.path(old, "evals", x)

models <- list(flat_prior = flat_prior_sets(districts),
               starting_prompt = load_prior_sets(ev(c("calib_01", "calib_02", "calib_03", "final_cand001_rep01")), districts),
               revised_prompt  = load_prior_sets(ev(c("iter_001", "final_cand002_rep01")), districts))
out <- run_oos(old_data, n_train = 6, n_test = 1, models, out_dir = file.path(old, "rescored"))
print(as.data.frame(out$table), digits = 4)
