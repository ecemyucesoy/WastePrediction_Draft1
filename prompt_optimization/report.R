# =============================================================================
# report.R  -  after run_optimization.R: out-of-sample comparison and the search path.
# Models: flat Beta(1,1) priors; starting prompt (mixture of its N_CALIB runs); selected prompt
# (mixture of all its runs); benchmarks Naive and HistAverage.
# =============================================================================
source("config.R"); source("functions.R"); source("scoring.R"); source("llm.R"); source("oos.R")

choice  <- fromJSON(file.path(OUT_DIR, "final_choice.json"))
history <- read.csv(file.path(OUT_DIR, "history.csv"))
districts <- setup_context()$districts

models <- list(flat_prior = flat_prior_sets(districts),
               starting_prompt = load_prior_sets(unlist(choice$eval_dirs_x0), districts),
               selected_prompt = load_prior_sets(unlist(choice$eval_dirs_selected), districts))
message(sprintf("Out-of-sample (rounds %d to %d):", N_TRAIN + 1, N_TRAIN + N_TEST))
out <- run_oos(DATA_FILE, N_TRAIN, N_TEST, models, OUT_DIR)
print(as.data.frame(out$table), digits = 4)

# Misfit and length by step (calibration repeats are step 0; final re-runs are left out).
h <- history[history$stage != "final", ]
h$step <- 0
h$step[h$stage == "search"] <- as.integer(sub("iter_", "", h$label[h$stage == "search"]))
png(file.path(OUT_DIR, "search_path.png"), width = 1500, height = 650, res = 150)
par(mfrow = c(1, 2), mar = c(4, 4.5, 2.5, 1))
panel <- function(y, title, ylab) {
  plot(h$step, y, pch = ifelse(h$accepted, 19, 1), xlab = "revision (0 = starting prompt)", ylab = ylab, main = title)
  acc <- aggregate(y[h$accepted], list(h$step[h$accepted]), mean)
  lines(acc[[1]], acc[[2]], type = "s")
}
panel(h$misfit, "Misfit (lower is better)", "-sum of log marginal likelihoods (nats)")
panel(h$n_words, "Prompt length", "words")
invisible(dev.off())
message("Saved comparison_out_of_sample.csv, oos_points.csv, oos_by_district.csv, plots/ and search_path.png (filled dots = accepted) in ", OUT_DIR)
message("Compare prompts/elicitor_prompt.md with ", file.path(OUT_DIR, "final_prompt.md"))
