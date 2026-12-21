# =============================================================================
# explore_v3_iter009.R  -  EXPLORATORY check after the second (OPRO-style) search.
# Re-runs setting B's best revision (runs/pilot_v3/evals/iter_009, misfit 3131.3)
# five more times and compares the five fresh runs with the starting prompt's
# five calibration runs. It does NOT change final_choice.json or history.csv.
# Cost about $2.00, time about 1.5 hours.
# Outputs: runs/pilot_v3/evals/explore_iter009_rep01..05/ and
#          runs/pilot_v3/explore_iter009.csv
# =============================================================================
source("config.R"); source("functions.R"); source("scoring.R"); source("llm.R")
stopifnot(STAGE == "pilot", MODE == "real", grepl("pilot_v3", OUT_DIR))

N_REPS <- 5
ctx <- setup_context()
get_stan_model()
template9 <- read_text(file.path(OUT_DIR, "evals", "iter_009", "prompt_with_markers.md"))
reps <- lapply(seq_len(N_REPS), function(r) evaluate_prompt(template9, sprintf("explore_iter009_rep%02d", r), ctx))

median_gamma <- function(label) {
  pr <- jsonlite::fromJSON(file.path(OUT_DIR, "evals", label, "priors.json"), simplifyVector = FALSE)
  median(vapply(pr, function(x) x$gamma[[1]] / (x$gamma[[1]] + x$gamma[[2]]), 0))
}
fit_info <- function(label) read.csv(file.path(OUT_DIR, "evals", label, "fit_summary.csv"))
misfit_of <- function(label) readRDS(file.path(OUT_DIR, "evals", label, "result.rds"))$misfit

labs <- c(sprintf("calib_%02d", 1:5), "iter_009", sprintf("explore_iter009_rep%02d", seq_len(N_REPS)))
out <- data.frame(label = labs,
                  prompt = c(rep("starting", 5), rep("setting B revision 9", 1 + N_REPS)),
                  run = c(rep("calibration", 5), "search", rep("fresh", N_REPS)),
                  misfit = vapply(labs, misfit_of, 0),
                  median_gamma_prior = vapply(labs, median_gamma, 0),
                  divergences = vapply(labs, function(l) fit_info(l)$divergences, 0), row.names = NULL)
write.csv(out, file.path(OUT_DIR, "explore_iter009.csv"), row.names = FALSE)
print(out, digits = 6)

x0 <- out$misfit[out$prompt == "starting"]
fr <- out$misfit[out$run == "fresh"]
sigma <- sd(x0)
delta <- 2 * sigma * sqrt(1 / length(fr) + 1 / length(x0))
message(sprintf("Starting prompt: mean %.1f, median %.1f (5 runs).", mean(x0), median(x0)))
message(sprintf("Revision 9 fresh runs: mean %.1f, median %.1f (%d runs).", mean(fr), median(fr), length(fr)))
message(sprintf("Difference in means %.1f nats; tolerance 2*sigma*sqrt(1/%d+1/5) = %.1f (sigma = %.1f).",
                mean(x0) - mean(fr), length(fr), delta, sigma))
message(sprintf("Rank test (one-sided, revision lower): p = %.3f",
                wilcox.test(fr, x0, alternative = "less", exact = TRUE)$p.value))
message("Exploratory only: final_choice.json is not changed.")
