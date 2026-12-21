# =============================================================================
# explore_iter010.R  -  EXPLORATORY check, run after the pilot search.
# Re-runs revision 10 (iter_010) three more times and compares it with the
# starting prompt. It does NOT change the selection in final_choice.json and
# does not touch history.csv. Cost about $1.20, time about 45 minutes.
# Outputs: runs/pilot_v2/evals/explore_iter010_rep01..03/ and
#          runs/pilot_v2/explore_iter010.csv
# =============================================================================
source("config.R"); source("functions.R"); source("scoring.R"); source("llm.R")
stopifnot(STAGE == "pilot", MODE == "real")

ctx <- setup_context()
get_stan_model()
template10 <- read_text(file.path(OUT_DIR, "evals", "iter_010", "prompt_with_markers.md"))

reps <- lapply(1:3, function(r) evaluate_prompt(template10, sprintf("explore_iter010_rep%02d", r), ctx))

median_gamma <- function(label) {
  pr <- jsonlite::fromJSON(file.path(OUT_DIR, "evals", label, "priors.json"), simplifyVector = FALSE)
  median(vapply(pr, function(x) x$gamma[[1]] / (x$gamma[[1]] + x$gamma[[2]]), 0))
}
misfit_of <- function(label) readRDS(file.path(OUT_DIR, "evals", label, "result.rds"))$misfit

labs <- c(sprintf("calib_%02d", 1:5), "iter_010", sprintf("explore_iter010_rep%02d", 1:3))
out <- data.frame(label = labs,
                  prompt = c(rep("starting", 5), rep("revision 10", 4)),
                  run = c(rep("calibration", 5), "search", rep("fresh", 3)),
                  misfit = vapply(labs, misfit_of, 0),
                  median_gamma_prior = vapply(labs, median_gamma, 0), row.names = NULL)
write.csv(out, file.path(OUT_DIR, "explore_iter010.csv"), row.names = FALSE)
print(out, digits = 6)

x0 <- out$misfit[out$prompt == "starting"]
fr <- out$misfit[out$run == "fresh"]
sigma <- sd(x0)
delta <- 2 * sigma * sqrt(1 / length(fr) + 1 / length(x0))
message(sprintf("Starting prompt: mean %.1f (5 runs). Revision 10 fresh runs: mean %.1f (3 runs).", mean(x0), mean(fr)))
message(sprintf("Difference %.1f nats; tolerance 2*sigma*sqrt(1/3+1/5) = %.1f (sigma = %.1f).",
                mean(x0) - mean(fr), delta, sigma))
message(sprintf("Medians: starting %.1f, revision 10 fresh %.1f.", median(x0), median(fr)))
message("Exploratory only: the selection (starting prompt) stays as decided by the search.")
