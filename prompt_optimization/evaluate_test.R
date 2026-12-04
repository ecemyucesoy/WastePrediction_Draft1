# =============================================================================
# evaluate_test.R  -  run ONCE, after run_optimization.R has finished.
# Scores the final prompt (and, for comparison, the starting prompt) on the
# held-out periods N_TRAIN+1, N_TRAIN+2 exactly like the LLO-2 CV in
# no_pooling_LLM_informed_priors.R: the parameters come from the posterior
# given P_1..P_7 only; P_8 is predicted from the observed P_7 and P_9 from the
# observed P_8 (the posterior is not updated with P_8).
# The prior of a prompt is the equal mixture of all its elicitation runs.
# Posteriors use the same importance-sampling draws as training (functions.R).
# This is a check; for the numbers you report you can also refit your own
# MCMC model with the final priors and compare.
# =============================================================================

source("config.R")
source("functions.R")

choice <- fromJSON(file.path(OUT_DIR, "final_choice.json"), simplifyVector = TRUE)
d_all  <- load_data(DATA_FILE, max_period = Inf)       # now ALL periods are read
districts <- sort(unique(d_all$district))
trans  <- make_transitions(d_all)

read_prior_sets <- function(dirs) {
  sets <- lapply(dirs, function(dir) fromJSON(file.path(dir, "priors.json"), simplifyVector = TRUE))
  setNames(lapply(districts, function(d)
    lapply(sets, function(s) list(p = s[[d]]$p, gamma = s[[d]]$gamma, omega = s[[d]]$omega))),
    districts)
}

test_district <- function(tr, prior_sets, seed) {
  tr_train <- tr[tr$period <= N_TRAIN, ]
  tr_test  <- tr[tr$period >  N_TRAIN, ]
  if (nrow(tr_test) == 0) return(NULL)
  s  <- is_sample(tr_train, prior_sets, seed)   # same estimator as in training
  th <- theta_from_z(s$Z)
  lw <- s$ll + s$logw0                           # posterior given P_1..P_N_TRAIN (fixed)
  w  <- exp(lw - max(lw)); w <- w / sum(w)
  rows <- with_seed(seed + 1, lapply(seq_len(nrow(tr_test)), function(j) {
    m  <- transition_moments(tr_test$P_prev[j], tr_test$pop[j], th$p, th$gamma, th$omega)
    lj <- dnorm(tr_test$P_t[j], m$mu, m$sd, log = TRUE)
    a  <- predictive_summary(w, m$mu, m$sd, tr_test$P_t[j], lj)
    data.frame(period = tr_test$period[j], observed = tr_test$P_t[j], pop = tr_test$pop[j],
               pred = a[["pred_median"]], crps = a[["crps"]],
               log_pred = a[["log_pred"]],     # ln p(P_t | P_1..P_7, observed P_{t-1})
               ess = 1 / sum(w^2))
  }))
  do.call(rbind, rows)
}

evaluate_dirs <- function(dirs, name) {
  priors <- read_prior_sets(dirs)
  per <- do.call(rbind, lapply(districts, function(d) {
    r <- test_district(trans[[d]], priors[[d]], district_seed(districts, d, offset = 100000))
    if (is.null(r)) NULL else cbind(district = d, r)
  }))
  write.csv(per, file.path(OUT_DIR, paste0("test_per_district_", name, ".csv")), row.names = FALSE)
  sc <- per[!per$district %in% METRIC_EXCLUDE, ]   # as EXCLUDE_DISTRICTS in your script
  cbind(data.frame(prompt = name, n_runs_in_mixture = length(dirs), n_test_points = nrow(sc),
                   total_log_pred = sum(sc$log_pred)),
        as.data.frame(as.list(point_metrics(sc$observed, sc$pred, sc$crps, sc$pop))),
        data.frame(n_points_ess_below_50 = sum(sc$ess < 50)))
}

res <- rbind(evaluate_dirs(choice$eval_dirs, "final"),
             evaluate_dirs(choice$starting_prompt_dirs, "starting"))
write.csv(res, file.path(OUT_DIR, "test_summary.csv"), row.names = FALSE)
print(res, row.names = FALSE)
if (any(res$n_points_ess_below_50 > 0))
  message("Some test points have ESS < 50: the reweighting is unreliable there; check them with your MCMC model.")
