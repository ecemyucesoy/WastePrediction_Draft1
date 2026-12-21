# =============================================================================
# scoring.R  -  Stan fit and bridge-sampling marginal likelihood.
#
# Score of one set of priors (one elicitation):
#   1. fit stan/no_pooling_bridge.stan on the training transitions (priors K = 1)
#   2. for every district, log marginal likelihood logml_d by bridge sampling, from that
#      district's posterior draws of (p, gamma, omega, P0), its log prior (Beta priors +
#      lognormal P0, with all constants) and the log likelihood of its transitions
#   3. misfit M = -sum(logml_d)   (lower is better)
# Because the districts do not share parameters, the posterior and the marginal likelihood
# factorise over districts, so one joint fit gives all 74 districts.
# =============================================================================

suppressPackageStartupMessages({
  library(rstan)
  library(bridgesampling)
})

.stan_cache <- new.env()

# rstan 2.32.x hard-codes -std=c++1y (C++14) on Windows, but StanHeaders >= 2.36 needs C++17, so on such a
# mix every model fails to compile ('void_t is not a member of std'). This patches the flag for the current
# R session only (nothing on disk changes). The permanent fix is a matching rstan/StanHeaders pair.
patch_rstan_cpp17 <- function() {
  if (.Platform$OS.type != "windows") return(invisible(FALSE))
  f <- rstan:::PKG_CPPFLAGS_env_fun
  b <- paste(deparse(body(f)), collapse = "\n")
  if (!grepl("-std=c++1y", b, fixed = TRUE) || packageVersion("StanHeaders") < "2.36") return(invisible(FALSE))
  body(f) <- parse(text = gsub("-std=c++1y", "-std=gnu++17", b, fixed = TRUE))[[1]]
  assignInNamespace("PKG_CPPFLAGS_env_fun", f, ns = "rstan")
  invisible(TRUE)
}

get_stan_model <- function() {
  if (is.null(.stan_cache$model)) {
    patch_rstan_cpp17()
    rstan_options(auto_write = TRUE)
    message("Compiling ", STAN_FILE, " (first time only) ...")
    .stan_cache$model <- stan_model(file = STAN_FILE)
  }
  .stan_cache$model
}

# priors_by_district: named list district -> list of K prior sets, each list(p = c(a, b), gamma = ..., omega = ...)
# Returns the Stan data list for a set of transitions (one data frame per district).
make_stan_data <- function(transitions, districts, priors_by_district) {
  D <- length(districts)
  rows <- do.call(rbind, lapply(seq_along(districts), function(i) {
    tr <- transitions[[districts[i]]]
    data.frame(district_id = i, y = tr$P_t, y_prev = ifelse(tr$from_P0, 0, tr$P_prev),
               from_P0 = as.integer(tr$from_P0), pop = tr$pop)
  }))
  K <- unique(vapply(priors_by_district, length, 1L))
  stopifnot(length(K) == 1)
  ab <- function(par, j) {   # K x D matrix of a (j = 1) or b (j = 2)
    m <- vapply(districts, function(d) vapply(priors_by_district[[d]], function(s) as.numeric(s[[par]][j]), 0), numeric(K))
    array(m, dim = c(K, D))
  }
  list(N = nrow(rows), D = D, district_id = rows$district_id, y = rows$y, y_prev = rows$y_prev,
       from_P0 = rows$from_P0,
       pop = vapply(districts, function(d) transitions[[d]]$pop[1], 0),
       P0_meanlog = P0_MEANLOG, P0_sdlog = P0_SDLOG, K = K,
       a_p = ab("p", 1), b_p = ab("p", 2), a_gamma = ab("gamma", 1), b_gamma = ab("gamma", 2),
       a_omega = ab("omega", 1), b_omega = ab("omega", 2))
}

# Fit the model; returns the stanfit and its diagnostics (one row).
fit_stan <- function(stan_data) {
  t0 <- Sys.time()
  fit <- sampling(get_stan_model(), data = stan_data, chains = MCMC$chains, iter = MCMC$iter,
                  warmup = MCMC$warmup, cores = MCMC$cores, seed = STAN_SEED, refresh = 0)
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  mon <- monitor(as.array(fit, pars = c(PARS, "P0")), print = FALSE)
  diag <- data.frame(stan_minutes = minutes, max_rhat = max(mon[, "Rhat"], na.rm = TRUE),
                     min_bulk_ess = min(mon[, "Bulk_ESS"], na.rm = TRUE),
                     divergences = get_num_divergent(fit), max_treedepth_hits = get_num_max_treedepth(fit))
  if (diag$max_rhat > 1.01 || diag$divergences > 0)
    warning(sprintf("Stan fit: max Rhat %.3f, %d divergences", diag$max_rhat, diag$divergences), call. = FALSE)
  list(fit = fit, diag = diag)
}

# Posterior draws as one S x D matrix per parameter (all chains, chain by chain).
posterior_draws <- function(fit, D) {
  arr <- extract(fit, pars = c(PARS, "P0"), permuted = FALSE, inc_warmup = FALSE)
  setNames(lapply(c(PARS, "P0"), function(par)
    matrix(arr[, , paste0(par, "[", seq_len(D), "]"), drop = FALSE], ncol = D)), c(PARS, "P0"))
}

# Log prior density (all constants) of theta = c(p, gamma, omega, P0) for one district:
# equal mixture of K Beta prior sets, plus the lognormal prior of P0.
log_prior_theta <- function(theta, prior_sets) {
  lp <- vapply(prior_sets, function(s)
    sum(vapply(PARS, function(par) dbeta(theta[[par]], s[[par]][1], s[[par]][2], log = TRUE), 0)), 0)
  logsumexp(lp) - log(length(prior_sets)) + dlnorm(theta[["P0"]], P0_MEANLOG, P0_SDLOG, log = TRUE)
}

# Log of the unnormalised posterior of one district: log prior + log likelihood of its transitions.
log_post_district <- function(pars, data) {
  tr <- data$tr
  P_prev <- tr$P_prev
  P_prev[tr$from_P0] <- pars[["P0"]]
  log_prior_theta(pars, data$prior) +
    sum(transition_loglik(tr$P_t, P_prev, tr$pop, pars[["p"]], pars[["gamma"]], pars[["omega"]]))
}

# Log marginal likelihood of one district by bridge sampling (matrix interface).
bridge_district <- function(draws_d, tr, prior_sets) {
  b <- bridge_sampler(samples = draws_d, log_posterior = log_post_district,
                      data = list(tr = tr, prior = prior_sets),
                      lb = c(p = 0, gamma = 0, omega = 0, P0 = 0),
                      ub = c(p = 1, gamma = 1, omega = 1, P0 = Inf), silent = TRUE)
  pct <- tryCatch(as.numeric(sub("%", "", error_measures(b)$percentage)), error = function(e) NA_real_)
  list(logml = as.numeric(b$logml), pct_error = pct)
}

mixture_mean <- function(prior_sets, par) mean(vapply(prior_sets, function(s) s[[par]][1] / sum(s[[par]]), 0))

# Score one set of priors (K = 1 in the search). `whole_check`: also bridge-sample the whole
# stanfit and return both totals (done once per run).
score_evaluation <- function(transitions, priors_by_district, districts, reasoning = NULL, whole_check = FALSE) {
  D <- length(districts)
  fr <- fit_stan(make_stan_data(transitions, districts, priors_by_district))
  dr <- posterior_draws(fr$fit, D)
  t0 <- Sys.time()
  rows <- lapply(seq_len(D), function(i) {
    d <- districts[i]
    draws_d <- cbind(p = dr$p[, i], gamma = dr$gamma[, i], omega = dr$omega[, i], P0 = dr$P0[, i])
    br <- bridge_district(draws_d, transitions[[d]], priors_by_district[[d]])
    data.frame(district = d, n_transitions = nrow(transitions[[d]]),
               prior_mean_p = mixture_mean(priors_by_district[[d]], "p"),
               post_mean_p = mean(dr$p[, i]),
               prior_mean_gamma = mixture_mean(priors_by_district[[d]], "gamma"),
               post_mean_gamma = mean(dr$gamma[, i]),
               prior_mean_omega = mixture_mean(priors_by_district[[d]], "omega"),
               post_mean_omega = mean(dr$omega[, i]),
               post_mean_P0 = mean(dr$P0[, i]),
               logml_d = br$logml, bridge_pct_error = br$pct_error,
               reasoning = if (is.null(reasoning)) NA_character_ else reasoning[[d]])
  })
  per <- do.call(rbind, rows)
  if (anyNA(per$logml_d) || any(!is.finite(per$logml_d)))
    stop("Bridge sampling failed for: ", paste(per$district[!is.finite(per$logml_d)], collapse = ", "))
  diag <- cbind(fr$diag, bridge_minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
                bridge_max_pct_error = max(per$bridge_pct_error, na.rm = TRUE))
  out <- list(per_district = per, fit_summary = diag, misfit = -sum(per$logml_d))
  if (whole_check) {
    wb <- bridge_sampler(fr$fit, silent = TRUE)
    out$whole <- c(per_district_total = sum(per$logml_d), whole_model = as.numeric(wb$logml))
  }
  out
}
