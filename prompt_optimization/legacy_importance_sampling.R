# =============================================================================
# legacy_importance_sampling.R  -  KEPT FOR REFERENCE ONLY. Not sourced by anything.
# The previous marginal-likelihood code (defensive importance sampling with a Laplace
# proposal) and the in-sample scores built on it, moved here unchanged from functions.R.
# The current pipeline uses Stan + bridge sampling instead (see score_evaluation() in scoring.R).
# To use it again you would source config.R and functions.R first (it needs transition_*(),
# PARS, with_seed(), logsumexp(), P0_MEANLOG/P0_SDLOG, SEED, METRIC_EXCLUDE) and these settings,
# which were removed from config.R:
# =============================================================================
M_DRAWS         <- 20000
IS_M1           <- 5000
IS_ADAPT_ROUNDS <- 3
IS_DEFENSIVE    <- 0.2
IS_DF           <- 4
IS_INFLATE      <- 2
N_PRED_DRAWS    <- 4000

# ---- Marginal likelihood by defensive importance sampling ---------------------
# Target: ln p(D | prior) = ln of the integral of likelihood x prior over
# (p, gamma, omega, P0), where P0 is the latent value before the first
# observation, with the same fixed prior as in the Stan model
# (P0 ~ lognormal(P0_MEANLOG, P0_SDLOG)).
# We work on z = (logit p, logit gamma, logit omega, log P0).
#   Locate:  find the posterior mode numerically and its curvature (Laplace
#            approximation), then refine with a few rounds of weighted draws.
#   Final:   M_DRAWS draws from the mixture
#              q(z) = IS_DEFENSIVE * prior(z) + (1 - IS_DEFENSIVE) * t_df(z; mean, IS_INFLATE * cov),
#           and the estimate is  mean[ likelihood(z) * prior(z) / q(z) ].
# This is an unbiased estimate of the same marginal likelihood as plain prior
# sampling, with much smaller variance when the likelihood is concentrated.
# Because q always contains the prior, prior(z)/q(z) <= 1/IS_DEFENSIVE, so the
# weights are bounded. The tuning constants change only the precision of the
# estimate, never the quantity being estimated.
# Each district uses a fixed seed, so every prompt is scored with the same
# underlying random numbers (common random numbers).

PARS <- c("p", "gamma", "omega")

rowLogSumExp <- function(A) { m <- apply(A, 1, max); m + log(rowSums(exp(A - m))) }

# Log prior density of z, for an equal mixture of K prior sets (P0 prior is shared).
prior_logdens_z <- function(Z, prior_sets) {
  comp <- sapply(prior_sets, function(pr) {
    s <- 0
    for (k in 1:3) {
      a <- pr[[PARS[k]]][1]; b <- pr[[PARS[k]]][2]
      # Beta density times the Jacobian theta(1-theta) of the logit transform
      s <- s + a * plogis(Z[, k], log.p = TRUE) + b * plogis(-Z[, k], log.p = TRUE) - lbeta(a, b)
    }
    s
  })
  comp <- matrix(comp, nrow = nrow(Z))
  rowLogSumExp(comp) - log(length(prior_sets)) + dnorm(Z[, 4], P0_MEANLOG, P0_SDLOG, log = TRUE)
}

sample_prior_z <- function(U, prior_sets) {
  comp <- rep_len(seq_along(prior_sets), nrow(U))
  eps <- 1e-12
  Z <- sapply(1:3, function(k) {
    a <- vapply(prior_sets, function(pr) pr[[PARS[k]]][1], numeric(1))[comp]
    b <- vapply(prior_sets, function(pr) pr[[PARS[k]]][2], numeric(1))[comp]
    qlogis(pmin(pmax(qbeta(U[, k], a, b), eps), 1 - eps))
  })
  cbind(matrix(Z, ncol = 3), qnorm(U[, 4], P0_MEANLOG, P0_SDLOG))
}

theta_from_z <- function(Z) {
  eps <- 1e-12
  th <- pmin(pmax(plogis(Z[, 1:3, drop = FALSE]), eps), 1 - eps)
  list(p = th[, 1], gamma = th[, 2], omega = th[, 3], P0 = exp(Z[, 4]))
}

# M x n matrix: log-likelihood of each observation (column) at each draw (row).
loglik_terms_z <- function(tr, Z) {
  th <- theta_from_z(Z)
  L <- matrix(0, nrow(Z), nrow(tr))
  for (j in seq_len(nrow(tr))) {
    P_prev <- if (tr$from_P0[j]) th$P0 else tr$P_prev[j]
    L[, j] <- transition_loglik(tr$P_t[j], P_prev, tr$pop[j], th$p, th$gamma, th$omega)
  }
  L
}
loglik_z <- function(tr, Z) rowSums(loglik_terms_z(tr, Z))

dmvt_log <- function(Z, mu, L, df) {   # L: upper Cholesky factor of the scale matrix
  d <- ncol(Z)
  Y <- backsolve(L, t(sweep(Z, 2, mu)), transpose = TRUE)
  delta <- colSums(Y^2)
  lgamma((df + d) / 2) - lgamma(df / 2) - d / 2 * log(df * pi) - sum(log(diag(L))) -
    (df + d) / 2 * log1p(delta / df)
}

draw_q <- function(n, prior_sets, mu, L) {
  n_def <- round(IS_DEFENSIVE * n); n_t <- n - n_def
  Zd <- sample_prior_z(matrix(runif(4 * n_def), n_def, 4), prior_sets)
  G  <- matrix(rnorm(4 * n_t), n_t, 4)
  Zt <- sweep((G %*% L) / sqrt(rchisq(n_t, IS_DF) / IS_DF), 2, mu, "+")
  rbind(Zd, Zt)
}

log_post_z <- function(z, tr, prior_sets) {
  Z <- matrix(z, 1)
  loglik_z(tr, Z) + prior_logdens_z(Z, prior_sets)
}

# Posterior mode on the logit scale (best of 3 BFGS starts) and its Hessian.
laplace_fit <- function(tr, prior_sets, Z0, lpost0) {
  starts <- Z0[order(lpost0, decreasing = TRUE)[1:3], , drop = FALSE]
  best <- NULL
  for (i in 1:3) {
    o <- tryCatch(optim(starts[i, ], function(z) -log_post_z(z, tr, prior_sets),
                        method = "BFGS", hessian = TRUE, control = list(maxit = 1000)),
                  error = function(e) NULL)
    if (!is.null(o) && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best) || any(!is.finite(best$hessian))) return(NULL)
  ev <- eigen(best$hessian, symmetric = TRUE, only.values = TRUE)$values
  if (any(ev <= 0)) return(NULL)
  list(mu = best$par, Sig = solve(best$hessian))
}

# Returns the final draws Z, their log prior/proposal ratio logw0, and the
# log-likelihood ll of the transitions in tr (the data the proposal adapts to).
# 1. IS_M1 prior draws; the best of them start a numerical search for the
#    posterior mode, and the curvature there (Laplace approximation) sets the
#    initial proposal. If that fails, the likelihood-weighted prior draws do.
# 2. IS_ADAPT_ROUNDS - 1 rounds re-fit the proposal to its own weighted draws.
# 3. M_DRAWS final draws from the last proposal (fixed before they are drawn)
#    give the estimate.
is_sample <- function(tr, prior_sets, seed) {
  # Use a fixed seed for these draws, then restore R's random state so the
  # rest of the program is unaffected.
  if (exists(".Random.seed", envir = globalenv())) {
    saved <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", saved, envir = globalenv()))
  } else {
    on.exit(rm(".Random.seed", envir = globalenv()))
  }
  set.seed(seed)
  Z  <- sample_prior_z(matrix(runif(4 * IS_M1), IS_M1, 4), prior_sets)
  Sp <- cov(Z)
  ll <- loglik_z(tr, Z)
  lp <- prior_logdens_z(Z, prior_sets)
  lap <- laplace_fit(tr, prior_sets, Z, ll + lp)
  if (!is.null(lap)) {
    mu <- lap$mu; Sig <- lap$Sig
  } else {
    w <- exp(ll - max(ll)); w <- w / sum(w)
    mu <- colSums(w * Z); Sig <- cov.wt(Z, wt = w, method = "ML")$cov
  }
  for (r in seq_len(IS_ADAPT_ROUNDS)) {
    L  <- chol(IS_INFLATE * (Sig + 0.01 * Sp) + diag(1e-8, 4))
    Z  <- draw_q(if (r < IS_ADAPT_ROUNDS) IS_M1 else M_DRAWS, prior_sets, mu, L)
    lp <- prior_logdens_z(Z, prior_sets)
    lq <- rowLogSumExp(cbind(log(IS_DEFENSIVE) + lp, log(1 - IS_DEFENSIVE) + dmvt_log(Z, mu, L, IS_DF)))
    ll <- loglik_z(tr, Z)
    if (r < IS_ADAPT_ROUNDS) {
      lw <- ll + lp - lq
      w  <- exp(lw - max(lw)); w <- w / sum(w)
      mu <- colSums(w * Z); Sig <- cov.wt(Z, wt = w, method = "ML")$cov
    }
  }
  list(Z = Z, logw0 = lp - lq, ll = ll)
}


# Predictive draws for one observation given posterior weights w over the draws.
predictive_summary <- function(w, mu, sd, y, lterm) {
  M  <- length(w)
  i1 <- sample.int(M, N_PRED_DRAWS, replace = TRUE, prob = w)
  i2 <- sample.int(M, N_PRED_DRAWS, replace = TRUE, prob = w)
  x1 <- rnorm(N_PRED_DRAWS, mu[i1], sd[i1]); x2 <- rnorm(N_PRED_DRAWS, mu[i2], sd[i2])
  c(pred_median = median(x1),
    crps = mean(abs(x1 - y)) - 0.5 * mean(abs(x1 - x2)),   # same estimator as scoringRules::crps_sample
    log_pred = logsumexp(log(w) + lterm))
}

# In-sample scores of the training observations 2..N_TRAIN (those predicted from an
# observed previous value; the first one depends on the latent P0 and is left out,
# as in .score_train_fit of your script). Two versions:
#   fit_     : posterior from ALL training points, as in your in-sample scores
#              (each point has already been used to fit: optimistic, never used to choose prompts);
#   onestep_ : posterior from the EARLIER training points only (each point predicted before
#              it is used; these log densities add up to the marginal likelihood).
insample_points <- function(tr, s, seed) {
  th <- theta_from_z(s$Z)
  L  <- loglik_terms_z(tr, s$Z)
  wn <- function(lw) { w <- exp(lw - max(lw)); w / sum(w) }
  w_full <- wn(s$logw0 + rowSums(L))
  lw <- s$logw0
  rows <- list()
  with_seed(seed, {
    for (j in seq_len(nrow(tr))) {
      if (!tr$from_P0[j]) {
        m <- transition_moments(tr$P_prev[j], tr$pop[j], th$p, th$gamma, th$omega)
        a <- predictive_summary(wn(lw),  m$mu, m$sd, tr$P_t[j], L[, j])
        b <- predictive_summary(w_full, m$mu, m$sd, tr$P_t[j], L[, j])
        rows[[length(rows) + 1]] <- data.frame(
          period = tr$period[j], observed = tr$P_t[j], pop = tr$pop[j],
          onestep_pred = a[["pred_median"]], onestep_crps = a[["crps"]], onestep_log_pred = a[["log_pred"]],
          fit_pred = b[["pred_median"]], fit_crps = b[["crps"]])
      }
      lw <- lw + L[, j]
    }
  })
  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}

# Summary metrics over points (districts in METRIC_EXCLUDE are left out, as in your script).
# Point forecast = predictive median, as in your script. MAD = median absolute error.
point_metrics <- function(obs, pred, crps, pop) {
  err <- pred - obs
  c(RMSE = sqrt(mean(err^2)), MAE = mean(abs(err)), MAD = median(abs(err)),
    MAPE = mean(ifelse(obs == 0, NA, 100 * abs(err) / obs), na.rm = TRUE),
    CRPS = mean(crps), wRMSE_pop = sqrt(weighted.mean(err^2, pop)),
    bias_pred_over_obs = sum(pred) / sum(obs))
}
summarise_insample <- function(pts) {
  pts <- pts[!pts$district %in% METRIC_EXCLUDE, ]
  a <- point_metrics(pts$observed, pts$onestep_pred, pts$onestep_crps, pts$pop)
  b <- point_metrics(pts$observed, pts$fit_pred, pts$fit_crps, pts$pop)
  c(setNames(a, paste0("onestep_", names(a))), onestep_mean_log_pred = mean(pts$onestep_log_pred),
    setNames(b, paste0("fit_", names(b))))
}

score_district <- function(tr, prior_sets, seed) {
  s  <- is_sample(tr, prior_sets, seed)
  lw <- s$ll + s$logw0
  w  <- exp(lw - max(lw)); w <- w / sum(w)             # self-normalised posterior weights
  th <- theta_from_z(s$Z)
  pw <- exp(s$logw0 - max(s$logw0)); pw <- pw / sum(pw) # weights that reproduce the prior
  list(summary = data.frame(
    log_ev = logsumexp(lw) - log(M_DRAWS), ess = 1 / sum(w^2), n_transitions = nrow(tr),
    prior_mean_p = sum(pw * th$p),         post_mean_p = sum(w * th$p),
    prior_mean_gamma = sum(pw * th$gamma), post_mean_gamma = sum(w * th$gamma),
    prior_mean_omega = sum(pw * th$omega), post_mean_omega = sum(w * th$omega)),
    points = insample_points(tr, s, seed + 500000))
}

district_seed <- function(districts, d, offset = 0) SEED + offset + match(d, districts)

# priors_by_district: named list district -> list of K prior sets (K > 1 = equal mixture)
score_all <- function(transitions, priors_by_district, districts) {
  out <- lapply(names(transitions), function(d) {
    r <- score_district(transitions[[d]], priors_by_district[[d]], district_seed(districts, d))
    list(summary = cbind(district = d, r$summary),
         points  = if (is.null(r$points)) NULL else cbind(district = d, r$points))
  })
  list(per_district = do.call(rbind, lapply(out, `[[`, "summary")),
       points       = do.call(rbind, lapply(out, `[[`, "points")))
}
