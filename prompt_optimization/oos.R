# =============================================================================
# oos.R  -  out-of-sample evaluation shared by report.R and rescore_test_run.R.
# Needs config.R, functions.R, scoring.R and llm.R sourced first.
#
# For each prior model (flat Beta(1,1); starting prompt; selected prompt; each a mixture of the prior
# sets of its runs): fit Stan on the training rounds, then predict every test transition from the
# OBSERVED previous round: for each posterior draw mu and sd from transition_moments(), one normal
# draw -> predictive draws. Point forecast = predictive MEDIAN (as in the main analysis).
# Benchmarks Naive (previous observed value) and HistAverage (mean of all earlier observed values)
# are defined as .benchmark_rows() in ../no_pooling_LLM_informed_priors_popadj/no_pooling_LLM_informed_priors.R.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(scoringRules) })

CV_REL_BENCHMARKS <- c(HistAverage = "HistAverage", Naive = "Naive")

# ---- compute_cv_relative_scores(): copied unchanged from the main script ------------------------
# (no_pooling_LLM_informed_priors.R, lines 882-985). all_df: long results with columns Model, District,
# Point, Predicted, Observed, AbsError, SqError, MAPE.
compute_cv_relative_scores <- function(all_df, pop_by_district, benchmarks = CV_REL_BENCHMARKS) {
  stopifnot(all(unlist(benchmarks) %in% unique(all_df$Model)))
  pop_lookup <- pop_by_district

  long <- bind_rows(
    all_df %>% mutate(Point = as.character(Point)),
    all_df %>% mutate(Point = "All")
  ) %>%
    mutate(Pop = unname(pop_lookup[District]),
           # LOG-SCALE error, log(1 + x) so that zeros are allowed: log(predicted) - log(observed) = log(pred/obs).
           # Over- and under-prediction by the same factor get the same size (+/- the same number), unlike MAPE.
           LogErr = log1p(pmax(Predicted, 0)) - log1p(pmax(Observed, 0)))
  stopifnot(!anyNA(long$Pop))

  dist_rmse <- long %>%
    group_by(Model, Point, District, Pop) %>%
    summarise(RMSE_d = sqrt(mean(SqError, na.rm = TRUE)),
              MAD_d  = median(AbsError, na.rm = TRUE),        # district's median absolute error over its held-out points
              RMSLE_d = sqrt(mean(LogErr^2, na.rm = TRUE)),   # district's log-scale RMSE over its held-out points
              .groups = "drop")

  base <- long %>%
    group_by(Model, Point) %>%
    summarise(
      n_districts      = n_distinct(District),
      RMSE             = sqrt(mean(SqError, na.rm = TRUE)),
      wRMSE_pop        = sqrt(weighted.mean(SqError, Pop, na.rm = TRUE)),
      # population-DEFLATED errors: error per 1,000 under-5 children, i.e. (pred - obs) / Pop * 1000. Where wRMSE multiplies a
      # district's weight by its population (large districts count more), these divide by it, so a district counts by its
      # error RATE, not its size in cases. RMSE_per1000 = sqrt(mean(SE / Pop^2)) * 1000; MAD_per1000 = median(|error| / Pop) * 1000.
      RMSE_per1000     = sqrt(mean(SqError / Pop^2, na.rm = TRUE)) * 1000,
      MAD_per1000      = median(AbsError / Pop, na.rm = TRUE) * 1000,
      wMAPE_pop        = weighted.mean(MAPE, Pop, na.rm = TRUE),   # MAPE (%) weighted by under-5 reference population
      MAD              = median(AbsError, na.rm = TRUE),           # MEDIAN absolute error, median(|pred - obs|) (robust to a few huge misses); the mean version is MAE
      bias_pred_over_obs = sum(Predicted, na.rm = TRUE) / sum(Observed, na.rm = TRUE),  # < 1: predicts too low
      # log-scale metrics (log(1 + x)): symmetric between over- and under-prediction, and relative, so the largest
      # districts do not dominate. exp(MALE) - 1 ~ typical % error; MeanLogErr < 0: predicts too low.
      RMSLE            = sqrt(mean(LogErr^2, na.rm = TRUE)),
      MALE             = mean(abs(LogErr), na.rm = TRUE),
      MedALE           = median(abs(LogErr), na.rm = TRUE),
      MeanLogErr       = mean(LogErr, na.rm = TRUE),
      eff_n_districts  = (sum(Pop[!is.na(SqError)])^2) / sum(Pop[!is.na(SqError)]^2),
      .groups = "drop"
    )

  by_district <- list()
  out <- base
  for (b in names(benchmarks)) {
    ref <- dist_rmse %>%
      filter(Model == benchmarks[[b]]) %>%
      select(Point, District, RMSE_ref = RMSE_d, MAD_ref = MAD_d, RMSLE_ref = RMSLE_d)
    rel <- dist_rmse %>%
      left_join(ref, by = c("Point", "District")) %>%
      mutate(Benchmark = b,
             Rel     = ifelse(!is.na(RMSE_ref) & RMSE_ref > 0, RMSE_d / RMSE_ref, NA_real_),
             Rel_MAD = ifelse(!is.na(MAD_ref) & MAD_ref > 0, MAD_d / MAD_ref, NA_real_),   # same ratio, with MAD_d
             Rel_Log = ifelse(!is.na(RMSLE_ref) & RMSLE_ref > 0, RMSLE_d / RMSLE_ref, NA_real_))   # same ratio, on the log scale
    by_district[[b]] <- rel

    wref <- base %>% filter(Model == benchmarks[[b]]) %>% select(Point, wRMSE_ref = wRMSE_pop)
    summ <- rel %>%
      group_by(Model, Point) %>%
      summarise(
        n_valid = sum(!is.na(Rel)),
        mean    = mean(Rel, na.rm = TRUE),
        geomean = { r <- Rel[!is.na(Rel) & Rel > 0]; if (length(r)) exp(mean(log(r))) else NA_real_ },
        median  = median(Rel, na.rm = TRUE),
        popw    = { k <- !is.na(Rel); if (any(k)) sum(Pop[k] * Rel[k]) / sum(Pop[k]) else NA_real_ },
        win     = mean(Rel[!is.na(Rel)] < 1),
        .groups = "drop"
      ) %>%
      left_join(base %>% select(Model, Point, wRMSE_pop), by = c("Model", "Point")) %>%
      left_join(wref, by = "Point") %>%
      mutate(wRMSE_ratio = wRMSE_pop / wRMSE_ref) %>%
      select(Model, Point, n_valid, mean, geomean, median, popw, win, wRMSE_ratio)
    names(summ)[-(1:2)] <- c(
      paste0("n_valid_vs", b),
      paste0("RelRMSE_mean_vs",    b),
      paste0("RelRMSE_geomean_vs", b),
      paste0("RelRMSE_median_vs",  b),
      paste0("RelRMSE_popw_vs",    b),
      paste0("WinRate_vs",         b),
      paste0("wRMSE_ratio_vs",     b)
    )
    # relative MAD: district MAD / benchmark's district MAD, averaged over districts (arithmetic, geometric)
    summ_mad <- rel %>%
      group_by(Model, Point) %>%
      summarise(a = mean(Rel_MAD, na.rm = TRUE),
                g = { r <- Rel_MAD[!is.na(Rel_MAD) & Rel_MAD > 0]; if (length(r)) exp(mean(log(r))) else NA_real_ },
                .groups = "drop")
    names(summ_mad)[-(1:2)] <- c(paste0("RelMAD_mean_vs", b), paste0("RelMAD_geomean_vs", b))
    # relative log-scale RMSE: district RMSLE / benchmark's district RMSLE, averaged over districts
    summ_log <- rel %>%
      group_by(Model, Point) %>%
      summarise(a = mean(Rel_Log, na.rm = TRUE),
                g = { r <- Rel_Log[!is.na(Rel_Log) & Rel_Log > 0]; if (length(r)) exp(mean(log(r))) else NA_real_ },
                .groups = "drop")
    names(summ_log)[-(1:2)] <- c(paste0("RelRMSLE_mean_vs", b), paste0("RelRMSLE_geomean_vs", b))
    out <- left_join(out, summ, by = c("Model", "Point")) %>% left_join(summ_mad, by = c("Model", "Point")) %>%
      left_join(summ_log, by = c("Model", "Point"))
  }

  list(summary = out, by_district = bind_rows(by_district))
}

# ---- Priors of a model: a mixture of the prior sets (priors.json) of several runs -----------------
load_prior_sets <- function(dirs, districts) {
  runs <- lapply(dirs, function(d) fromJSON(file.path(d, "priors.json")))
  setNames(lapply(districts, function(d) lapply(runs, function(r)
    list(p = as.numeric(r[[d]]$p), gamma = as.numeric(r[[d]]$gamma), omega = as.numeric(r[[d]]$omega)))), districts)
}
flat_prior_sets <- function(districts)
  setNames(rep(list(list(list(p = c(1, 1), gamma = c(1, 1), omega = c(1, 1)))), length(districts)), districts)

# ---- Test points: transitions after n_train, from the observed previous round -------------------
oos_test_points <- function(data_file, n_train, n_test) {
  d <- load_data(data_file, max_period = n_train + n_test)
  trans <- make_transitions(d)
  do.call(rbind, lapply(names(trans), function(dist) {
    tr <- trans[[dist]]
    te <- tr[tr$period > n_train & !tr$from_P0, ]
    if (nrow(te) == 0) return(NULL)
    obs <- d[d$district == dist & !is.na(d$P), ]
    data.frame(district = dist, period = te$period, observed = te$P_t, pop = te$pop, P_prev = te$P_prev,
               hist_avg = vapply(te$period, function(t) mean(obs$P[obs$period < t]), 0))
  }))
}

# Predictive draws for each test point of one fitted prior model.
oos_predict <- function(draws, districts, test, seed) {
  rows <- with_seed(seed, lapply(seq_len(nrow(test)), function(j) {
    i <- match(test$district[j], districts)
    m <- transition_moments(test$P_prev[j], test$pop[j], draws$p[, i], draws$gamma[, i], draws$omega[, i])
    x <- rnorm(length(m$mu), m$mu, m$sd)
    y <- test$observed[j]
    data.frame(district = test$district[j], period = test$period[j], observed = y, pop = test$pop[j],
               pred = median(x), crps = crps_sample(y, x),
               log_pred = logsumexp(dnorm(y, m$mu, m$sd, log = TRUE)) - log(length(m$mu)))
  }))
  do.call(rbind, rows)
}

# models: named list model -> priors_by_district (each district: list of K prior sets).
# Writes oos_points.csv, comparison_out_of_sample.csv, oos_by_district.csv, plots/relative_RMSE_by_district.png.
run_oos <- function(data_file, n_train, n_test, models, out_dir) {
  dir.create(file.path(out_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
  d <- load_data(data_file, max_period = n_train)
  districts <- sort(unique(d$district))
  train <- make_transitions(d)[districts]
  test <- oos_test_points(data_file, n_train, n_test)
  pts <- list()
  for (m in names(models)) {
    message("  fitting ", m, " (K = ", length(models[[m]][[1]]), ")")
    fr <- fit_stan(make_stan_data(train, districts, models[[m]]))
    dr <- posterior_draws(fr$fit, length(districts))
    pts[[m]] <- cbind(model = m, oos_predict(dr, districts, test, STAN_SEED + length(pts)))
    message(sprintf("    Stan %.1f min, max Rhat %.3f, %d divergences", fr$diag$stan_minutes, fr$diag$max_rhat, fr$diag$divergences))
  }
  bm <- function(name, pred) data.frame(model = name, district = test$district, period = test$period,
                                        observed = test$observed, pop = test$pop, pred = pred,
                                        crps = abs(pred - test$observed), log_pred = NA_real_)
  pts <- c(pts, list(bm("Naive", test$P_prev), bm("HistAverage", test$hist_avg)))
  pts <- do.call(rbind, pts); rownames(pts) <- NULL
  pts$error <- pts$pred - pts$observed
  write.csv(pts[, c("model", "district", "period", "observed", "pop", "pred", "error", "crps", "log_pred")],
            file.path(out_dir, "oos_points.csv"), row.names = FALSE)

  # metrics, as in the main analysis (METRIC_EXCLUDE left out)
  k <- pts[!pts$district %in% METRIC_EXCLUDE, ]
  all_df <- data.frame(Model = k$model, District = k$district, Point = paste0("t", k$period),
                       Predicted = k$pred, Observed = k$observed, AbsError = abs(k$error), SqError = k$error^2,
                       MAPE = ifelse(k$observed == 0, NA_real_, 100 * abs(k$error) / k$observed),
                       CRPS = k$crps, LogPred = k$log_pred)
  pop_named <- setNames(vapply(districts, function(x) train[[x]]$pop[1], 0), districts)
  res <- compute_cv_relative_scores(all_df, pop_named, CV_REL_BENCHMARKS)
  extra <- all_df %>% group_by(Model) %>%
    summarise(CRPS = mean(CRPS, na.rm = TRUE), mean_log_pred = mean(LogPred, na.rm = TRUE), n_points = n(), .groups = "drop")
  cols <- c("Model", "n_districts", "RMSE", "MAD", "RMSE_per1000", "MAD_per1000",
            paste0(rep(c("RelRMSE_mean_vs", "RelRMSE_geomean_vs", "RelMAD_mean_vs", "RelMAD_geomean_vs"), each = 2),
                   c("Naive", "HistAverage")))
  tab <- res$summary %>% filter(Point == "All") %>% select(all_of(cols)) %>% left_join(extra, by = "Model") %>%
    select(Model, n_points, n_districts, CRPS, everything())
  tab$mean_log_pred[is.nan(tab$mean_log_pred)] <- NA
  write.csv(tab, file.path(out_dir, "comparison_out_of_sample.csv"), row.names = FALSE)

  # per district
  bd <- res$by_district %>% filter(Point == "All")
  crps_d <- all_df %>% group_by(Model, District) %>% summarise(CRPS = mean(CRPS), .groups = "drop")
  by_d <- bd %>% filter(Benchmark == "Naive") %>%
    select(Model, District, Pop, RMSE = RMSE_d, MAD = MAD_d, RelRMSE_vsNaive = Rel) %>%
    left_join(bd %>% filter(Benchmark == "HistAverage") %>% select(Model, District, RelRMSE_vsHistAverage = Rel),
              by = c("Model", "District")) %>%
    left_join(crps_d, by = c("Model", "District")) %>% arrange(Model, Pop)
  write.csv(by_d, file.path(out_dir, "oos_by_district.csv"), row.names = FALSE)

  plot_df <- bd %>% filter(!is.na(Rel), !(Model %in% unlist(CV_REL_BENCHMARKS))) %>%
    mutate(Benchmark = factor(Benchmark, levels = c("Naive", "HistAverage"), labels = c("vs Naive", "vs Historical Average")))
  if (nrow(plot_df) > 0) {
    p <- ggplot(plot_df, aes(x = Rel, y = reorder(District, Pop), color = Model)) +
      geom_vline(xintercept = 1, linetype = "dashed", color = "grey30") +
      geom_point(size = 1.1, alpha = 0.85) + facet_wrap(~Benchmark, nrow = 1) + scale_x_log10() +
      scale_color_discrete(name = NULL) +
      labs(title = "Out-of-sample relative RMSE by district",
           subtitle = "District RMSE / benchmark RMSE over the test points; < 1 (left of the dashed line) = model beats benchmark; districts ordered by U5 population",
           x = "Relative RMSE (log scale)", y = NULL) +
      theme_minimal(base_size = 8) + theme(legend.position = "bottom", axis.text.y = element_text(size = 5))
    ggsave(file.path(out_dir, "plots", "relative_RMSE_by_district.png"), p, width = 12, height = 14, dpi = 150)
  }
  invisible(list(points = pts, table = tab, by_district = by_d))
}
