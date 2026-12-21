# Uses of SAM, under-five population, reference population and 2.6 / 1.6 (code lines, comments excluded)

`SAM` in `df_model` now means P_dt (prevalent cases), so lines marked 'same line' read the new quantity without editing.

## no_pooling_LLM_informed_priors.R

| before | after | status | code |
|---|---|---|---|
| - | 103 | added | `SAM_BURDEN_FACTOR <- 2.6   # the SAM column is FSNAU's 12-month burden: U5_t x prevalence x 2.6 (K = 1.6)` |
| 119 | - | removed or changed | `ADJUST_POP <- TRUE    # rescale SAM to the fixed reference population` |
| 120 | - | removed or changed | `BURDEN_DIVISOR <- 1   # set to 2.6 later if FSNAU counts are confirmed to be burden; leave 1 now` |
| 515 | 534 | same line | `d <- list(N = nrow(df_tr), D = D, district_id = df_tr$district_id, y = df_tr$SAM,` |
| 516 | 535 | same line | `pop_u5_ref = as.vector(pop_u5_ref), start_index = starts)` |
| 586 | 605 | same line | `P0          = apply(post$P0,              2, median),   # initial latent SAM level (count scale)` |
| 700 | 719 | same line | `Observed  = df_test$SAM[idx_k],` |
| 702 | 721 | same line | `scoringRules::crps_sample(y = df_test$SAM[idx_k[i]], dat = preds[, idx_k[i]]))` |
| 730 | 749 | same line | `preds  <- sp$preds_fn(st$post, sp$train, sp$test, df_model, pop_u5_ref)` |
| 738 | 757 | same line | `signif(d, 3), " SAM counts")` |
| 761 | 780 | same line | `Observed  = tr$SAM[keep],` |
| 762 | 781 | same line | `CRPS      = vapply(keep, function(n) scoringRules::crps_sample(y = tr$SAM[n], dat = yrep[, n]), numeric(1))) %` |
| 772 | 791 | same line | `y  <- df_model$SAM[df_model$district_id == d][seq_len(n0)]` |
| 790 | 809 | same line | `y   <- df_model$SAM[df_model$district_id == d]` |
| 952 | 971 | same line | `pop_named <- setNames(as.numeric(pop_u5_ref), district_names)` |
| 1000 | 1019 | same line | `avg_sam <- mean(rab_dhuure_data$SAM, na.rm = TRUE)` |
| 1001 | 1020 | same line | `rab_dhuure_data$SAM[is.na(rab_dhuure_data$SAM)] <- avg_sam` |
| 1014 | 1033 | same line | `rename(Pop_U5 = Population.Under.5)` |
| 1027 | 1060 | same line | `population_ref <- df_model %>%` |
| - | 1062 | added | `select(District, Pop_U5_ref = Pop_U5)` |
| 1030 | 1063 | same line | `pop_u5_ref <- population_ref$Pop_U5_ref[match(district_names, population_ref$District)]` |
| - | 1064 | added | `stopifnot(nrow(population_ref) == length(district_names), !anyNA(pop_u5_ref), all(pop_u5_ref > 0))` |
| 1036 | 1067 | same line | `left_join(population_ref, by = "District") %>%` |
| - | 1068 | added | `mutate(SAM_raw = SAM,                                        # FSNAU burden, as in the file` |
| - | 1069 | added | `rate    = SAM_raw / (SAM_BURDEN_FACTOR * Pop_U5),     # r_dt: prevalence, with the row's OWN population` |
| 1029 | - | removed or changed | `summarise(Pop_U5_ref = mean(ifelse(Pop_U5 > 0, Pop_U5, NA), na.rm = TRUE), .groups = "drop")` |
| - | 1070 | added | `P       = rate * Pop_U5_ref,                          # prevalent cases on the reference population` |
| - | 1074 | added | `P       = ifelse(is.na(rate), SAM_raw / SAM_BURDEN_FACTOR, P),` |
| - | 1075 | added | `SAM     = P)   # from here on the column SAM IS P_dt (prevalent cases): model input, CV, benchmarks, K` |
| 1037 | - | removed or changed | `mutate(SAM_raw = SAM,` |
| 1038 | - | removed or changed | `pop_factor = ifelse(Pop_U5 > 0, Pop_U5_ref / Pop_U5, NA_real_),` |
| 1039 | - | removed or changed | `SAM = if (ADJUST_POP) ifelse(is.na(pop_factor), SAM, SAM * pop_factor) else SAM,` |
| 1040 | - | removed or changed | `SAM = SAM / BURDEN_DIVISOR)` |
| - | 1082 | added | `write_csv(df_model %>% select(District, Year, Month, Timepoint, Pop_U5, Pop_U5_ref, SAM_burden_file = SAM_raw,` |
| 1078 | 1115 | same line | `pct_jump_from_prev = 100 * (SAM - lag(SAM)) / lag(SAM),` |
| 1079 | 1116 | same line | `z_score_loo = sapply(seq_along(SAM), function(i) {` |
| 1080 | 1117 | same line | `others <- SAM[-i]` |
| 1081 | 1118 | same line | `(SAM[i] - mean(others)) / sd(others)` |
| 1084 | 1121 | same line | `med     <- median(SAM)` |
| 1085 | 1122 | same line | `mad_val <- mad(SAM)  # default constant = 1.4826 already gives the properly-scaled MAD` |
| 1086 | 1123 | same line | `if (mad_val == 0) rep(NA_real_, length(SAM)) else (SAM - med) / mad_val` |
| 1091 | 1128 | same line | `select(District, Timepoint, t, SAM, pct_jump_from_prev, z_score_loo, modified_z_mad, flagged_outlier)` |
| 1518 | 1555 | same line | `.get_llo2_preds_tv <- function(post, df_tr, df_te, df_full, pop_u5_ref_vec) {` |
| 1531 | 1568 | same line | `y7_vec <- sapply(ds, function(d) df_tr   %>% filter(district_id == d) %>% pull(SAM) %>% tail(1))` |
| 1532 | 1569 | same line | `y8_vec <- sapply(ds, function(d) df_full %>% filter(district_id == d) %>% slice(8)  %>% pull(SAM))` |
| 1543 | 1580 | same line | `omega_c <- sweep(omega, 2, pop_u5_ref_vec[ds], "*")` |
| 1569 | 1606 | same line | `.get_llo3_preds_tv <- function(post, df_tr, df_te, df_full, pop_u5_ref_vec) {` |
| 1588 | 1625 | same line | `y6_vec <- sapply(ds, function(d) df_tr   %>% filter(district_id == d) %>% pull(SAM) %>% tail(1))` |
| 1589 | 1626 | same line | `y7_vec <- sapply(ds, function(d) df_full %>% filter(district_id == d) %>% slice(7)  %>% pull(SAM))` |
| 1590 | 1627 | same line | `y8_vec <- sapply(ds, function(d) df_full %>% filter(district_id == d) %>% slice(8)  %>% pull(SAM))` |
| 1599 | 1636 | same line | `omega_c <- sweep(omega, 2, pop_u5_ref_vec[ds], "*")` |
| 1668 | 1705 | same line | `rel <- compute_cv_relative_scores(one, setNames(as.numeric(pop_u5_ref), district_names))$summary %>%` |
| 1690 | 1727 | same line | `rel <- compute_cv_relative_scores(all_df, setNames(as.numeric(pop_u5_ref), district_names))$summary` |
| 1709 | 1746 | same line | `arrange(desc(m)) %>% pull(District)           # districts from the largest observed SAM down` |
| 1752 | 1789 | same line | `subtitle = "One dot per district, log-type axis; labels = the 3 worst districts of each model", x = NULL, y = ` |
| 1762 | 1799 | same line | `labs(title = paste0(sp$title, ": RMSE after dropping the k districts with the largest observed SAM"),` |
| 1774 | 1811 | same line | `x = NULL, y = "SAM") + base_theme + theme(axis.text.x = element_text(angle = 20, hjust = 1))` |
| 1948 | 1985 | same line | `labs(title = title, x = "Observed SAM (log scale)", y = ylab) +` |
| 1987 | 2024 | same line | `sub <- cowplot::ggdraw() + cowplot::draw_label(paste0("Labels: the ", N_LABEL_DISTRICTS, " districts with the ` |
| 2104 | 2141 | same line | `geom_line(data = df_model_t, aes(x = t, y = SAM), color = "black", linewidth = 0.4) +` |
| 2105 | 2142 | same line | `geom_point(data = df_model_t, aes(x = t, y = SAM), color = "black", size = 0.6) +` |
| 2111 | 2148 | same line | `title    = paste0("Observed SAM trajectory vs. ", tag, "-CV predictions (",` |
| 2115 | 2152 | same line | `y        = "SAM"` |
| 2207 | 2244 | same line | `summarise(SAM_mean = mean(SAM, na.rm = TRUE), .groups = "drop")` |
| 2211 | 2248 | same line | `mutate(K_expected = burden_expected / SAM_mean - 1) %>%` |
| 2342 | 2379 | same line | `labs(title = paste0("Expected K per District (E[Burden] / E[SAM] - 1) — ", display_label)) +` |
| 2736 | 2773 | same line | `dplyr::select(District, Timepoint, SAM) %>%` |
| 2744 | 2781 | same line | `SAM_bin   = cut(SAM,` |
| 2752 | 2789 | same line | `geom_sf(aes(fill = SAM_bin), color = "black", size = 0.1) +` |
| - | 2792 | added | `labs(title = "Prevalent SAM cases (reference population) by District and Timepoint",` |
| 2755 | - | removed or changed | `labs(title = "Observed Prevalence (SAM count) by District and Timepoint",` |
| 2756 | - | removed or changed | `fill = "SAM Count") +` |
| - | 2804 | added | `benchmark_K <- SAM_BURDEN_FACTOR - 1   # 1.6` |
| 2766 | - | removed or changed | `benchmark_K <- 1.6` |
| 2768 | 2806 | same line | `dplyr::select(District, Timepoint, SAM) %>%` |
| 2769 | 2807 | same line | `dplyr::mutate(burden_benchmark = SAM * (1 + benchmark_K)) %>%` |
| - | 2839 | added | `labs(title = "Benchmark Burden per District (prevalent cases × (1 + K), K = 1.6)") +` |
| 2801 | - | removed or changed | `labs(title = "Benchmark Burden per District (SAM × (1 + K), K = 1.6)") +` |
| 2854 | 2892 | same line | `select(District, Timepoint, SAM) %>%` |
| 2857 | 2895 | same line | `burden_median = SAM * (1 + benchmark_K),` |

## no_pooling_LLM_informed_priors_monthly.stan (not edited) (line numbers after)

- 11: `vector[N] y;                            // Observed SAM prevalence`
- 12: `vector<lower=0>[D] pop_u5_ref;          // Fixed U5 population per district`
- 43: `real gamma_count  = gamma[d] * pop_u5_ref[d];`
- 69: `P0[d]    ~ lognormal(log(2000), 2);   // median 2000 SAM; 90% interval ~75-54,000`
- 77: `real omega_count   = omega[d] * pop_u5_ref[d];`
- 98: `gamma_count_out[d] = gamma[d] * pop_u5_ref[d];`
- 99: `omega_count_out[d] = omega[d] * pop_u5_ref[d];`
- 107: `real omega_count   = omega[d] * pop_u5_ref[d];`

## k_expected_ci.R (line numbers after)

- 22: `inp <- read.csv(file.path("outputs", paste0("model_input_data__", pop_ref, ".csv")))`
- 24: `sam_mean <- as.numeric(tapply(inp$P, factor(inp$District, levels = district_names), mean))   # mean PREVALENT cases`
- 34: `Kd <- sweep(B, 2, sam_mean, "/") - 1             # draws x districts`
- 36: `as_tibble_row(c(summ(Kd[, j]), SAM_mean = sam_mean[j], E_burden = mean(B[, j]))) %>%`
- 39: `K_w <- rowSums(B) / sum(sam_mean) - 1           # SAM-weighted overall K, per draw`
- 42: `as_tibble_row(summ(K_w)) %>% mutate(District = "OVERALL (SAM-weighted: total burden / total SAM - 1)", .before = 1),`
- 51: `chk <- f$burden_expected$burden_expected / sam_mean - 1`

## k_expected_ci_map.R (line numbers after)

- 68: `sam_avg   <- mean(k$SAM_mean)`
- 69: `k_note    <- sprintf("One K bin (%.2f) = %.2f x mean prevalent SAM cases extra children in the annual burden: about %s f`
- 71: `format(round(K_STEP * min(k$SAM_mean), -1), big.mark = ","), format(round(K_STEP * max(k$SAM_mean), -2), big.mark = ",")`

## presentation_figures/plot_cv_per1000_by_point.R (line numbers after)

- 27: `pop <- read.csv(file.path(BASE, paste0("outputs/model_input_data__", pop_ref, ".csv"))) %>% distinct(District, Pop = Pop`
- 32: `stopifnot(!anyNA(a$Pop))`
- 35: `summarise(RMSE_per1000 = sqrt(mean(SqError / Pop^2)) * 1000,`
- 36: `MAD_per1000  = median(AbsError / Pop) * 1000, .groups = "drop")`

## presentation_figures/plot_burden_maps_2021_7.R (not edited) (line numbers after)

- 16: `cat("Total burden", tp, ": K=1.6 =", round(sum(w[["k1.6"]])), "; ChatGPT pooled =", round(sum(w$llm_chatgpt_pooled)),`
- 17: `"; ratio =", round(sum(w$llm_chatgpt_pooled) / sum(w[["k1.6"]]), 2), "\n")`
- 42: `make_map("k1.6",               "burden_map_2021-7_K1.6.png",          FALSE)`
