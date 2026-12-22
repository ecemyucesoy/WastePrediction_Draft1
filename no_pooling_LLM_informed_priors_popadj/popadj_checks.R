# OLD CONSTRUCTION (mean-of-rounds population, burden read as prevalence). Not sourced or updated any more; kept for reference.
# Checks of the population adjustment, sourced by the main script right after section 1 (before any model runs).
# Needs df_model (with SAM, SAM_raw, pop_factor, Pop_U5, Pop_U5_ref) and DATA_PATH. Stops if a check fails.
local({
  cat("\n================ POPULATION ADJUSTMENT CHECKS ================\n")
  cat("ADJUST_POP =", ADJUST_POP, " BURDEN_DIVISOR =", BURDEN_DIVISOR, "\n")
  raw <- read.csv(DATA_PATH)   # read only to count rows; its SAM is not used downstream
  dropped <- (raw$Year == 2016 & raw$Month %in% c(1, 7)) | (raw$Year == 2017 & raw$Month == 1)

  cat("\n-- 1. rows and districts --\n")
  cat("raw rows:", nrow(raw), "| dropped by the original date filter (2016-1, 2016-7, 2017-1):", sum(dropped),
      "| of these Pop_U5 <= 0:", sum(raw$Population.Under.5[dropped] <= 0, na.rm = TRUE),
      ", Pop_U5 missing:", sum(is.na(raw$Population.Under.5[dropped])), ", SAM missing:", sum(is.na(raw$SAM[dropped])), "\n")
  cat("model rows:", nrow(df_model), "| districts:", dplyr::n_distinct(df_model$District), "\n")
  cat("kept rows with Pop_U5 <= 0:", sum(df_model$Pop_U5 <= 0, na.rm = TRUE),
      "| kept rows with Pop_U5 missing (count left unadjusted):", sum(is.na(df_model$pop_factor)), "\n")
  print(as.data.frame(df_model[is.na(df_model$pop_factor), c("District", "Year", "Month", "Pop_U5", "SAM_raw", "SAM")]))
  # the original run's district-level output is only read
  orig <- read.csv(file.path(dirname(PROJECT_DIR), "archive/non_popadj/no_pooling_LLM_informed_priors", "outputs",
                             "parameter_and_burden_summary_chatgpt_pooled.csv"), check.names = FALSE)
  stopifnot(nrow(df_model) == sum(!dropped), nrow(df_model) == nrow(orig) * sum(startsWith(names(orig), "burden_")),
            setequal(orig$District, unique(df_model$District)))
  cat("PASS: rows =", nrow(df_model), "= original", nrow(orig), "districts x", sum(startsWith(names(orig), "burden_")), "time points\n")

  cat("\n-- 2. pop_factor = Pop_U5_ref / Pop_U5 --\n")
  print(c(min = min(df_model$pop_factor, na.rm = TRUE), median = median(df_model$pop_factor, na.rm = TRUE),
          max = max(df_model$pop_factor, na.rm = TRUE)))
  cat("10 most extreme district-rounds (largest |log factor|):\n")
  ext <- df_model[order(-abs(log(df_model$pop_factor))), c("District", "Timepoint", "Pop_U5", "Pop_U5_ref", "pop_factor", "SAM_raw", "SAM")]
  print(as.data.frame(head(ext, 10)), digits = 5)
  stopifnot(all(df_model$pop_factor[!is.na(df_model$pop_factor)] > 0), !anyNA(df_model$SAM))

  cat("\n-- 3. rate unchanged: SAM_adj * BURDEN_DIVISOR / Pop_U5_ref  vs  SAM_raw / Pop_U5 --\n")
  den <- if (ADJUST_POP) df_model$Pop_U5_ref else df_model$Pop_U5
  d <- abs(df_model$SAM * BURDEN_DIVISOR / den - df_model$SAM_raw / df_model$Pop_U5)
  cat("max abs difference:", format(max(d, na.rm = TRUE), digits = 3), "over", sum(!is.na(d)), "rows\n")
  stopifnot(max(d, na.rm = TRUE) < 1e-12)
  cat("PASS\n")

  cat("\n-- 4. total SAM by time point --\n")
  tot <- df_model %>% group_by(Year, Month) %>%
    summarise(total_U5 = sum(Pop_U5, na.rm = TRUE), total_SAM_raw = sum(SAM_raw), total_SAM_adj = sum(SAM), .groups = "drop") %>%
    mutate(adj_over_raw = total_SAM_adj / total_SAM_raw)
  print(as.data.frame(tot), digits = 6)

  cat("\n-- 5. dlog(SAM) on dlog(Pop_U5), consecutive rounds within district --\n")
  dl <- df_model %>% group_by(District) %>% arrange(Year, Month, .by_group = TRUE) %>%
    mutate(dlp = log(Pop_U5) - log(lag(Pop_U5)), dl_raw = log(SAM_raw) - log(lag(SAM_raw)),
           dl_adj = log(SAM) - log(lag(SAM))) %>% ungroup() %>%
    filter(is.finite(dlp), is.finite(dl_raw), is.finite(dl_adj))
  b_raw <- coef(summary(lm(dl_raw ~ dlp, dl)))["dlp", 1:2]
  b_adj <- coef(summary(lm(dl_adj ~ dlp, dl)))["dlp", 1:2]
  cat("n pairs:", nrow(dl), "\nraw      slope:", round(b_raw[1], 4), "(SE", round(b_raw[2], 4), ")",
      "\nadjusted slope:", round(b_adj[1], 4), "(SE", round(b_adj[2], 4), ")\n")
  stopifnot(abs(b_raw[1] - 1) < 0.25, !ADJUST_POP || abs(b_adj[1]) < 0.25)
  cat("PASS\n================ ALL CHECKS PASSED ================\n\n")
})
