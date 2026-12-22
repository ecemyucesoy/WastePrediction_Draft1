# OLD CONSTRUCTION (mean-of-rounds population, burden read as prevalence). Not sourced or updated any more; kept for reference.
# ORIGINAL vs population-ADJUSTED comparison (chatgpt_pooled). Run after the main script and k_expected_ci.R of THIS folder.
# The original folder is only READ. Output: outputs/popadj_comparison.csv (long format: section, run, obs_scale, district,
# point, model, metric, value), printed tables, and one wide CSV per section (outputs/popadj_comparison_<section>.csv).
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
ADJ  <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors_popadj"
ORIG <- file.path(dirname(ADJ), "archive/non_popadj/no_pooling_LLM_informed_priors")
DATA_PATH <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Datasets/Final_Clean_Dataset.csv"
setwd(ADJ)
options(width = 200)
MODELS <- c("chatgpt_pooled", "Naive", "HistAverage")
RAW <- "raw counts (each round's own population)"; REF <- "reference-population counts (fixed Pop_U5_ref)"
r3 <- function(d) as.data.frame(d %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

# same district order and reference population as section 1 of the main script
df <- read.csv(DATA_PATH)
df <- df[!((df$Year == 2016 & df$Month %in% c(1, 7)) | (df$Year == 2017 & df$Month == 1)), ]
df <- df %>% arrange(District, Year, Month)
dn <- unique(df$District)
pop <- sapply(dn, function(d) { v <- df$Population.Under.5[df$District == d]; mean(v[which(v > 0)]) })

# the metric function of the main script itself (not retyped)
ex <- parse("no_pooling_LLM_informed_priors.R", encoding = "UTF-8")
for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
                  as.character(e[[2]]) %in% c("CV_REL_BENCHMARKS", "compute_cv_relative_scores")) eval(e, globalenv())

# ---------------- a) parameters ----------------
params <- function(root) {
  f <- readRDS(file.path(root, "cache", "full", "chatgpt_pooled.rds"))
  p <- f$draws_thin$p; stopifnot(ncol(p) == length(dn))
  q <- list(rho_months = 1 / p, gamma_pct_U5 = 100 * f$draws_thin$gamma, omega_pct_U5 = 100 * f$draws_thin$omega, beta1 = (1 - p)^6)
  bind_rows(lapply(names(q), function(n) tibble(District = dn, parameter = n,
    post_median = apply(q[[n]], 2, median), post_sd = apply(q[[n]], 2, sd))))
}
par_d <- inner_join(params(ORIG), params(ADJ), by = c("District", "parameter"), suffix = c("_original", "_adjusted")) %>%
  mutate(diff_median = post_median_adjusted - post_median_original, ratio_median = post_median_adjusted / post_median_original)
par_s <- par_d %>% group_by(parameter) %>%
  summarise(median_original = median(post_median_original), median_adjusted = median(post_median_adjusted),
            median_district_ratio = median(ratio_median), districts_up = sum(diff_median > 0), districts_down = sum(diff_median < 0),
            median_sd_original = median(post_sd_original), median_sd_adjusted = median(post_sd_adjusted), .groups = "drop")

# ---------------- b) LLO2 ----------------
rd <- function(root) read_csv(file.path(root, "outputs", "LLO2_CV_all_models_with_CRPS.csv"), show_col_types = FALSE) %>%
  filter(Model %in% MODELS) %>% mutate(Point = as.character(Point))
o <- rd(ORIG); a <- rd(ADJ)
stopifnot(setequal(a$Model, MODELS), nrow(a) == nrow(o))
# step 8: original predictions scored against the adjusted observations
x <- o %>% select(-Observed, -CRPS) %>% left_join(a %>% select(Model, District, Point, Observed), by = c("Model", "District", "Point")) %>%
  mutate(AbsError = abs(Predicted - Observed), SqError = (Predicted - Observed)^2, MAPE = ifelse(Observed == 0, NA, 100 * AbsError / Observed), CRPS = NA_real_)
RUNS <- list(original = list(d = o, scale = RAW), adjusted = list(d = a, scale = REF),
             original_pred_vs_adjusted_obs = list(d = x, scale = "predictions: raw fit; observed: reference-population counts"))
keep <- c("RMSE", "RMSE_per1000", "MAD", "MAD_per1000", "bias_pred_over_obs",
          "RelRMSE_geomean_vsPersistence", "RelMAD_geomean_vsPersistence", "RelRMSE_mean_vsPersistence", "wRMSE_ratio_vsPersistence")
llo <- bind_rows(lapply(names(RUNS), function(n) {
  s <- compute_cv_relative_scores(RUNS[[n]]$d, setNames(as.numeric(pop), dn))$summary
  s %>% select(Model, Point, any_of(keep)) %>% mutate(run = n, obs_scale = RUNS[[n]]$scale, .before = 1)
})) %>% arrange(Point, Model, run)

# ---------------- c) 9th point by district ----------------
ninth <- bind_rows(lapply(names(RUNS), function(n) RUNS[[n]]$d %>% filter(Model == "chatgpt_pooled", Point == "9th") %>%
  mutate(share_sq_error = SqError / sum(SqError), error_pred_minus_obs = Predicted - Observed) %>%
  arrange(desc(SqError)) %>% mutate(rank = row_number(), run = n, obs_scale = RUNS[[n]]$scale) %>% slice_head(n = 15) %>%
  select(run, obs_scale, rank, District, Predicted, Observed, error_pred_minus_obs, share_sq_error)))

# ---------------- d) implied K ----------------
rk <- function(root) read_csv(file.path(root, "outputs", "K_expected_CI_chatgpt_pooled.csv"), show_col_types = FALSE) %>%
  select(District, K = mean, lower95, upper95, SAM_mean, E_burden)
K <- inner_join(rk(ORIG), rk(ADJ), by = "District", suffix = c("_original", "_adjusted")) %>% mutate(K_diff = K_adjusted - K_original)

# ---------------- write ----------------
readr::write_csv(par_d, "outputs/popadj_comparison_parameters_by_district.csv")
readr::write_csv(par_s, "outputs/popadj_comparison_parameters_summary.csv")
readr::write_csv(llo,   "outputs/popadj_comparison_llo2.csv")
readr::write_csv(ninth, "outputs/popadj_comparison_ninth_point_top15.csv")
readr::write_csv(K,     "outputs/popadj_comparison_K.csv")

long <- function(d, section, ids) d %>% pivot_longer(-all_of(ids), names_to = "metric", values_to = "value") %>% mutate(section = section)
scale_of <- function(m) ifelse(grepl("_original$", m), RAW, ifelse(grepl("_adjusted$", m), REF, "adjusted vs original"))
all_long <- bind_rows(
  long(par_d, "a_parameters_by_district", c("District", "parameter")) %>% mutate(metric = paste(parameter, metric, sep = ".")),
  long(par_s, "a_parameters_summary", "parameter") %>% mutate(metric = paste(parameter, metric, sep = "."), District = "ALL (median across districts)"),
  long(llo, "b_llo2", c("run", "obs_scale", "Model", "Point")),
  long(ninth %>% mutate(rank = as.numeric(rank)), "c_ninth_point_top15", c("run", "obs_scale", "District")) %>% mutate(Point = "9th", Model = "chatgpt_pooled"),
  long(K, "d_implied_K", "District")) %>%
  mutate(run = coalesce(run, ifelse(grepl("_original$", metric), "original", ifelse(grepl("_adjusted$", metric), "adjusted", "adjusted vs original"))),
         obs_scale = coalesce(obs_scale, scale_of(metric))) %>%
  select(section, run, obs_scale, District, Point, Model, metric, value)
readr::write_csv(all_long, "outputs/popadj_comparison.csv", na = "")

cat("\n==== a) parameters: median across districts ====\n"); print(r3(par_s))
cat("\n==== a) parameters: 10 largest relative changes in a district's posterior median ====\n")
print(r3(par_d %>% arrange(desc(abs(log(ratio_median)))) %>% slice_head(n = 10)))
cat("\n(all 74 districts: outputs/popadj_comparison_parameters_by_district.csv)\n")
cat("\n==== b) LLO2 ====  original = ", RAW, " | adjusted = ", REF, "\n(per-1000 always divides by Pop_U5_ref)\n", sep = "")
print(r3(llo %>% select(-obs_scale)), row.names = FALSE)
cat("\n==== c) 9th point, top 15 districts by squared error ====\n"); print(r3(ninth %>% select(-obs_scale)), row.names = FALSE)
cat("\n==== d) implied K: national rows, then all districts ====\n"); print(r3(K), row.names = FALSE)
cat("\nSaved: outputs/popadj_comparison.csv\n")
