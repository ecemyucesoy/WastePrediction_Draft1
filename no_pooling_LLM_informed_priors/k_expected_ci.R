# Expected K with 95% credible intervals for the LLM-informed pooled models (default: ChatGPT pooled)
#
# K_expected = E[burden] / mean(observed SAM) - 1, the same definition as the K_expected maps in
# no_pooling_LLM_informed_priors.R, where burden = SAM + 12 * gamma_count (full-year burden).
# Per district: the posterior draws of the district-mean burden (cached draws_thin$burden) divided by the
# district's mean observed SAM, minus 1. The observed SAM mean is treated as fixed.
# Overall: (a) SAM-weighted K = sum of district burdens / sum of district mean SAM - 1 (E[total burden] over total SAM),
#          (b) the simple mean of the district Ks.
# Intervals are the 2.5% and 97.5% posterior quantiles. Reads cache/full/<model>.rds only; no refitting.
# Output: outputs/K_expected_CI_<model>.csv (districts + two overall rows) and outputs/K_expected_CI_overall.csv

suppressPackageStartupMessages({ library(dplyr); library(readr); library(tibble) })

PROJECT_DIR <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors"
DATA_PATH   <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Datasets/Final_Clean_Dataset.csv"
MODEL_IDS   <- c("chatgpt_pooled")      # add "claude_pooled", "gemini_pooled", "all_llms_pooled" to include them
setwd(PROJECT_DIR)

# ---- same data preparation as section 1 of no_pooling_LLM_informed_priors.R ----
df <- read.csv(DATA_PATH)
df_filtered <- df[!((df$Year == 2016 & df$Month == 1) | (df$Year == 2016 & df$Month == 7) |
                      (df$Year == 2017 & df$Month == 1)), ]
rab <- df_filtered[df_filtered$District == "Rab Dhuure", ]
rab$SAM[is.na(rab$SAM)] <- mean(rab$SAM, na.rm = TRUE)
df_filtered <- df_filtered %>% filter(District != "Rab Dhuure") %>% bind_rows(rab) %>%
  arrange(District, Year, Month)
df_model <- df_filtered %>% filter(!is.na(District)) %>% arrange(District, Year, Month)
district_names <- levels(factor(df_model$District, levels = unique(df_model$District)))
sam_mean <- df_filtered %>% group_by(District) %>% summarise(SAM_mean = mean(SAM, na.rm = TRUE), .groups = "drop")
sam_mean <- sam_mean$SAM_mean[match(district_names, sam_mean$District)]

q <- function(x, p) unname(quantile(x, p))
summ <- function(x) c(mean = mean(x), median = median(x), lower95 = q(x, 0.025), upper95 = q(x, 0.975))

all_overall <- list()
for (id in MODEL_IDS) {
  f <- readRDS(file.path("cache", "full", paste0(id, ".rds")))
  B <- f$draws_thin$burden                         # draws x districts: district-mean burden
  stopifnot(ncol(B) == length(district_names))
  Kd <- sweep(B, 2, sam_mean, "/") - 1             # draws x districts
  dist_tab <- bind_rows(lapply(seq_along(district_names), function(j)
    as_tibble_row(c(summ(Kd[, j]), SAM_mean = sam_mean[j], E_burden = mean(B[, j]))) %>%
      mutate(District = district_names[j], .before = 1)))

  K_w <- rowSums(B) / sum(sam_mean) - 1           # SAM-weighted overall K, per draw
  K_m <- rowMeans(Kd)                              # simple mean of district Ks, per draw
  overall <- bind_rows(
    as_tibble_row(summ(K_w)) %>% mutate(District = "OVERALL (SAM-weighted: total burden / total SAM - 1)", .before = 1),
    as_tibble_row(summ(K_m)) %>% mutate(District = "OVERALL (simple mean of district K)", .before = 1))

  out <- bind_rows(overall, dist_tab) %>% mutate(Model = id, n_draws = nrow(B), .before = 1)
  write_csv(out, file.path("outputs", paste0("K_expected_CI_", id, ".csv")))
  message("Saved: outputs/K_expected_CI_", id, ".csv")
  all_overall[[id]] <- overall %>% mutate(Model = id, .before = 1)

  # consistency check against the point estimate used by the K maps (burden_expected / SAM_mean - 1)
  chk <- f$burden_expected$burden_expected / sam_mean - 1
  stopifnot(isTRUE(all.equal(unname(chk), unname(dist_tab$mean), tolerance = 0.01)))
  message(id, ": district K mean range [", round(min(dist_tab$mean), 2), ", ", round(max(dist_tab$mean), 2), "]")
}
write_csv(bind_rows(all_overall), "outputs/K_expected_CI_overall.csv")
print(as.data.frame(bind_rows(all_overall) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
