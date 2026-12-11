# Expected K with 95% credible intervals for the LLM-informed pooled models (default: ChatGPT pooled)
#
# NOTE: "SAM" in the column names below means prevalent cases P_dt. Compare K with the conventional K = 1.6.
# K_expected = E[burden] / mean(observed SAM) - 1, the same definition as the K_expected maps in
# no_pooling_LLM_informed_priors.R, where burden = SAM + 12 * gamma_count (full-year burden).
# Per district: the posterior draws of the district-mean burden (cached draws_thin$burden) divided by the
# district's mean observed SAM, minus 1. The observed SAM mean is treated as fixed.
# Overall: (a) SAM-weighted K = sum of district burdens / sum of district mean SAM - 1 (E[total burden] over total SAM),
#          (b) the simple mean of the district Ks.
# Intervals are the 2.5% and 97.5% posterior quantiles. Reads cache/full/<model>.rds only; no refitting.
# Output: outputs/K_expected_CI_<model>.csv (districts + two overall rows) and outputs/K_expected_CI_overall.csv

suppressPackageStartupMessages({ library(dplyr); library(readr); library(tibble) })

PROJECT_DIR <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors_popadj"
DATA_PATH   <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Datasets/Final_Clean_Dataset.csv"
MODEL_IDS   <- c("chatgpt_pooled")      # add "claude_pooled", "gemini_pooled", "all_llms_pooled" to include them
setwd(PROJECT_DIR)

# ---- data: the prevalent cases P_dt the main script actually used (written by it, no re-derivation here) ----
pop_ref <- if (exists("POP_REF_OVERRIDE")) POP_REF_OVERRIDE else "jul2021"   # "jul2021" or "pess": must match the main script run whose results you want
inp <- read.csv(file.path("outputs", paste0("model_input_data__", pop_ref, ".csv")))
district_names <- unique(inp$District)
sam_mean <- as.numeric(tapply(inp$P, factor(inp$District, levels = district_names), mean))   # mean PREVALENT cases

q <- function(x, p) unname(quantile(x, p))
summ <- function(x) c(mean = mean(x), median = median(x), lower95 = q(x, 0.025), upper95 = q(x, 0.975))

all_overall <- list()
for (id in MODEL_IDS) {
  f <- readRDS(file.path(paste0("cache_", pop_ref), "full", paste0(id, ".rds")))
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
  readr::write_csv(out, file.path("outputs", paste0("K_expected_CI_", id, "__", pop_ref, ".csv")))
  message("Saved: outputs/K_expected_CI_", id, "__", pop_ref, ".csv")
  all_overall[[id]] <- overall %>% mutate(Model = id, .before = 1)

  # consistency check against the point estimate used by the K maps (burden_expected / SAM_mean - 1)
  chk <- f$burden_expected$burden_expected / sam_mean - 1
  stopifnot(isTRUE(all.equal(unname(chk), unname(dist_tab$mean), tolerance = 0.01)))
  message(id, ": district K mean range [", round(min(dist_tab$mean), 2), ", ", round(max(dist_tab$mean), 2), "]")
}
readr::write_csv(bind_rows(all_overall), paste0("outputs/K_expected_CI_overall__", pop_ref, ".csv"))
print(as.data.frame(bind_rows(all_overall) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
