# Advisor summary: one table per CV scheme (LLO2 and LLO3 kept separate), from
# outputs/in_and_out_of_sample_metrics__<pop_ref>.csv (run make_in_out_sample_table.R first).
# Scores = all district-rounds of that scheme pooled. A "win" = best value of one of the four shown metrics in one
# round; ties share the win. Output: outputs/summary_<LLO2|LLO3>__<pop_ref>.csv
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
setwd("C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors_popadj")
pop_ref <- if (exists("POP_REF_OVERRIDE")) POP_REF_OVERRIDE else "jul2021"

MODELS <- c(Naive = "Naive", HistAverage = "Hist. Average", hierarchical = "Hierarchical", noninformative = "Uniform priors",
            chatgpt_pooled = "ChatGPT", claude_pooled = "Claude", gemini_pooled = "Gemini", all_llms_pooled = "All-LLM")
METRICS <- c(RMSE1000 = "RMSE_per1000", MAD1000 = "MAD_per1000", CRPS1000 = "CRPS_per1000", RelRMSE = "RelRMSE_vsNaive")

a <- read.csv(paste0("outputs/in_and_out_of_sample_metrics__", pop_ref, ".csv")) %>% filter(Model %in% names(MODELS)) %>%
  rename(all_of(METRICS))
long <- a %>% pivot_longer(all_of(names(METRICS)), names_to = "Metric", values_to = "value")
wins <- long %>% filter(!Point %in% c("All", "Mean of rounds")) %>%
  group_by(Scheme, Sample, Point, Metric) %>% mutate(win = (value == min(value)) / sum(value == min(value))) %>%
  group_by(Scheme, Sample, Model) %>% summarise(wins = sum(win), of = n_distinct(paste(Point, Metric)), .groups = "drop")
options(width = 200)
for (s in c("LLO2", "LLO3")) {
  t <- a %>% filter(Scheme == s, Point == "All") %>% select(Sample, Model, RMSE, MAD, CRPS, all_of(names(METRICS))) %>%
    left_join(wins %>% filter(Scheme == s) %>% select(Sample, Model, wins, of), by = c("Sample", "Model")) %>%
    mutate(across(c(RMSE, MAD, CRPS), ~ round(.x, 1)), across(c(RMSE1000, MAD1000, CRPS1000, RelRMSE), ~ round(.x, 2)), wins = round(wins, 1)) %>%
    mutate(Sample = ifelse(Sample == "in-sample", "in", "out")) %>%
    pivot_wider(names_from = Sample, values_from = c(RMSE, MAD, CRPS, RMSE1000, MAD1000, CRPS1000, RelRMSE, wins, of), names_vary = "slowest") %>%
    arrange(match(Model, names(MODELS))) %>% mutate(Model = MODELS[Model])
  # put the number of contests in the column name: wins_in_of_24 etc.
  for (k in c("in", "out")) {
    total <- unique(na.omit(t[[paste0("of_", k)]])); stopifnot(length(total) == 1)
    names(t)[names(t) == paste0("wins_", k)] <- paste0("wins_", k, "_of_", total)
    t[[paste0("of_", k)]] <- NULL
  }
  readr::write_csv(t, paste0("outputs/summary_", s, "__", pop_ref, ".csv"), na = "")
  cat("\n=====", s, "\n"); print(as.data.frame(t), row.names = FALSE)
}
