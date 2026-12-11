# By-point tables with the simple average of the rounds, one file per CV scheme, from
# outputs/in_and_out_of_sample_metrics__<pop_ref>.csv (run make_in_out_sample_table.R first).
# Rows: measure x model. Columns: each in-sample round, their mean, each held-out round, their mean.
# Output: outputs/by_point_<LLO2|LLO3>__<pop_ref>.csv
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
setwd("C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors_popadj")
pop_ref <- if (exists("POP_REF_OVERRIDE")) POP_REF_OVERRIDE else "jul2021"

MODELS <- c(Naive = "Naive", HistAverage = "Hist. Average", hierarchical = "Hierarchical", noninformative = "Uniform priors",
            chatgpt_pooled = "ChatGPT", claude_pooled = "Claude", gemini_pooled = "Gemini", all_llms_pooled = "All-LLM")
METRICS <- c("RMSE (cases)" = "RMSE", "MAD (cases)" = "MAD", "CRPS (cases)" = "CRPS", "RMSE per 1000" = "RMSE_per1000", "MAD per 1000" = "MAD_per1000", "CRPS per 1000" = "CRPS_per1000", "Relative RMSE vs Naive" = "RelRMSE_vsNaive")

a <- read.csv(paste0("outputs/in_and_out_of_sample_metrics__", pop_ref, ".csv")) %>%
  filter(Model %in% names(MODELS), Point != "All") %>%
  mutate(column = ifelse(Point == "Mean of rounds", paste0("MEAN ", Sample), paste0(Round, " (", Sample, ")"))) %>%
  rename(all_of(METRICS)) %>% pivot_longer(all_of(names(METRICS)), names_to = "Measure", values_to = "value")

options(width = 250)
for (s in c("LLO2", "LLO3")) {
  x <- a %>% filter(Scheme == s)
  cols <- unlist(lapply(c("in-sample", "held-out"), function(k) {
    r <- x %>% filter(Sample == k, Point != "Mean of rounds") %>% distinct(Point, column) %>% arrange(as.integer(gsub("[^0-9]", "", Point)))
    c(r$column, paste0("MEAN ", k)) }))
  w <- x %>% mutate(value = round(value, 2)) %>% select(Measure, Model, column, value) %>%
    pivot_wider(names_from = column, values_from = value) %>%
    arrange(match(Measure, names(METRICS)), match(Model, names(MODELS))) %>%
    mutate(Model = MODELS[Model]) %>% select(Measure, Model, all_of(cols))
  readr::write_csv(w, paste0("outputs/by_point_", s, "__", pop_ref, ".csv"), na = "")
  cat("\n=====", s, "\n"); print(as.data.frame(w %>% select(Measure, Model, starts_with("MEAN"), ends_with("(held-out)"))), row.names = FALSE)
}
