# One long table of in-sample and held-out metrics, per round and averaged, for LLO2 and LLO3. Reads saved
# results only (no fitting). Uses the main script's own compute_cv_relative_scores(), so definitions match.
# Output: outputs/in_and_out_of_sample_metrics__<pop_ref>.csv
suppressPackageStartupMessages({ library(dplyr); library(readr) })
setwd("C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors_popadj")
pop_ref <- if (exists("POP_REF_OVERRIDE")) POP_REF_OVERRIDE else "jul2021"

for (e in parse("no_pooling_LLM_informed_priors.R", encoding = "UTF-8"))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("compute_cv_relative_scores"))) eval(e)

inp <- read.csv(paste0("outputs/model_input_data__", pop_ref, ".csv"))
pop <- inp %>% distinct(District, Pop_U5_ref)
pop <- setNames(pop$Pop_U5_ref, pop$District)
ROUNDS <- c("Jul 2017", "Jan 2018", "Jul 2018", "Jan 2019", "Jul 2019", "Jan 2020", "Jul 2020", "Jan 2021", "Jul 2021")
BENCH  <- list(HistAverage = "HistAverage", Persistence = "Naive")
gm <- function(v) { v <- v[is.finite(v) & v > 0]; if (length(v)) exp(mean(log(v))) else NA_real_ }

metrics <- function(df, scheme, sample) {
  df <- df %>% filter(District != "Rab Dhuure") %>% mutate(Point = as.character(Point),
        CRPSx = ifelse(Model %in% c("Naive", "HistAverage"), AbsError, CRPS))   # CRPS of a point forecast = absolute error
  base <- compute_cv_relative_scores(df, pop, BENCH)$summary
  long <- bind_rows(df, df %>% mutate(Point = "All"))
  d <- long %>% group_by(Model, Point, District) %>% summarise(crps_d = mean(CRPSx), .groups = "drop")
  naive <- d %>% filter(Model == "Naive") %>% select(Point, District, ref = crps_d)
  crps <- long %>% group_by(Model, Point) %>% summarise(CRPS = mean(CRPSx), CRPS_per1000 = mean(CRPSx / pop[District]) * 1000, .groups = "drop") %>%
    left_join(d %>% left_join(naive, by = c("Point", "District")) %>% group_by(Model, Point) %>%
                summarise(RelCRPS_vsNaive = gm(crps_d / ref), .groups = "drop"), by = c("Model", "Point"))
  base %>% left_join(crps, by = c("Model", "Point")) %>%
    transmute(Scheme = scheme, Sample = sample, Point, Model, n_districts,
              RMSE, MAD, CRPS, RMSE_per1000, MAD_per1000, CRPS_per1000,
              RelRMSE_vsNaive = RelRMSE_geomean_vsPersistence, RelMAD_vsNaive = RelMAD_geomean_vsPersistence, RelCRPS_vsNaive,
              RelRMSE_vsHistAvg = RelRMSE_geomean_vsHistAverage, RelMAD_vsHistAvg = RelMAD_geomean_vsHistAverage)
}

out <- bind_rows(lapply(c("LLO2", "LLO3"), function(s) {
  tr <- read.csv(paste0("outputs/", s, "_train_all_models__", pop_ref, ".csv"))
  te <- read.csv(paste0("outputs/", s, "_CV_all_models_with_CRPS__", pop_ref, ".csv"))
  # hierarchical in-sample records come from its own folder's cache (present once its script has added them)
  hf <- file.path("../hierarchical_weakly_informative_priors_popadj", paste0("cache_", pop_ref), tolower(s), "hierarchical.rds")
  h  <- if (file.exists(hf)) readRDS(hf)$train_scores else NULL
  if (is.null(h)) message(s, ": no hierarchical in-sample records yet") else
    tr <- bind_rows(tr %>% filter(Model != "hierarchical"), as.data.frame(h))
  keep <- c(unique(tr$Model), "hierarchical")
  bind_rows(metrics(tr, s, "in-sample"), metrics(te %>% filter(Model %in% keep), s, "held-out"))
}))

# "All" = every district-round pooled; "Mean of rounds" = simple average of the per-round values
avg <- out %>% filter(Point != "All") %>% group_by(Scheme, Sample, Model) %>%
  summarise(across(where(is.numeric), mean), .groups = "drop") %>% mutate(Point = "Mean of rounds")
ord <- c("t2", "t3", "t4", "t5", "t6", "t7", "7th", "8th", "9th", "Mean of rounds", "All")
out <- bind_rows(out %>% mutate(Point = ifelse(Point == "All", "All", Point)), avg) %>%
  mutate(Round = ifelse(grepl("^(t[0-9]|[0-9](th))$", Point), ROUNDS[suppressWarnings(as.integer(gsub("[^0-9]", "", Point)))], "")) %>%
  relocate(Round, .after = Point) %>%
  arrange(Scheme, factor(Sample, c("in-sample", "held-out")), factor(Point, ord), Model) %>%
  mutate(across(c(RMSE, MAD, CRPS), ~ round(.x, 1)), across(c(starts_with("Rel"), ends_with("per1000")), ~ round(.x, 3)))
readr::write_csv(out, paste0("outputs/in_and_out_of_sample_metrics__", pop_ref, ".csv"), na = "")

# ---- what a decision maker choosing on IN-SAMPLE scores would pick, and how that choice does held out ----
cand <- setdiff(unique(out$Model[out$Sample == "in-sample"]), c("Naive", "HistAverage"))   # models with in-sample scores
m <- c("RMSE_per1000", "MAD_per1000", "CRPS_per1000", "RelRMSE_vsNaive", "RelMAD_vsNaive", "RelCRPS_vsNaive", "RMSE", "MAD", "CRPS")
for (pt in c("All", "Mean of rounds")) {
  cat("\n== choice on in-sample '", pt, "' ==\n", sep = "")
  for (s in c("LLO2", "LLO3")) for (v in m) {
    a <- out %>% filter(Scheme == s, Point == pt, Model %in% cand)
    i <- a %>% filter(Sample == "in-sample"); h <- a %>% filter(Sample == "held-out")
    w <- i$Model[i[[v]] == min(i[[v]])]
    cat(sprintf("%s %-16s picks %-34s in %s | held-out %s, rank %s of %d (best: %s)\n", s, v, paste(w, collapse = "/"), min(i[[v]]),
                paste(h[[v]][match(w, h$Model)], collapse = "/"), paste(rank(h[[v]], ties.method = "min")[match(w, h$Model)], collapse = "/"),
                nrow(h), paste(h$Model[h[[v]] == min(h[[v]])], collapse = "/")))
  }
}
cat("\nrows:", nrow(out), "| models:", paste(unique(out$Model), collapse = ", "), "\n")
