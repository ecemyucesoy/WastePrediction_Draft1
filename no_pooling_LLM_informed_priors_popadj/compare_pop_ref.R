# Compare the two reference-population specifications. Run after the main script has been run once with
# pop_ref <- "jul2021" and once with pop_ref <- "pess". Reads the caches and model_input_data__<spec>.csv; no fitting.
#
# EXPECTED: p (so duration) and gamma essentially unchanged between the runs, because the mean equation does not
# depend on U_ref (U only enters the binomial variance terms, the conversion to counts, and - weakly - through P0,
# whose prior is on the count scale). Burden COUNTS about 22% lower under "pess" nationally (U5 total 2,465,505 vs
# 3,147,435), varying by district.
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
setwd("C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors_popadj")
MODEL_ID <- "chatgpt_pooled"
SPECS    <- c("jul2021", "pess")
q <- function(x, p) unname(quantile(x, p))

one_spec <- function(spec) {
  rds <- file.path(paste0("cache_", spec), "full", paste0(MODEL_ID, ".rds"))
  if (!file.exists(rds)) stop("No full-data fit for '", spec, "' (", rds, "). Run the main script with pop_ref <- \"", spec, "\" first.")
  f   <- readRDS(rds)
  inp <- read.csv(file.path("outputs", paste0("model_input_data__", spec, ".csv")))
  dn  <- unique(inp$District)
  P <- f$draws_thin$p; G <- f$draws_thin$gamma; W <- f$draws_thin$omega
  stopifnot(ncol(P) == length(dn))
  U <- inp$Pop_U5_ref[match(dn, inp$District)]
  per_district <- tibble(District = dn, duration_months = apply(1 / P, 2, median), gamma = apply(G, 2, median), omega = apply(W, 2, median))
  summ <- per_district %>% pivot_longer(-District, names_to = "quantity") %>% group_by(quantity) %>%
    summarise(median = median(value), min = min(value), max = max(value), .groups = "drop")
  # aggregate burden per round, per posterior draw: sum over districts of P_dt + 12 * gamma_d * U_d
  incid <- as.vector(12 * G %*% U)
  rounds <- inp %>% arrange(Year, Month) %>% group_by(Year, Month, Timepoint) %>% summarise(sum_P = sum(P), .groups = "drop")
  burden <- rounds %>% rowwise() %>%
    mutate(burden_median = median(sum_P + incid), burden_lo95 = q(sum_P + incid, 0.025), burden_hi95 = q(sum_P + incid, 0.975),
           benchmark_K1.6 = 2.6 * sum_P) %>% ungroup()
  list(summ = summ, burden = burden, per_district = per_district)
}

res <- setNames(lapply(SPECS, one_spec), SPECS)
params <- inner_join(res$jul2021$summ, res$pess$summ, by = "quantity", suffix = c("_jul2021", "_pess")) %>%
  mutate(ratio_median_jul2021_over_pess = median_jul2021 / median_pess)
by_d <- inner_join(res$jul2021$per_district, res$pess$per_district, by = "District", suffix = c("_jul2021", "_pess"))
burden <- inner_join(res$jul2021$burden, res$pess$burden, by = c("Year", "Month", "Timepoint"), suffix = c("_jul2021", "_pess")) %>%
  mutate(ratio_burden_jul2021_over_pess = burden_median_jul2021 / burden_median_pess,
         ratio_benchmark_jul2021_over_pess = benchmark_K1.6_jul2021 / benchmark_K1.6_pess)

cat("\n== median [range] across districts of the posterior medians (", MODEL_ID, ") ==\n", sep = "")
print(as.data.frame(params %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
cat("\nlargest district-level ratio jul2021/pess:\n")
for (v in c("duration_months", "gamma", "omega")) {
  r <- by_d[[paste0(v, "_jul2021")]] / by_d[[paste0(v, "_pess")]]
  cat(sprintf("  %-16s median %.3f, range %.3f to %.3f\n", v, median(r), min(r), max(r)))
}
cat("\n== aggregate burden per round ==\n")
print(as.data.frame(burden %>% select(Timepoint, starts_with("burden_median"), starts_with("benchmark"), starts_with("ratio")) %>%
                      mutate(across(starts_with("ratio"), ~ round(.x, 3)), across(starts_with("b"), round))), row.names = FALSE)
readr::write_csv(params, "outputs/pop_ref_comparison_parameters.csv")
readr::write_csv(by_d,   "outputs/pop_ref_comparison_parameters_by_district.csv")
readr::write_csv(burden, "outputs/pop_ref_comparison_burden_by_round.csv")
cat("\nSaved: outputs/pop_ref_comparison_{parameters,parameters_by_district,burden_by_round}.csv\n")
