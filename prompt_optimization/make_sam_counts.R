# =============================================================================
# make_sam_counts.R  -  builds data/sam_counts.csv from Final_Clean_Dataset.csv
# using the population-adjusted construction of no_pooling_LLM_informed_priors_popadj:
#   * keep the 9 rounds 2017-7, 2018-1, ..., 2021-7 (period 1..9)
#   * the SAM column is FSNAU's 12-month burden = U5_t x prevalence x 2.6
#       rate_dt = SAM_dt / (2.6 * U5_dt)         (prevalence, row's own population)
#       P_dt    = rate_dt * U5_ref_d             (prevalent cases on the reference population)
#   * U5_ref_d = "Population Under 5" of the district in July 2021 (pop_ref = "jul2021");
#     use Sys.setenv(POP_REF = "pess") for January 2021
#   * pop_u5 = U5_ref_d (fixed per district, as in the Stan model)
# One difference: missing rates stay NA here. The main script fills them for
# Rab Dhuure with the mean of all its observed rates, which includes the two
# test rounds (2021-1, 2021-7); here those transitions are simply skipped.
# Run:  Rscript make_sam_counts.R "path/to/Final_Clean_Dataset.csv"
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
src  <- if (length(args) >= 1) args[1] else
  "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Datasets/Final_Clean_Dataset.csv"
pop_ref <- if (nzchar(Sys.getenv("POP_REF"))) Sys.getenv("POP_REF") else "jul2021"
stopifnot(pop_ref %in% c("jul2021", "pess"))
SAM_BURDEN_FACTOR <- 2.6

df <- read.csv(src, check.names = TRUE, fileEncoding = "UTF-8-BOM")   # "Population Under 5" -> Population.Under.5
df <- df[!((df$Year == 2016) | (df$Year == 2017 & df$Month == 1)), ]
df <- df[order(df$District, df$Year, df$Month), ]

rounds <- data.frame(Year  = c(2017, rep(2018:2021, each = 2)),
                     Month = c(7, rep(c(1, 7), 4)),
                     period = 1:9)
df <- merge(df, rounds, by = c("Year", "Month"))
stopifnot(all(table(df$District) == 9))

ref_period <- if (pop_ref == "jul2021") 9 else 8          # 2021-7 / 2021-1
ref <- df$Population.Under.5[df$period == ref_period]
names(ref) <- df$District[df$period == ref_period]
stopifnot(!anyNA(ref), all(ref > 0))

pop  <- df$Population.Under.5
rate <- ifelse(!is.na(pop) & pop > 0, df$SAM / (SAM_BURDEN_FACTOR * pop), NA_real_)

out <- data.frame(district = df$District,
                  period   = df$period,
                  P        = rate * as.numeric(ref[df$District]),
                  pop_u5   = as.numeric(ref[df$District]))
out <- out[order(out$district, out$period), ]

dir.create("data", showWarnings = FALSE)
write.csv(out, "data/sam_counts.csv", row.names = FALSE)
cat(sprintf("Wrote data/sam_counts.csv (pop_ref = %s): %d districts x 9 periods; %d missing P values (%s)\n",
            pop_ref, length(unique(out$district)), sum(is.na(out$P)),
            paste(unique(out$district[is.na(out$P)]), collapse = ", ")))
