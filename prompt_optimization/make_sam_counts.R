# =============================================================================
# make_sam_counts.R  -  builds data/sam_counts.csv from Final_Clean_Dataset.csv
# using the same rules as no_pooling_LLM_informed_priors.R:
#   * keep the 9 rounds 2017-7, 2018-1, ..., 2021-7 (period 1..9)
#   * P = the SAM column (counts)
#   * pop_u5 = pop_u5_ref = mean of the positive "Population Under 5" values of
#     the district over those 9 rounds (fixed per district, as in the Stan model)
# One difference: missing SAM values stay NA here. Your script fills them for
# Rab Dhuure with the mean of all its observed rounds, which includes the two
# test rounds (2021-1, 2021-7); here those transitions are simply skipped.
# Run:  Rscript make_sam_counts.R "path/to/Final_Clean_Dataset.csv"
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
src  <- if (length(args) >= 1) args[1] else
  "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Datasets/Final_Clean_Dataset.csv"

df <- read.csv(src, check.names = TRUE, fileEncoding = "UTF-8-BOM")   # "Population Under 5" -> Population.Under.5
df <- df[!((df$Year == 2016) | (df$Year == 2017 & df$Month == 1)), ]
df <- df[order(df$District, df$Year, df$Month), ]

rounds <- data.frame(Year  = c(2017, rep(2018:2021, each = 2)),
                     Month = c(7, rep(c(1, 7), 4)),
                     period = 1:9)
df <- merge(df, rounds, by = c("Year", "Month"))
stopifnot(all(table(df$District) == 9))

pop <- df$Population.Under.5
ref <- tapply(ifelse(!is.na(pop) & pop > 0, pop, NA), df$District, mean, na.rm = TRUE)

out <- data.frame(district = df$District,
                  period   = df$period,
                  P        = df$SAM,
                  pop_u5   = as.numeric(ref[df$District]))
out <- out[order(out$district, out$period), ]

dir.create("data", showWarnings = FALSE)
write.csv(out, "data/sam_counts.csv", row.names = FALSE)
cat(sprintf("Wrote data/sam_counts.csv: %d districts x 9 periods; %d missing P values (%s)\n",
            length(unique(out$district)), sum(is.na(out$P)),
            paste(unique(out$district[is.na(out$P)]), collapse = ", ")))
