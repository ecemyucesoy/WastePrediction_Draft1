# LLO-2, 8th and 9th point: RMSE per 1,000 and MAD per 1,000 under-5 children, each with a "relative to Naive" figure
# Columns: Naive (B), Hist. Average (B), Bayesian (= chatgpt_pooled).
#   RMSE per 1,000 = sqrt(mean(SE / Pop^2)) * 1000      MAD per 1,000 = median(|error| / Pop) * 1000
#   (the same formulas as RMSE_per1000 / MAD_per1000 in compute_cv_relative_scores() in no_pooling_LLM_informed_priors.R;
#    Pop = the district's reference under-5 population U_ref)
# Relative to Naive = the model's metric divided by Naive's metric at the same point (bars start at 1 = Naive).
# NB the district-wise geoP of the main figures is unchanged by dividing by population (Pop cancels in each district's ratio),
#    which is why the relative panels here are ratios of the aggregate metrics instead.
# Errors come from outputs/LLO2_CV_all_models_with_CRPS.csv, population from the dataset; nothing is typed in.

library(ggplot2)
library(dplyr)
library(readr)

BASE      <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors_popadj"
DATA_PATH <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Datasets/Final_Clean_Dataset.csv"
pop_ref <- if (exists("POP_REF_OVERRIDE")) POP_REF_OVERRIDE else "jul2021"   # "jul2021" or "pess": must match the main script run whose results you want
OUT_DIR   <- file.path(BASE, paste0("plots/presentation/LLO2_naive_histavg_bayesian_per1000__", pop_ref))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

ids    <- c("Naive", "HistAverage", "chatgpt_pooled")
labels <- c(Naive = "Naive\n(B)", HistAverage = "Hist. Average\n(B)", chatgpt_pooled = "Bayesian")
cols   <- c(Naive = "grey75", HistAverage = "grey88", chatgpt_pooled = "#1d4e7a")
points <- c("8th", "9th")

# ---- population: the fixed reference population U_ref_d the main script used ----
pop <- read.csv(file.path(BASE, paste0("outputs/model_input_data__", pop_ref, ".csv"))) %>% distinct(District, Pop = Pop_U5_ref)

a <- read_csv(file.path(BASE, paste0("outputs/LLO2_CV_all_models_with_CRPS__", pop_ref, ".csv")), show_col_types = FALSE) %>%
  filter(Model %in% ids, Point %in% points) %>%
  left_join(pop, by = "District")
stopifnot(!anyNA(a$Pop))

m <- a %>% group_by(Model, Point) %>%
  summarise(RMSE_per1000 = sqrt(mean(SqError / Pop^2)) * 1000,
            MAD_per1000  = median(AbsError / Pop) * 1000, .groups = "drop")

# if the main script has been rerun with the per-1000 columns, check that they agree
rs <- read_csv(file.path(BASE, paste0("outputs/LLO2_CV_relative_scores__", pop_ref, ".csv")), show_col_types = FALSE)
if ("RMSE_per1000" %in% names(rs)) {
  chk <- rs %>% filter(Model %in% ids, Point %in% points) %>% select(Model, Point, r1 = RMSE_per1000, m1 = MAD_per1000) %>%
    left_join(m, by = c("Model", "Point"))
  stopifnot(isTRUE(all.equal(chk$r1, chk$RMSE_per1000, tolerance = 1e-6)), isTRUE(all.equal(chk$m1, chk$MAD_per1000, tolerance = 1e-6)))
  message("Checked against the per-1000 columns in LLO2_CV_relative_scores.csv: identical.")
}

get_vals <- function(pt, col) m[[col]][match(paste(ids, pt), paste(m$Model, m$Point))]

make_plot <- function(pt, v, ylab, ref, digits) {
  d <- tibble(id = factor(ids, levels = ids), value = v) %>%
    mutate(ymin = pmin(ref, value), ymax = pmax(ref, value),
           label = formatC(value, format = "f", digits = digits, big.mark = ","))
  lims <- if (ref == 1) c(0.6, max(1.4, max(v) + 0.2)) else c(0, 1.12 * max(v))
  pad  <- diff(lims) * 0.015
  ggplot(d, aes(x = id)) +
    geom_rect(aes(xmin = as.numeric(id) - 0.38, xmax = as.numeric(id) + 0.38, ymin = ymin, ymax = ymax, fill = id)) +
    { if (ref == 1) geom_hline(yintercept = 1, colour = "grey30", linewidth = 0.4) } +
    geom_text(aes(y = ymax + pad, label = label), vjust = 0, size = 4.4, colour = "black") +
    scale_x_discrete(labels = labels[ids]) +
    scale_y_continuous(limits = lims, expand = expansion(mult = c(0, 0))) +
    scale_fill_manual(values = cols, guide = "none") +
    labs(x = paste0(pt, " point"), y = ylab) +
    theme_classic(base_size = 13) +
    theme(axis.title.x = element_text(face = "bold", size = 14, margin = margin(t = 10)),
          axis.title.y = element_text(size = 13), axis.text = element_text(colour = "black"),
          axis.ticks.x = element_blank())
}

specs <- list(
  RMSE_per1000 = list(col = "RMSE_per1000", name = "RMSE per 1,000 children", short = "RMSE per 1,000"),
  MAD_per1000  = list(col = "MAD_per1000",  name = "MAD per 1,000 children",  short = "MAD per 1,000"))

for (pt in points) for (nm in names(specs)) {
  s <- specs[[nm]]
  v <- get_vals(pt, s$col)
  f1 <- file.path(OUT_DIR, sprintf("LLO2_%s_%s.png", pt, nm))
  f2 <- file.path(OUT_DIR, sprintf("LLO2_%s_Rel_%s.png", pt, nm))
  ggplot2::ggsave(f1, make_plot(pt, v, s$name, 0, 1), width = 5, height = 4.6, dpi = 300, type = "cairo")
  ggplot2::ggsave(f2, make_plot(pt, v / v[1], paste0("Relative ", s$short, " w.r.t. Naive"), 1, 2), width = 5, height = 4.6, dpi = 300, type = "cairo")
  message("Saved: ", basename(f1), " and ", basename(f2))
}
print(as.data.frame(m %>% mutate(across(where(is.numeric), ~ round(.x, 2)))))
