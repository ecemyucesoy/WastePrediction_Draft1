# LLO-2, 8th and 9th point: one figure per point and per metric (vertical bars, value above each bar)
# Models: Naive (benchmark), Hist. Average (benchmark), ChatGPT pooled (vertical pool = "chatgpt_pooled")
# Metrics: RMSE, relative RMSE w.r.t. Naive, MAD, relative MAD w.r.t. Naive
# Relative = geometric mean over districts of the district RMSE (MAD) divided by the Naive one; bars start at 1 (= Naive).
# Everything is read from outputs/ (written by no_pooling_LLM_informed_priors.R), nothing is typed in.

library(ggplot2)
library(dplyr)
library(readr)

BASE    <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors_popadj"
pop_ref <- if (exists("POP_REF_OVERRIDE")) POP_REF_OVERRIDE else "jul2021"   # "jul2021" or "pess": must match the main script run whose results you want
OUT_DIR <- file.path(BASE, paste0("plots/presentation/LLO2_naive_histavg_bayesian_by_point__", pop_ref))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

ids    <- c("Naive", "HistAverage", "chatgpt_pooled")
labels <- c(Naive = "Naive\n(B)", HistAverage = "Hist. Average\n(B)", chatgpt_pooled = "Bayesian")
cols   <- c(Naive = "grey75", HistAverage = "grey88", chatgpt_pooled = "#1d4e7a")
points <- c("8th", "9th")

summ <- read_csv(file.path(BASE, paste0("outputs/LLO2_CV_summary_by_model__", pop_ref, ".csv")), show_col_types = FALSE)
rel  <- read_csv(file.path(BASE, paste0("outputs/LLO2_CV_relative_scores__", pop_ref, ".csv")),  show_col_types = FALSE)

# value of one metric for the three models at one point (NA where the model has no such score, e.g. CRPS for Naive)
get_vals <- function(pt, src, col) {
  d <- get(src) |> filter(Model %in% ids, Point == pt) |> select(Model, value = all_of(col))
  d$value[match(ids, d$Model)]
}

metrics <- list(
  RMSE      = list(src = "summ", col = "RMSE",                          ylab = "RMSE",          ref = 0, digits = 0),
  Rel_RMSE  = list(src = "rel",  col = "RelRMSE_geomean_vsPersistence", ylab = "Relative RMSE w.r.t. Naive", ref = 1, digits = 2),
  MAD       = list(src = "summ", col = "MAD",                           ylab = "MAD",           ref = 0, digits = 0),
  Rel_MAD   = list(src = "rel",  col = "RelMAD_geomean_vsPersistence",  ylab = "Relative MAD w.r.t. Naive",  ref = 1, digits = 2)
)

make_plot <- function(pt, m) {
  v <- get_vals(pt, m$src, m$col)
  d <- tibble(id = factor(ids, levels = ids), value = v) |>
    mutate(ymin = pmin(m$ref, value), ymax = pmax(m$ref, value),
           label = ifelse(is.na(value), "n/a", formatC(value, format = "f", digits = m$digits, big.mark = ",")),
           ylab_pos = ifelse(is.na(value), m$ref, ymax))
  if (m$ref == 1) { lims <- c(0.6, max(1.4, max(v, na.rm = TRUE) + 0.2)) } else { lims <- c(0, 1.12 * max(v, na.rm = TRUE)) }
  pad <- diff(lims) * 0.015

  ggplot(d, aes(x = id)) +
    geom_rect(aes(xmin = as.numeric(id) - 0.38, xmax = as.numeric(id) + 0.38,
                  ymin = ymin, ymax = ymax, fill = id), na.rm = TRUE) +
    { if (m$ref == 1) geom_hline(yintercept = 1, colour = "grey30", linewidth = 0.4) } +
    geom_text(aes(y = ylab_pos + pad, label = label), vjust = 0, size = 4.4, colour = "black") +
    scale_x_discrete(labels = labels[ids]) +
    scale_y_continuous(limits = lims, expand = expansion(mult = c(0, 0))) +
    scale_fill_manual(values = cols, guide = "none") +
    labs(x = paste0(pt, " point"), y = m$ylab) +
    theme_classic(base_size = 13) +
    theme(axis.title.x = element_text(face = "bold", size = 14, margin = margin(t = 10)),
          axis.title.y = element_text(size = 13),
          axis.text = element_text(colour = "black"),
          axis.ticks.x = element_blank())
}

for (pt in points) for (nm in names(metrics)) {
  f <- file.path(OUT_DIR, sprintf("LLO2_%s_%s.png", pt, nm))
  ggplot2::ggsave(f, make_plot(pt, metrics[[nm]]), width = 5, height = 4.6, dpi = 300, type = "cairo")
  message("Saved: ", f)
}
