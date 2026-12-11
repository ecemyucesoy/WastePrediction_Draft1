# Map of expected K (binned fill, same bins and colours as the K_expected maps) with a dot per district for the
# width of its 95% credible interval (upper - lower), binned green -> red.
# Input: outputs/K_expected_CI_<model>.csv (written by k_expected_ci.R). Output: plots/K_expected_CI_map_<model>.jpg

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(sf); library(readr) })

PROJECT_DIR    <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/Draft 1/no_pooling_LLM_informed_priors_popadj"
SHAPEFILE_PATH <- "C:/Users/ecemy/OneDrive - INSEAD/Desktop/Waste prediction/Code/SOM_adm_2015_July/SOM_adm2.shp"
MODEL_ID       <- "chatgpt_pooled"
setwd(PROJECT_DIR)
pop_ref <- if (exists("POP_REF_OVERRIDE")) POP_REF_OVERRIDE else "jul2021"   # "jul2021" or "pess": must match the main script run whose results you want

# CI-width bins (width = upper95 - lower95 of K); the observed widths run from about 1.3 to 2.7
w_breaks <- c(0, 1.5, 2.0, 2.5, Inf)       # the first and last bin are open; their labels use the observed min / max width
w_dot_cols <- c("#2e9e4f", "#f2d12e", "#f28c28", "#d7301f")

# K bins 0.25 wide (the K_expected maps in no_pooling_LLM_informed_priors.R use 0.5)
K_STEP       <- 0.25
k_bin_breaks <- c(seq(0, 5, by = K_STEP), Inf)
k_bin_labels <- c(paste0(sprintf("%.2f", seq(0, 5 - K_STEP, by = K_STEP)), "\u2013", sprintf("%.2f", seq(K_STEP, 5, by = K_STEP))), ">=5")

district_name_mapping <- c(
  "Adan Yabaal" = "Aadan", "Afgooye" = "Afgooye", "Afmadow" = "Afmadow",
  "Baardheere" = "Baar-Dheere", "Badhaadhe" = "Badhaadhe", "Baki" = "Baki",
  "Balcad" = "Balcad", "Banadir" = "Mogadisho", "Bandarbeyla" = "Bander-Beyla",
  "Baraawe" = "Baraawe", "Baydhaba" = "Baydhabo", "Belet Weyne" = "Beled Weyn",
  "Belet Xaawo" = "Beled Xaawo", "Berbera" = "Berbera", "Borama" = "Boorama",
  "Bossaso" = "Bosaaso", "Bu'aale" = "Bu'aale", "Bulo Burto" = "Buulo Burdo",
  "Burco" = "Burao", "Burtinle" = "Burtinle", "Buuhoodle" = "Buuhoodle",
  "Buur Hakaba" = "Buur Xakaba", "Cabudwaaq" = "Caabudwaaq", "Cadaado" = "Cadaado",
  "Cadale" = "Cadale", "Caluula" = "Calawla", "Caynabo" = "Caynabo",
  "Ceel Afweyn" = "Ceel-Afwein", "Ceel Barde" = "Ceel Barde", "Ceel Buur" = "Ceel Buur",
  "Ceel Dheere" = "Ceel Dheer", "Ceel Waaq" = "Ceel Waaq", "Ceerigaabo" = "Ceerigaabo",
  "Dhuusamarreeb" = "Dhuusamareeb", "Diinsoor" = "Diinsoor", "Doolow" = "Dolow",
  "Eyl" = "Eyl", "Gaalkacyo" = "Gaalkacayo", "Galdogob" = "Goldogob",
  "Garbahaarey" = "Garbahaaray", "Garoowe" = "Garoowe", "Gebiley" = "Gabiley",
  "Hargeysa" = "Hargeysa", "Hobyo" = "Hobyo", "Iskushuban" = "Iskushuban",
  "Jalalaqsi" = "Jalalaqsi", "Jamaame" = "Jamaame", "Jariiban" = "Jariiban",
  "Jilib" = "Jilib", "Jowhar" = "Jawhar", "Kismaayo" = "Kismaayo",
  "Kurtunwaarey" = "Kuntuwaaray", "Laas Caanood" = "Lascaanod", "Laasqoray" = "Badhan",
  "Lughaye" = "Lughaya", "Luuq" = "Luuk", "Marka" = "Marka", "Owdweyne" = "Oodweyne",
  "Qandala" = "Qandala", "Qansax Dheere" = "Qansax Dheere", "Qardho" = "Qardho",
  "Qoryooley" = "Qoryooley", "Saakow" = "Saakow", "Sablaale" = "Sablale",
  "Sheikh" = "Sheekh", "Taleex" = "Taleex", "Tayeeglow" = "Tiyeeglow",
  "Waajid" = "Wajid", "Wanla Weyn" = "Wanla Weyn", "Xarardheere" = "Xarardheere",
  "Xudun" = "Xudun", "Xudur" = "Xudur", "Zeylac" = "Zeylac", "Rab Dhuure" = "Rab Dhuure")
name_map <- tibble(District = names(district_name_mapping), Shapefile_District_Name = unname(district_name_mapping))

k <- read_csv(file.path("outputs", paste0("K_expected_CI_", MODEL_ID, "__", pop_ref, ".csv")), show_col_types = FALSE) %>%
  filter(!startsWith(District, "OVERALL")) %>%
  mutate(K_expected = mean, ci_width = upper95 - lower95,
         K_bin = factor(cut(K_expected, k_bin_breaks, labels = k_bin_labels, right = FALSE, include.lowest = TRUE), levels = k_bin_labels)) %>%
  left_join(name_map, by = "District")

# CI-width bins: bin limits in parentheses; the first and last bin run from the smallest / to the largest observed width
w_lo <- floor(min(k$ci_width) * 100) / 100;  w_hi <- ceiling(max(k$ci_width) * 100) / 100
w_ends   <- c(w_lo, w_breaks[2:4], w_hi)
w_labels <- sprintf("(%.2f – %.2f)", head(w_ends, -1), tail(w_ends, -1))
w_colors <- setNames(w_dot_cols, w_labels)
k$W_bin  <- factor(cut(k$ci_width, w_breaks, labels = w_labels, right = FALSE), levels = w_labels)

# only the K bins that occur are shown; the green ramp is spread over those bins alone (light -> dark, skipping the
# palest step) so neighbouring bins are easy to tell apart
k_used       <- levels(droplevels(k$K_bin))
k_map_colors <- setNames(rev(grDevices::hcl.colors(length(k_used) + 1, "YlGn"))[-1], k_used)

# what one K bin means in people: burden = SAM x (1 + K), so a K step of 0.25 = 0.25 x the district's mean prevalent SAM cases extra children
sam_avg   <- mean(k$SAM_mean)
k_note    <- sprintf("One K bin (%.2f) = %.2f x mean prevalent SAM cases = extra children in the annual burden: about %s for the average district (mean prevalent SAM cases %s); %s to %s across districts.",
                     K_STEP, K_STEP, format(round(K_STEP * sam_avg, -1), big.mark = ","), format(round(sam_avg), big.mark = ","),
                     format(round(K_STEP * min(k$SAM_mean), -1), big.mark = ","), format(round(K_STEP * max(k$SAM_mean), -2), big.mark = ","))

somalia_map <- st_read(SHAPEFILE_PATH, quiet = TRUE) %>% rename(Shapefile_District_Name = NAME_2)
unmapped <- anti_join(k, somalia_map %>% st_drop_geometry(), by = "Shapefile_District_Name")
if (nrow(unmapped)) message("No shapefile match for: ", paste(unmapped$District, collapse = ", "))

map_k <- somalia_map %>% inner_join(k, by = "Shapefile_District_Name")
dots  <- suppressWarnings(st_point_on_surface(map_k))      # a point guaranteed to lie inside each district

# SHOW_CI_DOTS = TRUE adds a dot per district for the width of its 95% CI; FALSE gives the expected-K map alone
SHOW_CI_DOTS <- FALSE

p <- ggplot() +
  geom_sf(data = map_k, aes(fill = K_bin), colour = "black", linewidth = 0.1) +
  scale_fill_manual(name = "K (expected)", values = k_map_colors, limits = k_used, breaks = k_used, na.value = "grey80") +
  theme_minimal() +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(), panel.grid = element_blank(),
        plot.caption = element_text(hjust = 0, size = 9), plot.caption.position = "plot")
if (SHOW_CI_DOTS) {
  p <- p +
    geom_sf(data = dots, colour = "black", size = 2.9, shape = 19) +                     # outline of the dot
    geom_sf(data = dots, aes(colour = W_bin), size = 2.1, shape = 19) +
    scale_colour_manual(name = "Width of the\n95% CI of K", values = w_colors, limits = w_labels, drop = FALSE) +
    guides(fill = guide_legend(order = 1), colour = guide_legend(order = 2, override.aes = list(size = 3))) +
    labs(title = "Expected K per district and the width of its 95% credible interval",
         subtitle = "Fill = expected K; dot = width of the 95% CI (upper - lower)",
         caption  = paste(strwrap(k_note, 120), collapse = "\n"))
} else {
  p <- p + labs(title = "Expected K per district", caption = paste(strwrap(k_note, 120), collapse = "\n"))
}

dir.create("plots", showWarnings = FALSE)
out <- file.path("plots", paste0(if (SHOW_CI_DOTS) "K_expected_CI_map_" else "K_expected_map_binned_", MODEL_ID, "__", pop_ref, ".jpg"))
ggplot2::ggsave(out, p, width = 10, height = 8, dpi = 300)
message("Saved: ", out)
print(table(k$W_bin))
