# =============================================================================
# opro_preview.R  -  builds the reviser prompt that iter_010 WOULD have seen with the OPRO-style
# top attempts, from the existing runs/pilot_v2 results. No LLM call, no Stan, read-only on pilot_v2.
# Output: opro_preview_reviser_prompt.md
# =============================================================================
source("config.R"); source("functions.R"); source("scoring.R"); source("llm.R")

RUN <- file.path("runs", "pilot_v2"); UPTO <- 9      # state after iter_009
hist_all <- read.csv(file.path(RUN, "history.csv"), stringsAsFactors = FALSE)
history <- hist_all[hist_all$stage == "calibration" | (hist_all$stage == "search" &
             as.integer(sub("iter_", "", hist_all$label)) <= UPTO), ]
sigma <- hist_all$sigma[1]
ld <- function(label) readRDS(file.path(RUN, "evals", label, "result.rds"))
tmpl <- function(label) read_text(file.path(RUN, "evals", label, "prompt_with_markers.md"))

calib <- lapply(sprintf("calib_%02d", seq_len(N_CALIB)), ld)
m_calib <- vapply(calib, `[[`, 0, "misfit")
typical <- calib[[which.min(abs(m_calib - mean(m_calib)))]]
candidates <- list(list(id = 1, template = read_text(PROMPT_FILE), evals = calib, accepted = TRUE, label = "starting"))
incumbent <- 1; inc_eval <- typical
for (it in seq_len(UPTO)) {
  lab <- sprintf("iter_%03d", it); ev <- ld(lab)
  acc <- hist_all$accepted[hist_all$label == lab]
  candidates[[length(candidates) + 1]] <- list(id = length(candidates) + 1, template = tmpl(lab),
                                               evals = list(ev), accepted = acc, label = lab)
  if (acc) { incumbent <- length(candidates); inc_eval <- ev }
}
inc <- candidates[[incumbent]]
txt <- build_reviser_prompt(inc$template, inc_eval, inc$evals, history, sigma, candidates)
write_text(txt, "opro_preview_reviser_prompt.md")
cat("Incumbent:", inc$label, "\n")
cat(make_top_attempts(candidates), "\n")
