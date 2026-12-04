# =============================================================================
# run_optimization.R  -  the training loop. Run with:  Rscript run_optimization.R
# If it stops (crash, lost connection, you press Ctrl-C), run it again: it
# resumes from the last saved state in OUT_DIR/state.rds.
# It only ever reads periods 1..N_TRAIN. The test periods are never loaded.
# =============================================================================

source("config.R")
source("functions.R")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
state_file <- file.path(OUT_DIR, "state.rds")
ctx <- setup_context(max_period = N_TRAIN)
message(sprintf("%d districts; %d training transitions; tokenizer V = %d (%.2f nats per token)",
                length(ctx$districts), sum(sapply(ctx$transitions, nrow)),
                ctx$tok$V, log(ctx$tok$V + 1)))

METRIC_COLS <- c(paste0("onestep_", c("RMSE", "MAE", "MAD", "MAPE", "CRPS", "wRMSE_pop",
                                       "bias_pred_over_obs", "mean_log_pred")),
                 paste0("fit_", c("RMSE", "MAE", "MAD", "MAPE", "CRPS", "wRMSE_pop", "bias_pred_over_obs")))
history_row <- function(ev, accepted, change_summary, candidate_id) {
  cbind(data.frame(label = ev$label, candidate_id = candidate_id, score = ev$score, misfit = ev$misfit,
                   penalty = ev$penalty, n_tokens = ev$n_tokens, min_ess = ev$min_ess,
                   accepted = accepted, change_summary = change_summary, stringsAsFactors = FALSE),
        as.data.frame(ev[METRIC_COLS]))
}
save_state <- function(state) {
  saveRDS(state, state_file)
  write.csv(state$history, file.path(OUT_DIR, "history.csv"), row.names = FALSE)
}

# ---- STEP 1: noise calibration (starting prompt scored N_CALIB times) -------
if (file.exists(state_file)) {
  state <- readRDS(state_file)
  message("Resuming from ", state_file, " (stage: ", state$stage, ")")
} else {
  template0 <- read_text(PROMPT_FILE)
  calib <- lapply(seq_len(N_CALIB), function(r) evaluate_prompt(template0, sprintf("calib_%02d", r), ctx))
  scores <- vapply(calib, function(e) e$score, numeric(1))
  rep_i  <- which.min(abs(scores - mean(scores)))       # most typical run, used for diagnostics
  state <- list(
    stage = "loop", iter = 0, no_improve = 0,
    sd_noise = sd(scores),
    candidates = list(list(id = 1, template = template0, scores = scores,
                           dirs = vapply(calib, function(e) e$dir, ""))),
    incumbent_id = 1,
    incumbent_eval = calib[[rep_i]],
    history = do.call(rbind, lapply(calib, history_row, accepted = TRUE,
                                    change_summary = "starting prompt", candidate_id = 1))
  )
  save_state(state)
  message(sprintf("Calibration: mean score %.1f, SD %.2f", mean(scores), state$sd_noise))
}

# ---- STEP 2: revise -> evaluate -> accept or reject, until the stopping rule --
while (state$stage == "loop") {
  state$iter <- state$iter + 1
  inc <- state$candidates[[state$incumbent_id]]
  rev <- revise_prompt(inc$template, state$incumbent_eval, state$history, ctx,
                       sprintf("iter_%03d", state$iter))
  if (is.null(rev)) {
    message("Reviser failed ", MAX_RETRIES, " times; counting this iteration as no improvement.")
    state$no_improve <- state$no_improve + 1
  } else {
    ev <- evaluate_prompt(rev$template, sprintf("iter_%03d", state$iter), ctx)
    # Accept only if better than the incumbent by more than 2 standard errors of
    # the difference (one new run vs the mean of the incumbent's runs).
    threshold <- 2 * state$sd_noise * sqrt(1 + 1 / length(inc$scores))
    accepted  <- ev$score < mean(inc$scores) - threshold
    new_id <- length(state$candidates) + 1
    state$candidates[[new_id]] <- list(id = new_id, template = rev$template,
                                       scores = ev$score, dirs = ev$dir)
    state$history <- rbind(state$history, history_row(ev, accepted, rev$change_summary, new_id))
    message(sprintf("    %s (needed < %.1f)", if (accepted) "ACCEPTED" else "rejected",
                    mean(inc$scores) - threshold))
    if (accepted) {
      state$incumbent_id <- new_id; state$incumbent_eval <- ev; state$no_improve <- 0
    } else {
      state$no_improve <- state$no_improve + 1
    }
  }
  if (state$no_improve >= PATIENCE || state$iter >= T_MAX) {
    state$stage <- "final"
    message("Stopping search after ", state$iter, " revisions (",
            if (state$no_improve >= PATIENCE) "no improvement" else "reached T_MAX", ").")
  }
  save_state(state)
}

# ---- STEP 3: re-score the best few prompts and pick the final one -------------
if (state$stage == "final") {
  if (is.null(state$final_ids)) {
    means <- vapply(state$candidates, function(c) mean(c$scores), numeric(1))
    state$final_ids <- order(means)[seq_len(min(N_FINAL_TOP, length(means)))]
    state$final_done <- 0
    save_state(state)
  }
  jobs <- expand.grid(rep = seq_len(N_FINAL_REPS), k = seq_along(state$final_ids))
  while (state$final_done < nrow(jobs)) {
    j  <- state$final_done + 1
    id <- state$final_ids[jobs$k[j]]
    ev <- evaluate_prompt(state$candidates[[id]]$template,
                          sprintf("final_cand%03d_rep%02d", id, jobs$rep[j]), ctx)
    state$candidates[[id]]$scores <- c(state$candidates[[id]]$scores, ev$score)
    state$candidates[[id]]$dirs   <- c(state$candidates[[id]]$dirs, ev$dir)
    state$history <- rbind(state$history, history_row(ev, NA, "final re-scoring", id))
    state$final_done <- j
    save_state(state)
  }
  means <- vapply(state$final_ids, function(id) mean(state$candidates[[id]]$scores), numeric(1))
  best  <- state$candidates[[state$final_ids[which.min(means)]]]
  write_text(best$template, file.path(OUT_DIR, "final_prompt_with_markers.md"))
  write_text(strip_markers(best$template), file.path(OUT_DIR, "final_prompt.md"))
  write_json(list(candidate_id = best$id, mean_score = mean(best$scores), sd_score = sd(best$scores),
                  n_runs = length(best$scores), eval_dirs = best$dirs,
                  starting_prompt_dirs = state$candidates[[1]]$dirs,
                  finalists = lapply(state$final_ids, function(id) list(
                    candidate_id = id, mean_score = mean(state$candidates[[id]]$scores),
                    n_runs = length(state$candidates[[id]]$scores)))),
             file.path(OUT_DIR, "final_choice.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
  state$stage <- "finished"
  save_state(state)
  message(sprintf("Final prompt: candidate %d, mean score %.1f over %d runs. Saved in %s",
                  best$id, mean(best$scores), length(best$scores), OUT_DIR))
}
if (state$stage == "finished") message("Done. Next: Rscript evaluate_test.R")
