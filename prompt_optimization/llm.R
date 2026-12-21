# =============================================================================
# llm.R  -  OpenRouter calls, elicitation, scoring of one prompt, revision.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- Spending ledger -----------------------------------------------------------
# The budget is PER RUN: the ledger lives in the run's folder, so earlier runs do not count.
# Every call is also appended to the global runs/costs_all.csv (for your records only).
ledger_file <- function() file.path(OUT_DIR, "costs.csv")
spent_usd <- function() if (file.exists(ledger_file())) sum(read.csv(ledger_file())$cost_usd) else 0

append_row <- function(row, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  new <- !file.exists(file)
  write.table(row, file, sep = ",", row.names = FALSE, col.names = new, append = !new)
}

record_cost <- function(purpose, model, usage, provider) {
  row <- data.frame(time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), purpose = purpose, model = model,
                    provider = provider %||% NA, input_tokens = usage$prompt_tokens %||% NA,
                    output_tokens = usage$completion_tokens %||% NA, cost_usd = usage$cost %||% 0)
  append_row(row, ledger_file())
  append_row(cbind(run = OUT_DIR, row), COSTS_ALL_FILE)
}

# ---- One model call ------------------------------------------------------------
call_llm <- function(prompt, model, max_tokens, purpose, web_search = FALSE, sources_file = NULL) {
  if (MODE == "dry_run") return(mock_llm(prompt, purpose))
  key <- Sys.getenv("OPENROUTER_API_KEY")
  if (!nzchar(key)) stop("No key. Add OPENROUTER_API_KEY=... to your .Renviron file and restart R.")
  if (spent_usd() >= BUDGET_USD)
    stop(sprintf("Budget reached: $%.2f spent of $%.2f. Raise BUDGET_USD to continue.", spent_usd(), BUDGET_USD))

  body <- list(model = model, max_tokens = max_tokens,
               messages = list(list(role = "user", content = prompt)))
  if (length(PROVIDER_ORDER)) body$provider <- list(order = as.list(PROVIDER_ORDER), allow_fallbacks = FALSE)
  if (web_search) body$tools <- list(list(type = "openrouter:web_search",
                                          parameters = list(max_uses = ELICITOR_MAX_SEARCHES)))
  resp <- request("https://openrouter.ai/api/v1/chat/completions") |>
    req_auth_bearer_token(key) |>
    req_body_json(body) |>
    req_timeout(TIMEOUT_SEC) |>
    req_error(body = function(r) tryCatch(resp_body_json(r)$error$message, error = function(e) NULL)) |>
    req_retry(max_tries = 3) |>
    req_perform() |>
    resp_body_json(simplifyVector = FALSE)
  if (!is.null(resp$error)) stop("OpenRouter: ", resp$error$message)
  record_cost(purpose, resp$model %||% model, resp$usage, resp$provider)   # recorded even if unusable
  ch <- resp$choices[[1]]
  if (identical(ch$finish_reason, "length")) stop("Reply cut off: raise the max tokens for '", purpose, "'.")
  if (!is.null(sources_file)) {   # web pages the model cited, for auditing
    urls <- unlist(lapply(ch$message$annotations, function(a) a$url_citation$url))
    write_text(paste(unique(urls), collapse = "\n"), sources_file)
  }
  ch$message$content %||% ""
}

# Find the first parseable JSON object in a reply (handles ```json fences and prose).
extract_json <- function(text) {
  starts <- gregexpr("{", text, fixed = TRUE)[[1]]
  ends   <- gregexpr("}", text, fixed = TRUE)[[1]]
  if (starts[1] < 0 || ends[1] < 0) return(NULL)
  last <- max(ends)
  for (s in head(starts, 20)) {
    obj <- tryCatch(fromJSON(substr(text, s, last), simplifyVector = FALSE), error = function(e) NULL)
    if (!is.null(obj)) return(obj)
  }
  NULL
}

# All 74 districts are used everywhere: the training transitions, in sorted district order.
setup_context <- function() {
  d <- load_data(DATA_FILE, max_period = N_TRAIN)        # training rounds only
  districts <- sort(unique(d$district))
  list(districts = districts, transitions = make_transitions(d)[districts])
}

# ---- Elicitation ----------------------------------------------------------------
validate_priors <- function(obj, districts) {
  if (is.null(obj) || is.null(obj$districts)) return(list(ok = FALSE, why = "no JSON with 'districts'"))
  got <- setNames(obj$districts, normalize_name(vapply(obj$districts, function(x) as.character(x$district %||% ""), "")))
  priors <- list()
  for (d in districts) {
    x <- got[[normalize_name(d)]]
    if (is.null(x)) return(list(ok = FALSE, why = paste("missing district", d)))
    pr <- list()
    for (par in PARS) {
      ab <- suppressWarnings(as.numeric(c(x[[par]]$a, x[[par]]$b)))
      if (length(ab) != 2 || any(!is.finite(ab)) || any(ab <= 0))
        return(list(ok = FALSE, why = paste("bad", par, "for", d)))
      pr[[par]] <- ab
    }
    pr$reasoning <- as.character(x$reasoning %||% "")
    priors[[d]] <- pr
  }
  list(ok = TRUE, priors = priors)
}

elicit_priors <- function(prompt_text, districts, label, sources_file) {
  for (attempt in seq_len(MAX_RETRIES)) {
    raw <- tryCatch(call_llm(prompt_text, ELICITOR_MODEL, ELICITOR_MAX_TOKENS, label,
                             web_search = TRUE, sources_file = sources_file),
                    error = function(e) { message("  call failed: ", conditionMessage(e)); NULL })
    if (is.null(raw)) next
    chk <- validate_priors(extract_json(raw), districts)
    if (chk$ok) return(list(priors = chk$priors, raw = raw))
    message("  output unusable (", chk$why, "); retrying")
  }
  stop("Elicitation failed ", MAX_RETRIES, " times; stopping. Run again to resume.")
}

# ---- Scoring one prompt (one elicitation) -----------------------------------------
# Elicit priors, fit Stan on the training transitions, bridge-sample every district.
# A finished evaluation (result.rds) is never redone; a finished elicitation (elicited.rds)
# is never paid for twice, even if the scoring step failed.
evaluate_prompt <- function(template, label, ctx) {
  dir <- file.path(OUT_DIR, "evals", label)
  saved <- file.path(dir, "result.rds")
  if (file.exists(saved)) return(readRDS(saved))      # already done: no new call, no new cost
  message(format(Sys.time(), "%H:%M:%S"), "  evaluating ", label)

  prompt_text <- strip_markers(template)
  n_words <- count_words(prompt_text)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  write_text(template, file.path(dir, "prompt_with_markers.md"))
  write_text(prompt_text, file.path(dir, "prompt_sent.md"))

  el_file <- file.path(dir, "elicited.rds")
  if (file.exists(el_file)) {
    el <- readRDS(el_file)
  } else {
    cost0 <- spent_usd(); t0 <- Sys.time()
    el <- elicit_priors(prompt_text, ctx$districts, label, file.path(dir, "sources.txt"))
    el$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    el$cost <- spent_usd() - cost0
    saveRDS(el, el_file)
  }
  write_text(el$raw, file.path(dir, "raw_response.txt"))
  priors <- lapply(el$priors, function(pr) pr[PARS])
  write_json(priors, file.path(dir, "priors.json"), digits = NA, pretty = TRUE)

  first <- identical(label, "calib_01") && !file.exists(file.path(OUT_DIR, "bridge_check.csv"))
  sc <- score_evaluation(ctx$transitions, lapply(priors, list), ctx$districts,
                         reasoning = lapply(el$priors, `[[`, "reasoning"), whole_check = first)
  if (first) {
    chk <- data.frame(label = label, per_district_total = sc$whole[["per_district_total"]],
                      whole_model = sc$whole[["whole_model"]])
    chk$difference <- chk$per_district_total - chk$whole_model
    write.csv(chk, file.path(OUT_DIR, "bridge_check.csv"), row.names = FALSE)
    if (abs(chk$difference) > 2)
      warning(sprintf("Bridge check: per-district total %.1f and whole-model %.1f differ by %.1f nats (> 2).",
                      chk$per_district_total, chk$whole_model, chk$difference), call. = FALSE)
  }
  fs <- cbind(label = label, n_words = n_words, elicit_minutes = el$minutes, elicit_cost_usd = el$cost,
              sc$fit_summary, misfit = sc$misfit)
  write.csv(sc$per_district, file.path(dir, "per_district.csv"), row.names = FALSE)
  write.csv(fs, file.path(dir, "fit_summary.csv"), row.names = FALSE)

  res <- list(label = label, dir = dir, misfit = sc$misfit, n_words = n_words,
              per_district = sc$per_district, fit_summary = fs)
  message(sprintf("    misfit %.1f nats | %d words | Stan %.1f min, max Rhat %.3f, %d divergences | bridge error up to %.2f%%",
                  res$misfit, n_words, fs$stan_minutes, fs$max_rhat, fs$divergences, fs$bridge_max_pct_error))
  if (MODE == "real") message(sprintf("    spent so far: $%.2f of $%.2f", spent_usd(), BUDGET_USD))
  saveRDS(res, saved)
  res
}

# ---- Revision ---------------------------------------------------------------------
has_term <- function(text, terms) {
  pat <- paste0("(^|[^A-Za-z0-9])(", paste(gsub("([.()+*?^$|\\[\\]{}\\\\])", "\\\\\\1", terms, perl = TRUE), collapse = "|"),
                ")($|[^A-Za-z0-9])")
  hits <- regmatches(text, gregexpr(pat, text, ignore.case = TRUE, perl = TRUE))[[1]]
  unique(trimws(gsub("^[^A-Za-z0-9]|[^A-Za-z0-9]$", "", hits)))
}

numbers_in <- function(x) regmatches(x, gregexpr("[0-9]+(\\.[0-9]+)?|%", x))[[1]]

violations <- function(text, districts, allowed_numbers) {
  c(has_term(text, c(FORBIDDEN_TERMS, VALUE_WORDS, districts, PLACE_NAMES)),
    setdiff(numbers_in(text), allowed_numbers))
}

fmt <- function(x) formatC(x, digits = 3, format = "g")

# Across all districts: median prior and posterior mean of each parameter, in how many the
# posterior mean is above the prior mean; then the N_WORST districts with the lowest logml_d, by name.
make_diagnostics <- function(ev) {
  per <- ev$per_district
  g <- vapply(PARS, function(par) {
    pm <- per[[paste0("prior_mean_", par)]]; qm <- per[[paste0("post_mean_", par)]]
    sprintf("- %s: median prior mean %s; median posterior mean %s; posterior mean above prior mean in %d of %d districts",
            par, fmt(median(pm)), fmt(median(qm)), sum(qm > pm), length(pm))
  }, "")
  w <- per[order(per$logml_d), ][seq_len(min(N_WORST, nrow(per))), ]
  rows <- sprintf("- %s: ln p(D|prior) = %.1f. p prior %s -> post %s; gamma prior %s -> post %s; omega prior %s -> post %s. Elicitor reasoning: %s",
                  w$district, w$logml_d, fmt(w$prior_mean_p), fmt(w$post_mean_p),
                  fmt(w$prior_mean_gamma), fmt(w$post_mean_gamma), fmt(w$prior_mean_omega), fmt(w$post_mean_omega),
                  substr(gsub("\\s+", " ", w$reasoning), 1, 400))
  paste(c("Parameters across districts (\"posterior\" = prior updated on the training data):", g, "",
          paste0("The ", nrow(w), " worst-fitting districts (lowest ln p(D|prior)):"), rows), collapse = "\n")
}

make_history_text <- function(history) {
  h <- tail(history[history$stage == "search", ], N_HISTORY)
  if (nrow(h) == 0) return("(none yet)")
  paste(sprintf("- %s: misfit %.1f nats, %d words - %s - %s", h$label, h$misfit, as.integer(h$n_words),
                ifelse(h$accepted, "ACCEPTED", "rejected"), h$change_summary), collapse = "\n")
}

# OPRO-style memory: the N_TOP_ATTEMPTS best attempts so far (lowest mean misfit), worst first, best last,
# each with label, misfit, number of runs, words and the FULL text of every editable block.
# candidates: list of list(label, template, evals): the starting prompt and every evaluated revision
# (accepted or not), as built in run_optimization.R.
make_top_attempts <- function(candidates, n_top = N_TOP_ATTEMPTS) {
  if (length(candidates) == 0 || n_top < 1) return("(none yet)")
  m <- vapply(candidates, function(c) mean(vapply(c$evals, `[[`, 0, "misfit")), 0)
  top <- rev(head(order(m), n_top))     # best first -> reversed: worst first, best last
  paste(vapply(top, function(i) {
    cand <- candidates[[i]]; ev <- cand$evals
    blocks <- get_blocks(cand$template)
    lab <- if (identical(cand$label, "starting")) "starting prompt" else cand$label
    head_line <- sprintf("### Attempt: %s - misfit %.1f nats (mean of %d run%s), %d words", lab, m[i], length(ev),
                         if (length(ev) == 1) "" else "s", as.integer(ev[[1]]$n_words))
    body <- vapply(names(blocks), function(n)
      sprintf("**Block `%s`:**\n\n%s", n, if (nzchar(blocks[[n]])) blocks[[n]] else "(empty)"), "")
    paste(c(head_line, body), collapse = "\n\n")
  }, ""), collapse = "\n\n")
}

# inc_runs: all evaluations of the current prompt; inc_eval: the one whose districts are shown.
build_reviser_prompt <- function(template, inc_eval, inc_runs, history, sigma, candidates = list()) {
  nms <- block_names(template)
  instr <- read_text(REVISER_FILE)
  fill <- list("{{SIGMA}}" = sprintf("%.0f nats", sigma),
               "{{BLOCK_NAMES}}" = paste(nms, collapse = ", "),
               "{{FORBIDDEN_TERMS}}" = paste(FORBIDDEN_TERMS, collapse = ", "),
               "{{PROMPT_WITH_MARKERS}}" = template,
               "{{CURRENT_SCORE}}" = sprintf("mean misfit %.1f nats over %d run%s; %d words",
                  mean(vapply(inc_runs, `[[`, 0, "misfit")), length(inc_runs), if (length(inc_runs) == 1) "" else "s",
                  as.integer(inc_eval$n_words)),
               "{{TOP_ATTEMPTS}}" = make_top_attempts(candidates),
               "{{HISTORY}}" = make_history_text(history),
               "{{DIAGNOSTICS}}" = make_diagnostics(inc_eval))
  for (k in names(fill)) instr <- replace_once(instr, k, fill[[k]])
  instr
}

revise_prompt <- function(template, inc_eval, inc_runs, history, ctx, label, allowed_numbers, sigma, candidates = list()) {
  rdir <- file.path(OUT_DIR, "reviser", label)
  saved <- file.path(rdir, "revision.rds")
  if (file.exists(saved)) return(readRDS(saved))
  nms <- block_names(template)
  instr <- build_reviser_prompt(template, inc_eval, inc_runs, history, sigma, candidates)
  dir.create(rdir, recursive = TRUE, showWarnings = FALSE)
  write_text(instr, file.path(rdir, "reviser_prompt.md"))

  feedback <- ""
  for (attempt in seq_len(MAX_RETRIES)) {
    raw <- tryCatch(call_llm(paste0(instr, feedback), REVISER_MODEL, REVISER_MAX_TOKENS, paste0("reviser_", label)),
                    error = function(e) { message("  reviser call failed: ", conditionMessage(e)); NULL })
    if (is.null(raw)) next
    write_text(raw, file.path(rdir, sprintf("reply_attempt%d.txt", attempt)))
    obj <- extract_json(raw); blocks <- obj$blocks
    if (is.null(blocks) || !setequal(names(blocks), nms) ||
        !all(vapply(blocks, function(b) is.character(b) && length(b) == 1, logical(1)))) {
      message("  reviser output unusable (wrong block names or format); retrying"); next
    }
    bad <- violations(paste(unlist(blocks), collapse = "\n"), ctx$districts, allowed_numbers)
    if (length(bad)) {
      message("  reviser broke a rule (", paste(bad, collapse = ", "), "); retrying")
      feedback <- paste0("\n\nYour previous answer was rejected because it used: ", paste(bad, collapse = ", "), ".")
      next
    }
    out <- list(template = set_blocks(template, blocks),
                change_summary = as.character(obj$change_summary %||% ""))
    saveRDS(out, saved)
    return(out)
  }
  NULL
}

# ---- Fake replies for the dry run ---------------------------------------------------
mock_llm <- function(prompt, purpose) {
  if (startsWith(purpose, "reviser")) {
    template <- sub("(?s).*## The current prompt \\(editable blocks marked\\)\n(.*)\n## Score of the current prompt.*",
                    "\\1", prompt, perl = TRUE)
    blocks <- lapply(get_blocks(template), function(b) {
      lines <- strsplit(b, "\n")[[1]]
      if (length(lines) > 2) paste(lines[-sample(length(lines), 1)], collapse = "\n") else b
    })
    return(as.character(toJSON(list(change_summary = "mock edit: dropped lines", blocks = blocks), auto_unbox = TRUE)))
  }
  line <- regmatches(prompt, regexpr("Here is a list of the districts: [^\n]*", prompt))
  ds <- trimws(strsplit(sub("^[^:]*: ", "", sub("\\.$", "", line)), ",")[[1]])
  mk <- function(mean, n) { m <- mean * exp(rnorm(1, 0, 0.3)); list(a = m * n, b = (1 - m) * n) }
  out <- lapply(ds, function(d) list(district = d, reasoning = "mock",
                                     p = mk(0.2, 50), gamma = mk(0.01, 1000), omega = mk(0.005, 1000)))
  as.character(toJSON(list(districts = out), auto_unbox = TRUE, digits = NA))
}
