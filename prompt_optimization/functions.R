# =============================================================================
# functions.R  -  helper functions. You should not need to edit this file,
# EXCEPT transition_moments() if your R model differs from the equations
# written in the prompt (Step 2).
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(httr2)
})

# ---- Small utilities ---------------------------------------------------------

logsumexp <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

read_text  <- function(path) paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
write_text <- function(text, path) {   # raw UTF-8 bytes: no re-encoding by the locale
  writeBin(charToRaw(paste0(enc2utf8(text), "\n")), path)
}

# Literal (non-regex) replacement of the first occurrence of `placeholder`.
replace_once <- function(text, placeholder, value) {
  pos <- regexpr(placeholder, text, fixed = TRUE)
  if (pos < 0) stop("Placeholder not found: ", placeholder)
  paste0(substr(text, 1, pos - 1), value,
         substr(text, pos + attr(pos, "match.length"), nchar(text)))
}

normalize_name <- function(x) gsub("[^a-z0-9]", "", tolower(x))

# ---- Editable blocks in the prompt -------------------------------------------
# A block is the text between <!-- EDITABLE:name --> and <!-- /EDITABLE:name -->.

open_tag  <- function(n) paste0("<!-- EDITABLE:", n, " -->")
close_tag <- function(n) paste0("<!-- /EDITABLE:", n, " -->")

block_names <- function(template) {
  m <- regmatches(template, gregexpr("<!-- EDITABLE:[A-Za-z0-9_]+ -->", template))[[1]]
  sub("<!-- EDITABLE:([A-Za-z0-9_]+) -->", "\\1", m)
}

block_span <- function(template, n) {
  s <- regexpr(open_tag(n), template, fixed = TRUE)
  e <- regexpr(close_tag(n), template, fixed = TRUE)
  if (s < 0 || e < 0 || e < s) stop("Malformed editable block: ", n)
  c(inner_start = s + nchar(open_tag(n)), inner_end = e - 1)
}

get_blocks <- function(template) {
  nms <- block_names(template)
  setNames(lapply(nms, function(n) {
    sp <- block_span(template, n)
    trimws(substr(template, sp[["inner_start"]], sp[["inner_end"]]))
  }), nms)
}

set_blocks <- function(template, blocks) {
  for (n in names(blocks)) {
    sp <- block_span(template, n)
    template <- paste0(substr(template, 1, sp[["inner_start"]] - 1), "\n",
                       trimws(blocks[[n]]), "\n",
                       substr(template, sp[["inner_end"]] + 1, nchar(template)))
  }
  template
}

# The text actually sent to the elicitor: markers removed.
strip_markers <- function(template) {
  x <- gsub("<!-- /?EDITABLE:[A-Za-z0-9_]+ -->\n?", "", template)
  gsub("\n{3,}", "\n\n", x)
}

# ---- Complexity penalty --------------------------------------------------------

make_tokenizer <- function(encoding_name) {
  if (identical(encoding_name, "MOCK")) {
    return(list(count = function(x) length(strsplit(trimws(x), "\\s+")[[1]]), V = 50257L))
  }
  if (!reticulate::py_module_available("tiktoken")) {
    # Newer reticulate versions can set up Python and install tiktoken by themselves.
    try(reticulate::py_require("tiktoken"), silent = TRUE)
  }
  tk  <- tryCatch(reticulate::import("tiktoken"), error = function(e)
    stop("Python package 'tiktoken' not found. In R run:  install.packages('reticulate'); ",
         "reticulate::py_install('tiktoken')   then restart R.", call. = FALSE))
  enc <- tk$get_encoding(encoding_name)
  list(count = function(x) length(enc$encode(x, disallowed_special = reticulate::tuple())),
       V = as.integer(enc$n_vocab))
}

# -ln Q(p) for the uniform code over V tokens plus an end symbol (a proper prior).
penalty_nats <- function(n_tokens, V) (n_tokens + 1) * log(V + 1)

# ---- Data ---------------------------------------------------------------------

load_data <- function(path, max_period) {
  d <- read.csv(path, stringsAsFactors = FALSE)
  req <- c("district", "period", "P", "pop_u5")
  if (!all(req %in% names(d))) stop("Data file needs columns: ", paste(req, collapse = ", "))
  d <- d[d$period <= max_period, req]
  d[order(d$district, d$period), ]
}

# Likelihood terms per district, as in the Stan model:
#  * the first observation, whose previous value is the latent P0 (from_P0 = TRUE);
#  * every later observation whose previous period is also observed.
# A transition next to a missing value (NA) is skipped.
make_transitions <- function(d) {
  lapply(split(d, d$district), function(x) {
    x <- x[order(x$period), ]
    x <- x[!is.na(x$P), ]
    first <- data.frame(period = x$period[1], P_t = x$P[1], P_prev = NA_real_,
                        pop = x$pop_u5[1], from_P0 = TRUE)
    i <- which(diff(x$period) == 1) + 1
    rest <- data.frame(period = x$period[i], P_t = x$P[i], P_prev = x$P[i - 1],
                       pop = x$pop_u5[i], from_P0 = rep(FALSE, length(i)))
    rbind(first, rest)
  })
}

# ---- The model: same as no_pooling_LLM_informed_priors_monthly.stan ----------
# P_t | P_{t-6} ~ Normal(mu, v), vectorised over parameter draws.
# pop is the fixed reference population pop_u5_ref of the district.
#   beta1 = (1-p)^6,  beta0 = gamma * pop * sum_{s=1..6} (1-p)^(6-s)
#   v = pi_old(1-pi_old) P_prev + sum_s [ gamma*pop*pi_s(1-pi_s) + (omega*pop)^2 pi_s^2 ]
transition_moments <- function(P_prev, pop, p, gamma, omega) {
  q      <- 1 - p
  pi_old <- q^6
  Qk     <- outer(q, 0:5, `^`)             # pi_s for s = 6..1 (exponents 0..5)
  mu <- gamma * pop * rowSums(Qk) + pi_old * P_prev
  v  <- pi_old * (1 - pi_old) * P_prev +
        gamma * pop * rowSums(Qk * (1 - Qk)) +
        (omega * pop)^2 * rowSums(Qk^2)
  list(mu = mu, sd = sqrt(v))
}

transition_loglik <- function(P_t, P_prev, pop, p, gamma, omega) {
  m <- transition_moments(P_prev, pop, p, gamma, omega)
  dnorm(P_t, m$mu, m$sd, log = TRUE)
}

# ---- Marginal likelihood by defensive importance sampling ---------------------
# Target: ln p(D | prior) = ln of the integral of likelihood x prior over
# (p, gamma, omega, P0), where P0 is the latent value before the first
# observation, with the same fixed prior as in the Stan model
# (P0 ~ lognormal(P0_MEANLOG, P0_SDLOG)).
# We work on z = (logit p, logit gamma, logit omega, log P0).
#   Locate:  find the posterior mode numerically and its curvature (Laplace
#            approximation), then refine with a few rounds of weighted draws.
#   Final:   M_DRAWS draws from the mixture
#              q(z) = IS_DEFENSIVE * prior(z) + (1 - IS_DEFENSIVE) * t_df(z; mean, IS_INFLATE * cov),
#           and the estimate is  mean[ likelihood(z) * prior(z) / q(z) ].
# This is an unbiased estimate of the same marginal likelihood as plain prior
# sampling, with much smaller variance when the likelihood is concentrated.
# Because q always contains the prior, prior(z)/q(z) <= 1/IS_DEFENSIVE, so the
# weights are bounded. The tuning constants change only the precision of the
# estimate, never the quantity being estimated.
# Each district uses a fixed seed, so every prompt is scored with the same
# underlying random numbers (common random numbers).

PARS <- c("p", "gamma", "omega")

rowLogSumExp <- function(A) { m <- apply(A, 1, max); m + log(rowSums(exp(A - m))) }

# Log prior density of z, for an equal mixture of K prior sets (P0 prior is shared).
prior_logdens_z <- function(Z, prior_sets) {
  comp <- sapply(prior_sets, function(pr) {
    s <- 0
    for (k in 1:3) {
      a <- pr[[PARS[k]]][1]; b <- pr[[PARS[k]]][2]
      # Beta density times the Jacobian theta(1-theta) of the logit transform
      s <- s + a * plogis(Z[, k], log.p = TRUE) + b * plogis(-Z[, k], log.p = TRUE) - lbeta(a, b)
    }
    s
  })
  comp <- matrix(comp, nrow = nrow(Z))
  rowLogSumExp(comp) - log(length(prior_sets)) + dnorm(Z[, 4], P0_MEANLOG, P0_SDLOG, log = TRUE)
}

sample_prior_z <- function(U, prior_sets) {
  comp <- rep_len(seq_along(prior_sets), nrow(U))
  eps <- 1e-12
  Z <- sapply(1:3, function(k) {
    a <- vapply(prior_sets, function(pr) pr[[PARS[k]]][1], numeric(1))[comp]
    b <- vapply(prior_sets, function(pr) pr[[PARS[k]]][2], numeric(1))[comp]
    qlogis(pmin(pmax(qbeta(U[, k], a, b), eps), 1 - eps))
  })
  cbind(matrix(Z, ncol = 3), qnorm(U[, 4], P0_MEANLOG, P0_SDLOG))
}

theta_from_z <- function(Z) {
  eps <- 1e-12
  th <- pmin(pmax(plogis(Z[, 1:3, drop = FALSE]), eps), 1 - eps)
  list(p = th[, 1], gamma = th[, 2], omega = th[, 3], P0 = exp(Z[, 4]))
}

# M x n matrix: log-likelihood of each observation (column) at each draw (row).
loglik_terms_z <- function(tr, Z) {
  th <- theta_from_z(Z)
  L <- matrix(0, nrow(Z), nrow(tr))
  for (j in seq_len(nrow(tr))) {
    P_prev <- if (tr$from_P0[j]) th$P0 else tr$P_prev[j]
    L[, j] <- transition_loglik(tr$P_t[j], P_prev, tr$pop[j], th$p, th$gamma, th$omega)
  }
  L
}
loglik_z <- function(tr, Z) rowSums(loglik_terms_z(tr, Z))

dmvt_log <- function(Z, mu, L, df) {   # L: upper Cholesky factor of the scale matrix
  d <- ncol(Z)
  Y <- backsolve(L, t(sweep(Z, 2, mu)), transpose = TRUE)
  delta <- colSums(Y^2)
  lgamma((df + d) / 2) - lgamma(df / 2) - d / 2 * log(df * pi) - sum(log(diag(L))) -
    (df + d) / 2 * log1p(delta / df)
}

draw_q <- function(n, prior_sets, mu, L) {
  n_def <- round(IS_DEFENSIVE * n); n_t <- n - n_def
  Zd <- sample_prior_z(matrix(runif(4 * n_def), n_def, 4), prior_sets)
  G  <- matrix(rnorm(4 * n_t), n_t, 4)
  Zt <- sweep((G %*% L) / sqrt(rchisq(n_t, IS_DF) / IS_DF), 2, mu, "+")
  rbind(Zd, Zt)
}

log_post_z <- function(z, tr, prior_sets) {
  Z <- matrix(z, 1)
  loglik_z(tr, Z) + prior_logdens_z(Z, prior_sets)
}

# Posterior mode on the logit scale (best of 3 BFGS starts) and its Hessian.
laplace_fit <- function(tr, prior_sets, Z0, lpost0) {
  starts <- Z0[order(lpost0, decreasing = TRUE)[1:3], , drop = FALSE]
  best <- NULL
  for (i in 1:3) {
    o <- tryCatch(optim(starts[i, ], function(z) -log_post_z(z, tr, prior_sets),
                        method = "BFGS", hessian = TRUE, control = list(maxit = 1000)),
                  error = function(e) NULL)
    if (!is.null(o) && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best) || any(!is.finite(best$hessian))) return(NULL)
  ev <- eigen(best$hessian, symmetric = TRUE, only.values = TRUE)$values
  if (any(ev <= 0)) return(NULL)
  list(mu = best$par, Sig = solve(best$hessian))
}

# Returns the final draws Z, their log prior/proposal ratio logw0, and the
# log-likelihood ll of the transitions in tr (the data the proposal adapts to).
# 1. IS_M1 prior draws; the best of them start a numerical search for the
#    posterior mode, and the curvature there (Laplace approximation) sets the
#    initial proposal. If that fails, the likelihood-weighted prior draws do.
# 2. IS_ADAPT_ROUNDS - 1 rounds re-fit the proposal to its own weighted draws.
# 3. M_DRAWS final draws from the last proposal (fixed before they are drawn)
#    give the estimate.
is_sample <- function(tr, prior_sets, seed) {
  # Use a fixed seed for these draws, then restore R's random state so the
  # rest of the program is unaffected.
  if (exists(".Random.seed", envir = globalenv())) {
    saved <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", saved, envir = globalenv()))
  } else {
    on.exit(rm(".Random.seed", envir = globalenv()))
  }
  set.seed(seed)
  Z  <- sample_prior_z(matrix(runif(4 * IS_M1), IS_M1, 4), prior_sets)
  Sp <- cov(Z)
  ll <- loglik_z(tr, Z)
  lp <- prior_logdens_z(Z, prior_sets)
  lap <- laplace_fit(tr, prior_sets, Z, ll + lp)
  if (!is.null(lap)) {
    mu <- lap$mu; Sig <- lap$Sig
  } else {
    w <- exp(ll - max(ll)); w <- w / sum(w)
    mu <- colSums(w * Z); Sig <- cov.wt(Z, wt = w, method = "ML")$cov
  }
  for (r in seq_len(IS_ADAPT_ROUNDS)) {
    L  <- chol(IS_INFLATE * (Sig + 0.01 * Sp) + diag(1e-8, 4))
    Z  <- draw_q(if (r < IS_ADAPT_ROUNDS) IS_M1 else M_DRAWS, prior_sets, mu, L)
    lp <- prior_logdens_z(Z, prior_sets)
    lq <- rowLogSumExp(cbind(log(IS_DEFENSIVE) + lp, log(1 - IS_DEFENSIVE) + dmvt_log(Z, mu, L, IS_DF)))
    ll <- loglik_z(tr, Z)
    if (r < IS_ADAPT_ROUNDS) {
      lw <- ll + lp - lq
      w  <- exp(lw - max(lw)); w <- w / sum(w)
      mu <- colSums(w * Z); Sig <- cov.wt(Z, wt = w, method = "ML")$cov
    }
  }
  list(Z = Z, logw0 = lp - lq, ll = ll)
}

# Run expr with a fixed seed, then restore R's random state.
with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = globalenv())) {
    saved <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", saved, envir = globalenv()))
  } else on.exit(rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

# Predictive draws for one observation given posterior weights w over the draws.
predictive_summary <- function(w, mu, sd, y, lterm) {
  M  <- length(w)
  i1 <- sample.int(M, N_PRED_DRAWS, replace = TRUE, prob = w)
  i2 <- sample.int(M, N_PRED_DRAWS, replace = TRUE, prob = w)
  x1 <- rnorm(N_PRED_DRAWS, mu[i1], sd[i1]); x2 <- rnorm(N_PRED_DRAWS, mu[i2], sd[i2])
  c(pred_median = median(x1),
    crps = mean(abs(x1 - y)) - 0.5 * mean(abs(x1 - x2)),   # same estimator as scoringRules::crps_sample
    log_pred = logsumexp(log(w) + lterm))
}

# In-sample scores of the training observations 2..N_TRAIN (those predicted from an
# observed previous value; the first one depends on the latent P0 and is left out,
# as in .score_train_fit of your script). Two versions:
#   fit_     : posterior from ALL training points, as in your in-sample scores
#              (each point has already been used to fit: optimistic, never used to choose prompts);
#   onestep_ : posterior from the EARLIER training points only (each point predicted before
#              it is used; these log densities add up to the marginal likelihood).
insample_points <- function(tr, s, seed) {
  th <- theta_from_z(s$Z)
  L  <- loglik_terms_z(tr, s$Z)
  wn <- function(lw) { w <- exp(lw - max(lw)); w / sum(w) }
  w_full <- wn(s$logw0 + rowSums(L))
  lw <- s$logw0
  rows <- list()
  with_seed(seed, {
    for (j in seq_len(nrow(tr))) {
      if (!tr$from_P0[j]) {
        m <- transition_moments(tr$P_prev[j], tr$pop[j], th$p, th$gamma, th$omega)
        a <- predictive_summary(wn(lw),  m$mu, m$sd, tr$P_t[j], L[, j])
        b <- predictive_summary(w_full, m$mu, m$sd, tr$P_t[j], L[, j])
        rows[[length(rows) + 1]] <- data.frame(
          period = tr$period[j], observed = tr$P_t[j], pop = tr$pop[j],
          onestep_pred = a[["pred_median"]], onestep_crps = a[["crps"]], onestep_log_pred = a[["log_pred"]],
          fit_pred = b[["pred_median"]], fit_crps = b[["crps"]])
      }
      lw <- lw + L[, j]
    }
  })
  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}

# Summary metrics over points (districts in METRIC_EXCLUDE are left out, as in your script).
# Point forecast = predictive median, as in your script. MAD = median absolute error.
point_metrics <- function(obs, pred, crps, pop) {
  err <- pred - obs
  c(RMSE = sqrt(mean(err^2)), MAE = mean(abs(err)), MAD = median(abs(err)),
    MAPE = mean(ifelse(obs == 0, NA, 100 * abs(err) / obs), na.rm = TRUE),
    CRPS = mean(crps), wRMSE_pop = sqrt(weighted.mean(err^2, pop)),
    bias_pred_over_obs = sum(pred) / sum(obs))
}
summarise_insample <- function(pts) {
  pts <- pts[!pts$district %in% METRIC_EXCLUDE, ]
  a <- point_metrics(pts$observed, pts$onestep_pred, pts$onestep_crps, pts$pop)
  b <- point_metrics(pts$observed, pts$fit_pred, pts$fit_crps, pts$pop)
  c(setNames(a, paste0("onestep_", names(a))), onestep_mean_log_pred = mean(pts$onestep_log_pred),
    setNames(b, paste0("fit_", names(b))))
}

score_district <- function(tr, prior_sets, seed) {
  s  <- is_sample(tr, prior_sets, seed)
  lw <- s$ll + s$logw0
  w  <- exp(lw - max(lw)); w <- w / sum(w)             # self-normalised posterior weights
  th <- theta_from_z(s$Z)
  pw <- exp(s$logw0 - max(s$logw0)); pw <- pw / sum(pw) # weights that reproduce the prior
  list(summary = data.frame(
    log_ev = logsumexp(lw) - log(M_DRAWS), ess = 1 / sum(w^2), n_transitions = nrow(tr),
    prior_mean_p = sum(pw * th$p),         post_mean_p = sum(w * th$p),
    prior_mean_gamma = sum(pw * th$gamma), post_mean_gamma = sum(w * th$gamma),
    prior_mean_omega = sum(pw * th$omega), post_mean_omega = sum(w * th$omega)),
    points = insample_points(tr, s, seed + 500000))
}

district_seed <- function(districts, d, offset = 0) SEED + offset + match(d, districts)

# priors_by_district: named list district -> list of K prior sets (K > 1 = equal mixture)
score_all <- function(transitions, priors_by_district, districts) {
  out <- lapply(names(transitions), function(d) {
    r <- score_district(transitions[[d]], priors_by_district[[d]], district_seed(districts, d))
    list(summary = cbind(district = d, r$summary),
         points  = if (is.null(r$points)) NULL else cbind(district = d, r$points))
  })
  list(per_district = do.call(rbind, lapply(out, `[[`, "summary")),
       points       = do.call(rbind, lapply(out, `[[`, "points")))
}

# ---- Calling the LLMs -----------------------------------------------------------

call_llm <- function(prompt, model, web_search, max_tokens) {
  if (PROVIDER == "openai") {
    body <- list(model = model, input = prompt, max_output_tokens = max_tokens)
    if (web_search) body$tools <- list(list(type = "web_search"))
    resp <- request("https://api.openai.com/v1/responses") |>
      req_auth_bearer_token(API_KEY) |>
      req_body_json(body) |>
      req_timeout(TIMEOUT_SEC) |>
      req_retry(max_tries = 3) |>
      req_perform() |>
      resp_body_json(simplifyVector = FALSE)
    if (!identical(resp$status, "completed")) {
      stop("OpenAI response status '", resp$status, "' (often: max_output_tokens too small)")
    }
    texts <- unlist(lapply(resp$output, function(it) {
      if (!identical(it$type, "message")) return(NULL)
      vapply(Filter(function(c) identical(c$type, "output_text"), it$content),
             function(c) c$text, character(1))
    }))
    return(paste(texts, collapse = "\n"))
  }
  if (PROVIDER == "anthropic") {
    messages <- list(list(role = "user", content = prompt))
    texts <- character(0)
    for (turn in 1:10) {   # server-side tools can pause a long turn ("pause_turn"); continue it
      body <- list(model = model, max_tokens = max_tokens, messages = messages)
      if (web_search) body$tools <- list(list(type = "web_search_20250305", name = "web_search",
                                              max_uses = WEB_SEARCH_MAX_USES))
      resp <- request("https://api.anthropic.com/v1/messages") |>
        req_headers(`x-api-key` = API_KEY, `anthropic-version` = "2023-06-01") |>
        req_body_json(body) |>
        req_timeout(TIMEOUT_SEC) |>
        req_retry(max_tries = 3) |>
        req_perform() |>
        resp_body_json(simplifyVector = FALSE)
      texts <- c(texts, vapply(Filter(function(b) identical(b$type, "text"), resp$content),
                               function(b) b$text, character(1)))
      if (identical(resp$stop_reason, "pause_turn")) {
        messages <- c(messages, list(list(role = "assistant", content = resp$content)))
        next
      }
      if (identical(resp$stop_reason, "max_tokens")) stop("Anthropic hit max_tokens; raise it in config.R")
      break
    }
    return(paste(texts, collapse = "\n"))
  }
  if (PROVIDER == "ollama") return(ollama_chat(prompt, model, web_search, max_tokens))
  if (PROVIDER == "mock") return(mock_llm(prompt))
  stop("Unknown PROVIDER: ", PROVIDER)
}

# ---- Ollama: local model, with web search run by this script ------------------
# The model runs on your computer (OLLAMA_HOST). When it asks to search or to
# open a page, this script calls Ollama's web search / web fetch service with
# your OLLAMA_API_KEY and passes the result back, until the model answers.

ollama_tools <- list(
  list(type = "function", `function` = list(
    name = "web_search",
    description = "Search the web. Returns the title, URL and text of the top results.",
    parameters = list(type = "object", required = list("query"), properties = list(
      query = list(type = "string", description = "The search query"),
      max_results = list(type = "integer", description = "Number of results, 1 to 10 (default 5)"))))),
  list(type = "function", `function` = list(
    name = "web_fetch",
    description = "Open one web page by URL and return its text.",
    parameters = list(type = "object", required = list("url"), properties = list(
      url = list(type = "string", description = "The full URL of the page")))))
)

run_web_tool <- function(name, args) {
  if (is.character(args)) args <- tryCatch(fromJSON(args, simplifyVector = FALSE), error = function(e) list())
  out <- tryCatch({
    if (name == "web_search") {
      n <- suppressWarnings(as.integer(args$max_results %||% 5)); if (is.na(n)) n <- 5
      r <- request(paste0(OLLAMA_WEB_URL, "/api/web_search")) |>
        req_auth_bearer_token(API_KEY) |>
        req_body_json(list(query = as.character(args$query %||% ""), max_results = max(1, min(n, 10)))) |>
        req_timeout(120) |> req_retry(max_tries = 3) |> req_perform() |>
        resp_body_json(simplifyVector = FALSE)
      paste(vapply(r$results, function(x) paste0("TITLE: ", x$title %||% "", "\nURL: ", x$url %||% "",
                                                 "\n", x$content %||% ""), ""), collapse = "\n\n---\n\n")
    } else if (name == "web_fetch") {
      r <- request(paste0(OLLAMA_WEB_URL, "/api/web_fetch")) |>
        req_auth_bearer_token(API_KEY) |>
        req_body_json(list(url = as.character(args$url %||% ""))) |>
        req_timeout(120) |> req_retry(max_tries = 3) |> req_perform() |>
        resp_body_json(simplifyVector = FALSE)
      paste0("TITLE: ", r$title %||% "", "\n", r$content %||% "")
    } else paste("Unknown tool:", name)
  }, error = function(e) paste("Tool error:", conditionMessage(e)))
  substr(out, 1, WEB_RESULT_MAX_CHARS)     # keeps the conversation within the context window
}

ollama_chat <- function(prompt, model, web_search, max_tokens) {
  messages <- list(list(role = "user", content = prompt))
  uses <- 0
  for (step in seq_len(OLLAMA_MAX_STEPS)) {
    tools_on <- web_search && uses < WEB_SEARCH_MAX_USES
    body <- list(model = model, messages = messages, stream = FALSE, think = OLLAMA_THINK,
                 options = list(num_ctx = OLLAMA_NUM_CTX, num_predict = max_tokens))
    if (tools_on) body$tools <- ollama_tools
    resp <- request(paste0(OLLAMA_HOST, "/api/chat")) |>
      req_body_json(body) |>
      req_timeout(TIMEOUT_SEC) |>
      req_perform() |>
      resp_body_json(simplifyVector = FALSE)
    msg   <- resp$message
    calls <- msg$tool_calls
    messages <- c(messages, list(Filter(Negate(is.null),
      list(role = "assistant", content = msg$content %||% "", tool_calls = calls))))
    if (length(calls) > 0) {
      for (cl in calls) {
        uses <- uses + 1
        result <- if (uses <= WEB_SEARCH_MAX_USES) run_web_tool(cl$`function`$name, cl$`function`$arguments) else
          "Search limit reached. Do not search again; give your final answer now."
        messages <- c(messages, list(list(role = "tool", tool_name = cl$`function`$name, content = result)))
      }
      next
    }
    if (nzchar(trimws(msg$content %||% ""))) return(msg$content)
    messages <- c(messages, list(list(role = "user", content = "Please give your final answer now.")))
  }
  stop("Ollama: no final answer after ", OLLAMA_MAX_STEPS, " steps")
}

# Mock replies, so the pipeline can be tested without API calls.
mock_llm <- function(prompt) {
  if (grepl("# Task: revise a prior-elicitation prompt", prompt, fixed = TRUE)) {
    line <- regmatches(prompt, regexpr("inside the editable blocks: [^.\n]*", prompt))
    nms <- strsplit(sub("inside the editable blocks: ", "", line), ", ")[[1]]
    blocks <- setNames(lapply(nms, function(n) {
      if (runif(1) < 0.5) "" else paste("Mock guidance for", n, "- adjust priors to district characteristics.")
    }), nms)
    return(toJSON(list(change_summary = "mock edit", blocks = blocks), auto_unbox = TRUE))
  }
  line <- regmatches(prompt, regexpr("Here is a list of the districts: [^\n]*", prompt))
  ds <- trimws(strsplit(sub("Here is a list of the districts: ", "", sub("\\.$", "", line)), ",")[[1]])
  mk <- function(mean, n) { m <- mean * exp(rnorm(1, 0, 0.3)); list(a = m * n, b = (1 - m) * n) }
  out <- lapply(ds, function(d) list(district = d, reasoning = "mock",
                                     p = mk(0.2, 50), gamma = mk(0.01, 1000), omega = mk(0.005, 1000)))
  paste("```json\n", toJSON(list(districts = out), auto_unbox = TRUE, digits = NA), "\n```")
}

# Find the first parseable JSON object in a model reply (handles ```json fences and prose).
extract_json <- function(text) {
  starts <- gregexpr("{", text, fixed = TRUE)[[1]]
  ends   <- gregexpr("}", text, fixed = TRUE)[[1]]
  if (starts[1] < 0 || ends[1] < 0) return(NULL)
  last <- max(ends)
  for (s in starts) {
    obj <- tryCatch(fromJSON(substr(text, s, last), simplifyVector = FALSE), error = function(e) NULL)
    if (!is.null(obj)) return(obj)
  }
  NULL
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
    for (par in c("p", "gamma", "omega")) {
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

`%||%` <- function(a, b) if (is.null(a)) b else a

elicit_priors <- function(prompt_text, districts) {
  for (attempt in seq_len(MAX_RETRIES)) {
    raw <- tryCatch(call_llm(prompt_text, ELICITOR_MODEL, USE_WEB_SEARCH, ELICITOR_MAX_TOKENS),
                    error = function(e) { message("  elicitor call failed: ", conditionMessage(e)); NULL })
    if (is.null(raw)) next
    chk <- validate_priors(extract_json(raw), districts)
    if (chk$ok) return(list(priors = chk$priors, raw = raw))
    message("  elicitor output unusable (", chk$why, "); retrying")
  }
  stop("Elicitor failed ", MAX_RETRIES, " times in a row; stopping. Re-run to resume.")
}

# ---- Scoring one prompt (one elicitation run) ---------------------------------------

evaluate_prompt <- function(template, label, ctx) {
  message(format(Sys.time(), "%H:%M:%S"), "  evaluating ", label)
  prompt_text <- strip_markers(template)
  el  <- elicit_priors(prompt_text, ctx$districts)
  sc  <- score_all(ctx$transitions, lapply(el$priors, function(pr) list(pr)), ctx$districts)
  per <- sc$per_district
  ins <- summarise_insample(sc$points)
  per$reasoning <- vapply(per$district, function(d) el$priors[[d]]$reasoning, "")
  n_tok   <- ctx$tok$count(prompt_text)
  misfit  <- -sum(per$log_ev)
  penalty <- penalty_nats(n_tok, ctx$tok$V)

  dir <- file.path(OUT_DIR, "evals", label)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  write_text(template, file.path(dir, "prompt_with_markers.md"))
  write_text(prompt_text, file.path(dir, "prompt_sent.md"))
  write_text(el$raw, file.path(dir, "raw_response.txt"))
  write_json(lapply(el$priors, function(pr) list(p = pr$p, gamma = pr$gamma, omega = pr$omega)),
             file.path(dir, "priors.json"), auto_unbox = FALSE, digits = NA, pretty = TRUE)
  write.csv(per, file.path(dir, "per_district.csv"), row.names = FALSE)
  write.csv(sc$points, file.path(dir, "insample_points.csv"), row.names = FALSE)
  res <- c(list(label = label, score = misfit + penalty, misfit = misfit, penalty = penalty,
                n_tokens = n_tok, min_ess = min(per$ess)), as.list(ins), list(dir = dir))
  write_json(res, file.path(dir, "summary.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
  message(sprintf("    score %.1f = misfit %.1f + penalty %.1f (%d tokens); min ESS %.0f",
                  res$score, misfit, penalty, n_tok, res$min_ess))
  message(sprintf("    in-sample (excl. %s): one-step RMSE %.1f, CRPS %.1f | fit RMSE %.1f, CRPS %.1f",
                  paste(METRIC_EXCLUDE, collapse = ", "), ins[["onestep_RMSE"]], ins[["onestep_CRPS"]],
                  ins[["fit_RMSE"]], ins[["fit_CRPS"]]))
  res$per_district <- per
  res
}

# ---- Revision ---------------------------------------------------------------------

has_term <- function(text, terms) {
  pat <- paste0("(^|[^A-Za-z0-9])(", paste(gsub("([.()+*?^$|\\[\\]{}\\\\])", "\\\\\\1", terms, perl = TRUE), collapse = "|"),
                ")($|[^A-Za-z0-9])")
  hits <- regmatches(text, gregexpr(pat, text, ignore.case = TRUE, perl = TRUE))[[1]]
  unique(trimws(gsub("^[^A-Za-z0-9]|[^A-Za-z0-9]$", "", hits)))
}

fmt <- function(x) formatC(x, digits = 3, format = "g")

make_diagnostics <- function(ev) {
  per <- ev$per_district
  g <- sapply(c("p", "gamma", "omega"), function(par) {
    pm <- per[[paste0("prior_mean_", par)]]; qm <- per[[paste0("post_mean_", par)]]
    sprintf("- %s: median prior mean %s; median posterior mean %s; posterior mean above prior mean in %d of %d districts",
            par, fmt(median(pm)), fmt(median(qm)), sum(qm > pm), length(pm))
  })
  w <- per[order(per$log_ev), ][seq_len(min(N_WORST, nrow(per))), ]
  rows <- sprintf("- %s: ln p(D|prior) = %.1f (ESS %.0f). p prior %s -> post %s; gamma prior %s -> post %s; omega prior %s -> post %s. Elicitor reasoning: %s",
                  w$district, w$log_ev, w$ess,
                  fmt(w$prior_mean_p), fmt(w$post_mean_p),
                  fmt(w$prior_mean_gamma), fmt(w$post_mean_gamma),
                  fmt(w$prior_mean_omega), fmt(w$post_mean_omega),
                  substr(gsub("\\s+", " ", w$reasoning), 1, 400))
  paste(c("Across all districts (\"posterior\" = prior updated on the training data; it shows the direction the data pull):",
          g, "",
          paste0("The ", nrow(w), " districts with the worst fit (lowest ln p(D|prior)). Posterior means are reweighted prior draws and are unreliable when ESS is small (< 50):"),
          rows), collapse = "\n")
}

make_history_text <- function(history) {
  h <- tail(history, N_HISTORY)
  if (nrow(h) == 0) return("(none yet)")
  paste(sprintf("- %s: score %.1f (misfit %.1f + penalty %.1f, %d tokens) - %s - %s",
                h$label, h$score, h$misfit, h$penalty, h$n_tokens,
                ifelse(h$accepted, "ACCEPTED", "rejected"), h$change_summary), collapse = "\n")
}

revise_prompt <- function(template, inc_eval, history, ctx, label) {
  nms <- block_names(template)
  instr <- read_text(REVISER_FILE)
  instr <- replace_once(instr, "{{NATS_PER_TOKEN}}", sprintf("%.2f", log(ctx$tok$V + 1)))
  instr <- replace_once(instr, "{{NATS_PER_TOKEN}}", sprintf("%.2f", log(ctx$tok$V + 1)))
  instr <- replace_once(instr, "{{BLOCK_NAMES}}", paste(nms, collapse = ", "))
  instr <- replace_once(instr, "{{DISTRICT_RULE}}",
                        if (FORBID_DISTRICT_NAMES_IN_EDITS) "Do not name individual districts." else "")
  instr <- replace_once(instr, "{{FORBIDDEN_TERMS}}", paste(FORBIDDEN_TERMS, collapse = ", "))
  instr <- replace_once(instr, "{{PROMPT_WITH_MARKERS}}", template)
  instr <- replace_once(instr, "{{CURRENT_SCORE}}",
                        sprintf("score %.1f = misfit %.1f + complexity %.1f (%d tokens)",
                                inc_eval$score, inc_eval$misfit, inc_eval$penalty, inc_eval$n_tokens))
  instr <- replace_once(instr, "{{HISTORY}}", make_history_text(history))
  instr <- replace_once(instr, "{{DIAGNOSTICS}}", make_diagnostics(inc_eval))

  rdir <- file.path(OUT_DIR, "reviser", label)
  dir.create(rdir, recursive = TRUE, showWarnings = FALSE)
  write_text(instr, file.path(rdir, "reviser_prompt.md"))
  for (attempt in seq_len(MAX_RETRIES)) {
    raw <- tryCatch(call_llm(instr, REVISER_MODEL, FALSE, REVISER_MAX_TOKENS),
                    error = function(e) { message("  reviser call failed: ", conditionMessage(e)); NULL })
    if (is.null(raw)) next
    write_text(raw, file.path(rdir, sprintf("reply_attempt%d.txt", attempt)))
    obj <- extract_json(raw)
    blocks <- obj$blocks
    if (is.null(blocks) || !setequal(names(blocks), nms) ||
        !all(vapply(blocks, function(b) is.character(b) && length(b) == 1, logical(1)))) {
      message("  reviser output unusable (wrong block names or format); retrying"); next
    }
    all_text <- paste(unlist(blocks), collapse = "\n")
    bad <- has_term(all_text, FORBIDDEN_TERMS)
    if (FORBID_DISTRICT_NAMES_IN_EDITS) bad <- c(bad, has_term(all_text, ctx$districts))
    if (length(bad) > 0) {
      message("  reviser used forbidden terms (", paste(bad, collapse = ", "), "); retrying"); next
    }
    return(list(template = set_blocks(template, blocks),
                change_summary = as.character(obj$change_summary %||% "")))
  }
  NULL
}

# ---- Setup shared by the scripts ------------------------------------------------------

setup_context <- function(max_period) {
  d <- load_data(DATA_FILE, max_period)
  districts <- sort(unique(d$district))
  list(data = d,
       districts = districts,
       transitions = make_transitions(d),
       tok = make_tokenizer(TOKENIZER))
}
