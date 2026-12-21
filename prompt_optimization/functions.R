# =============================================================================
# functions.R  -  utilities, data, editable blocks and the transition model.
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

PARS <- c("p", "gamma", "omega")

# Run expr with a fixed seed, then restore R's random state.
with_seed <- function(seed, expr) {
  if (exists(".Random.seed", envir = globalenv())) {
    saved <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", saved, envir = globalenv()))
  } else on.exit(rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

# Prompt length: number of words of the text (markers stripped before this is called).
count_words <- function(text) length(strsplit(trimws(text), "\\s+")[[1]])
