# =============================================================================
# config.R  -  settings. Normally you only change section 0.
# =============================================================================

# ---- 0. The switches ----------------------------------------------------------
MODE  <- "real"   # "dry_run": free, everything is faked | "real": OpenRouter, costs money
STAGE <- "pilot"     # "pilot": train on rounds 1-6, test on 7 (rounds 8-9 are never read)
                     # "final": train on rounds 1-7, test on 8-9. Run once, design frozen.

# Command-line / RStudio override, e.g. Sys.setenv(PO_MODE = "real")
if (nzchar(Sys.getenv("PO_MODE")))  MODE  <- Sys.getenv("PO_MODE")
if (nzchar(Sys.getenv("PO_STAGE"))) STAGE <- Sys.getenv("PO_STAGE")
stopifnot(MODE %in% c("dry_run", "real"), STAGE %in% c("pilot", "final"))

# ---- 1. Models (OpenRouter IDs, see openrouter.ai/models) ---------------------
# ELICITOR_MODEL <- "anthropic/claude-sonnet-5.5"   # produces the priors
# REVISER_MODEL  <- "anthropic/claude-sonnet-5.5"   # rewrites the prompt
ELICITOR_MODEL <- "openai/gpt-6.2-sol"   # produces the priors
REVISER_MODEL  <- "openai/gpt-6.2-sol"   # rewrites the prompt
# Keep every call on one host, so the model behaves the same throughout.
# Set to character(0) for no pinning (needed if you switch to a non-Anthropic model).
#PROVIDER_ORDER <- c("anthropic")
PROVIDER_ORDER <- c("openai")

BUDGET_USD          <- 9       # PER RUN: the scripts stop before spending more than this (OUT_DIR/costs.csv)
ELICITOR_MAX_TOKENS <- 40000
REVISER_MAX_TOKENS  <- 16000
TIMEOUT_SEC         <- 1800
MAX_RETRIES         <- 3

# The elicitor searches the web on every call. This cap is part of the method:
# keep it fixed for a whole run and report it.
ELICITOR_MAX_SEARCHES <- 5

# ---- 2. Data ------------------------------------------------------------------
DATA_FILE    <- "data/sam_counts.csv"
N_TRAIN      <- if (STAGE == "pilot") 6 else 7
N_TEST       <- if (STAGE == "pilot") 1 else 2

# ---- 3. Files -----------------------------------------------------------------
PROMPT_FILE  <- "prompts/elicitor_prompt.md"
REVISER_FILE <- "prompts/reviser_instructions.md"
suffix     <- if (MODE == "real") "" else "_dry"
OUT_DIR    <- file.path("runs", paste0(STAGE, "_v3", suffix))   # rename to start a fresh run
# The spending ledger of a run is OUT_DIR/costs.csv (the budget is per run, see ledger_file()).
# Every call is also appended to runs/costs_all.csv for your records; it is never read for the budget.
COSTS_ALL_FILE <- file.path("runs", "costs_all.csv")

# ---- 4. Search budget ---------------------------------------------------------
SEED         <- 2017
N_CALIB      <- 5     # repeats of the starting prompt, to measure noise
N_FINAL_REPS <- 3     # fresh evaluations of the last accepted prompt at the end
PATIENCE     <- 10    # stop after this many revisions in a row without improvement (raised from 3 after the first pass; see notes)
T_MAX        <- 10    # maximum number of revisions
N_WORST      <- 10    # worst-fitting districts shown to the reviser (by name)
N_HISTORY    <- 8     # attempts summarised (one line each) in the reviser history
N_TOP_ATTEMPTS <- Inf  # attempts shown to the reviser in full (OPRO-style), worst first, best last; Inf = all so far, a number = only the best N

# ---- 5. Stan (same settings as the main analysis) and the out-of-sample check ---
# A short run in dry_run, to keep the test fast.
MCMC <- if (MODE == "real") list(chains = 4, warmup = 5000, iter = 10000, cores = 4) else
                            list(chains = 2, warmup = 500,  iter = 1000,  cores = 2)
STAN_SEED      <- 2017
STAN_FILE      <- "stan/no_pooling_bridge.stan"
METRIC_EXCLUDE <- c("Rab Dhuure")   # left out of the metrics, as in your main script

# Latent starting value P0 ~ lognormal(P0_MEANLOG, P0_SDLOG), a MEDIAN of 1000 prevalent cases.
# Re-centred for the population-adjusted P (new P: median 587, 5-95% range 166-3056). The main
# The popadj Stan files carry the same prior now, but their saved fits/results were made with
# lognormal(log(2000), 2) and stay that way until the main models are rerun.
P0_MEANLOG <- log(1000)
P0_SDLOG   <- 2.5

# ---- 6. Guards on the reviser's edits -----------------------------------------
# Outcome data must not enter the prompt:
FORBIDDEN_TERMS <- c(
  # the outcome itself
  "GAM", "SAM prevalence", "GAM prevalence", "prevalence of acute malnutrition",
  "malnutrition prevalence", "malnutrition rate", "malnutrition rates", "wasting",
  # how the outcome is measured
  "MUAC", "WHZ", "weight-for-height", "oedema",
  # classifications built from it (IPC Acute Food Insecurity phases are allowed)
  "IPC AMN", "IPC Acute Malnutrition", "acute malnutrition phase",
  # counts built from it (CMAM admissions count treated SAM cases)
  "caseload", "caseloads", "children in need of treatment", "admission", "admissions",
  # where it is published
  "nutrition survey", "nutrition surveys", "SMART survey", "SMART surveys",
  "nutrition assessment", "nutrition assessments")
# Nothing that singles districts out (district names are added automatically):
PLACE_NAMES <- c("Awdal", "Bakool", "Banaadir", "Mogadishu", "Bari", "Bay", "Galgaduud",
                 "Gedo", "Hiiraan", "Juba", "Jubba", "Mudug", "Nugaal", "Sanaag",
                 "Shabelle", "Shebelle", "Sool", "Togdheer", "Woqooyi Galbeed",
                 "Somaliland", "Puntland", "Jubaland", "Galmudug", "Hirshabelle")
# No values: a number that is not already in the starting prompt is rejected,
# and so are these words.
VALUE_WORDS <- c("percent", "per cent", "percentage points")
