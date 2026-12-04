# =============================================================================
# config.R  -  settings. Normally you only change MODE (section 0).
# =============================================================================

# ---- 0. THE ONE SWITCH ---------------------------------------------------------
# "dry_run" : free test. No API calls, no Python; invents priors and edits so
#             you can check that everything runs on your data.
# "real"    : the actual optimisation. Calls the LLM API (costs money).
MODE <- "dry_run"

# ---- 1. LLM provider and models (used when MODE = "real") ----------------------
REAL_PROVIDER  <- "ollama"             # "ollama" (free, on your computer),
                                       # "anthropic" (Claude) or "openai" (ChatGPT): paid
ELICITOR_MODEL <- "gpt-oss:20b"        # model that produces the priors
REVISER_MODEL  <- "gpt-oss:20b"        # model that rewrites the prompt (can be the same)
# For Claude use e.g. "claude-sonnet-5-5"; for OpenAI a model ID from platform.openai.com.
USE_WEB_SEARCH <- TRUE                 # elicitor may search the web (your Step 1 asks it to)
WEB_SEARCH_MAX_USES <- 15              # cap on searches + page fetches per elicitation call.
                                       # Part of the method: keep it fixed for the whole run.

ELICITOR_MAX_TOKENS <- 32000           # room for 74 districts of JSON (+ thinking)
REVISER_MAX_TOKENS  <- 16000
TIMEOUT_SEC         <- 7200            # per model call (local models can be slow)

# Ollama only:
OLLAMA_HOST    <- "http://localhost:11434"   # where the Ollama app runs (default)
OLLAMA_WEB_URL <- "https://ollama.com"       # Ollama's web search service (free account)
OLLAMA_NUM_CTX <- 65536      # context window in tokens; lower to 32768 if memory runs out
OLLAMA_THINK   <- "medium"   # reasoning effort for gpt-oss: "low", "medium" or "high"
OLLAMA_MAX_STEPS <- 40       # max model turns per call (each search is one turn)
WEB_RESULT_MAX_CHARS <- 6000 # each search/page result is cut to this many characters

# ---- 2. Tokenizer for the complexity penalty -----------------------------------
# The penalty is (tokens + 1) * ln(V + 1) nats, V read from the tokenizer.
# "o200k_base" for gpt-oss and current OpenAI models; "gpt2" for Claude (its own
# tokenizer is not public). Needs Python's tiktoken (installed on first use).
REAL_TOKENIZER <- "o200k_base"

# ---- Derived from the switch (no need to edit) ----------------------------------
# Your API key is read from your .Renviron file (see README), never from code.
PROVIDER  <- if (MODE == "real") REAL_PROVIDER else "mock"
KEY_NAME  <- switch(PROVIDER, anthropic = "ANTHROPIC_API_KEY", openai = "OPENAI_API_KEY",
                    ollama = "OLLAMA_API_KEY", "NONE")
API_KEY   <- Sys.getenv(KEY_NAME)
TOKENIZER <- if (MODE == "real") REAL_TOKENIZER else "MOCK"
OUT_DIR   <- if (MODE == "real") "runs/run01" else "runs/dry_run"   # new folder = new run
if (MODE == "real" && !nzchar(API_KEY) && !(PROVIDER == "ollama" && !USE_WEB_SEARCH))
  stop("No key found. Add ", KEY_NAME, "=... to your .Renviron file and restart R (see README).")

# ---- 3. Data -----------------------------------------------------------------
# CSV with one row per district and period, columns:
#   district : exactly as spelled in the district list of the prompt
#   period   : 1, 2, ..., 9 (consecutive biannual rounds)
#   P        : SAM prevalence COUNT (number of SAM children), NA if missing
#   pop_u5   : pop_u5_ref of the district (same value in all 9 rows);
#              make_sam_counts.R builds this file from Final_Clean_Dataset.csv
DATA_FILE <- "data/sam_counts.csv"
N_TRAIN   <- 7          # periods 1..7 train; later periods are never read by the loop

# ---- 4. Files ----------------------------------------------------------------
PROMPT_FILE  <- "prompts/elicitor_prompt.md"
REVISER_FILE <- "prompts/reviser_instructions.md"

# ---- 5. Search budget (these control effort, not the statistical claim) -----
SEED         <- 2017    # fixes the random draws (same draws for every prompt)
N_CALIB      <- 5       # runs of the starting prompt to measure score noise
PATIENCE     <- 3       # stop after this many revisions in a row without a real improvement
T_MAX        <- 20      # hard cap on the number of revisions
N_FINAL_TOP  <- 3       # best prompts re-scored at the end ...
N_FINAL_REPS <- 3       # ... this many extra times each
MAX_RETRIES  <- 3       # retries when an API call fails or returns unusable output
N_WORST      <- 10      # districts shown to the reviser in the diagnostics
N_HISTORY    <- 8       # past iterations shown to the reviser

# ---- 6. Numerical precision of the marginal likelihood ---------------------
# These change only how precisely ln p(D | prior) is estimated, never what is
# estimated (see functions.R). Larger M_DRAWS = more precise and slower.
M_DRAWS      <- 20000   # final importance-sampling draws per district
IS_M1        <- 5000    # prior draws to start the mode search; draws per refinement round
IS_ADAPT_ROUNDS <- 3    # proposal rounds; the last one produces the M_DRAWS final draws
IS_DEFENSIVE <- 0.2     # share of final draws taken from the prior itself
IS_DF        <- 4       # degrees of freedom of the multivariate-t proposal
IS_INFLATE   <- 2       # proposal covariance = IS_INFLATE x (Laplace or weighted) covariance

# In-sample and test metrics (do not affect which prompt is chosen):
N_PRED_DRAWS   <- 4000             # predictive draws per point (median, CRPS)
METRIC_EXCLUDE <- c("Rab Dhuure")  # left out of summary metrics, as EXCLUDE_DISTRICTS in your script

# ---- 7. Latent starting value (must match your Stan model) ------------------
# In no_pooling_LLM_informed_priors_monthly.stan the first observation follows
# from a latent P0 ~ lognormal(log(2000), 2). The marginal likelihood
# integrates over P0 with this same prior.
P0_MEANLOG <- log(2000)
P0_SDLOG   <- 2

# ---- 8. Guards on the reviser's edits ---------------------------------------
# A revision is rejected (and requested again) if any edited block contains one
# of these terms (case-insensitive, whole words).
FORBIDDEN_TERMS <- c("prevalence", "GAM", "MUAC", "WHZ", "weight-for-height",
                     "IPC AMN", "acute malnutrition phase", "caseload",
                     "caseloads", "nutrition survey", "nutrition surveys")
# TRUE: edits may not name individual districts, so the prompt stays a set of
# general rules mapping characteristics to priors.
FORBID_DISTRICT_NAMES_IN_EDITS <- TRUE
