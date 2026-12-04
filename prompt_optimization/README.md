# Prompt optimisation for LLM-elicited priors (empirical Bayes)

## What is in this folder

| File | What it is | Do you edit it? |
|---|---|---|
| `config.R` | settings | only the `MODE` line |
| `data/sam_counts.csv` | your data, already built from `Final_Clean_Dataset.csv` | no |
| `make_sam_counts.R` | rebuilds `data/sam_counts.csv` if your dataset changes | no |
| `prompts/elicitor_prompt.md` | your prompt, with the editable blocks marked | no |
| `prompts/reviser_instructions.md` | the instructions given to the LLM that rewrites the prompt | no |
| `run_optimization.R` | the training loop | no |
| `evaluate_test.R` | the final test on 2021-1 and 2021-7 | no |
| `functions.R` | everything else | no |

## One-time setup (free: Ollama on your own computer)

### 1. Install Ollama and the model
1. Download Ollama for Windows from **ollama.com/download** and install it. It then runs in the background; you'll see its icon near the clock.
2. Open **PowerShell** (Start menu, type "PowerShell") and run:
   ```
   ollama pull gpt-oss:20b
   ```
   This downloads the model, about 14 GB, once.
3. Optional check: `ollama run gpt-oss:20b "Say hello"` should answer. Type `/bye` to leave.

### 2. Get the free web-search key
The model runs on your computer, but its web searches go through Ollama's search service, which needs a free account.
1. Create an account at **ollama.com**.
2. Go to **ollama.com/settings/keys**, create a key, and copy it.

### 3. Store the key where R can find it (never inside the code)
In RStudio's console:
```r
file.edit("~/.Renviron")
```
Add this line, using your own key, and save:
```
OLLAMA_API_KEY=your-key-here
```
Restart R (Session > Restart R). `nzchar(Sys.getenv("OLLAMA_API_KEY"))` should print TRUE.

### 4. Install the R packages
```r
install.packages(c("jsonlite", "httr2", "reticulate"))
```
The token counter (Python's `tiktoken`) installs itself the first time the real run starts. If it doesn't, run `reticulate::py_install("tiktoken")` and restart R.

### If you later want a paid model instead
In `config.R`:
- set `REAL_PROVIDER` to `"anthropic"` or `"openai"`;
- change the two model IDs;
- set `REAL_TOKENIZER` (`"gpt2"` for Claude, `"o200k_base"` for OpenAI).

Then put `ANTHROPIC_API_KEY=...` or `OPENAI_API_KEY=...` in `.Renviron`. Those APIs are billed separately from Claude Pro or ChatGPT Plus.

## Running

Open RStudio, then **Session > Set Working Directory > Choose Directory...** and pick this folder.

**Step A: free dry run.** `config.R` comes with `MODE <- "dry_run"`. Run:
```r
source("run_optimization.R")   # about 10 minutes, no cost
source("evaluate_test.R")
```
If both finish and `runs/dry_run/` contains `final_prompt.md` and `test_summary.csv`, everything works.

**Step B: the real run.**
1. In `config.R` change the line to `MODE <- "real"` and save.
2. Restart R, set the working directory again, and run:
   ```r
   source("run_optimization.R")
   ```
   Ollama must be running (its icon near the clock). It runs for a long time: each prompt evaluation is one model call with web search for 74 districts, and on a laptop that can take tens of minutes. The console prints the time at each step, so you can see how long one evaluation takes on your machine. Keep the computer awake and plugged in.
3. If it stops for any reason, run the same line again. It continues where it stopped.
4. When it prints "Done", run:
   ```r
   source("evaluate_test.R")
   ```
Results are in `runs/run01/`: `final_prompt.md`, `history.csv` (every prompt tried and its score) and `test_summary.csv`. Each prompt, the LLM's reply and the priors are in `runs/run01/evals/`. Every message sent to the reviser is in `runs/run01/reviser/`.

## What is saved

`runs/run01/history.csv` has one row per prompt evaluation, in order. Its columns:
- `score`, `misfit` (−log marginal likelihood), `penalty` and `n_tokens` (the prompt's size);
- `accepted`, and the reviser's `change_summary`;
- the in-sample metrics below.

`runs/run01/evals/<label>/` holds one folder per evaluation:
- `prompt_with_markers.md` and `prompt_sent.md`: the prompt;
- `raw_response.txt`: the model's full reply;
- `priors.json`: the Beta(a, b) per district;
- `per_district.csv`: log marginal likelihood, effective sample size, prior and posterior means, the model's reasoning;
- `insample_points.csv`: every training point's prediction;
- `summary.json`: all of the above in one place.

`runs/run01/reviser/<label>/` holds every message sent to the reviser and its replies.

**In-sample metrics** are computed for training points 2–7 with the same definitions as your script:
- the point forecast is the predictive median;
- RMSE, MAE, MAD (median absolute error), MAPE, CRPS, population-weighted RMSE, and bias (predicted/observed);
- Rab Dhuure is excluded (`METRIC_EXCLUDE`).

They come in two versions:
- `fit_`: the posterior uses all 7 training points, as in your in-sample scores. Each point has already been used to fit, so these are optimistic.
- `onestep_`: each point is predicted from the earlier training points only. Its log densities add up to the marginal likelihood (checked: they agree to within 0.005).

Neither is used to choose prompts. Only the score is. `evaluate_test.R` reports the same metrics for 2021-1 and 2021-7.

## If something goes wrong with Ollama

- **"Connection refused" or "Failed to connect to localhost:11434":** Ollama isn't running. Start it from the Start menu.
- **Out of memory, or very slow:** in `config.R` set `OLLAMA_NUM_CTX <- 32768` and `WEB_SEARCH_MAX_USES <- 8`. Close other heavy programs. Then start a new run by changing `OUT_DIR`; don't mix settings within one run.
- **The model's JSON is invalid:** the script retries 3 times by itself. If it keeps failing, look at `raw_response.txt` in the newest folder under `runs/run01/evals/`.

## How it matches your existing model

- **Likelihood.** It is exactly `no_pooling_LLM_informed_priors_monthly.stan`: the same mean, the same variance, and the same fixed `pop_u5_ref` per district. The first observation comes from the latent P0 ~ lognormal(log 2000, 2). The marginal likelihood integrates over (p, gamma, omega, P0).
- **Training data.** The first 7 rounds (2017-7 to 2020-7). The test is 2021-1 and 2021-7, as in your LLO-2.
- **Test.** As in `.get_llo2_preds_tv`: the posterior from the 7 training points only; P_8 is predicted from the observed P_7, and P_9 from the observed P_8.
- **Rab Dhuure.** Its three missing rounds (2018-7, 2019-1, 2019-7) stay missing, and the transitions that touch them are skipped. Your script fills them with the mean of all its observed rounds, which includes the two test rounds.

## What happens, step by step

1. **Noise check.** The starting prompt is scored 5 times. The spread tells the script how much a score moves by chance.
2. **Scoring a prompt.**
   - The LLM returns Beta priors for all 74 districts.
   - For each district, the script computes the log marginal likelihood of its 7 training points.
   - score = −sum + (tokens + 1) × ln(V + 1). Lower is better.
3. **Loop.**
   - The reviser LLM sees the current best prompt, its score, the history, and the worst-fitting districts. It rewrites only the marked blocks.
   - A revision is rejected if it uses outcome terms or names a district.
   - The new prompt is scored and is kept only if it is better by more than chance.
   - The loop stops after 3 revisions in a row without improvement, or after 20 revisions.
4. **Final choice.** The 3 best prompts are re-scored 3 more times each, and the lowest average wins.

The marginal likelihood is computed by importance sampling around the posterior mode. On your data it matched a 4-million-draw brute-force estimate to within 0.01 to 0.02 nats. The settings in section 6 of `config.R` change only its precision. `PATIENCE`, `T_MAX`, `N_CALIB` and `N_FINAL_*` change only how hard the search works. None of these enter the objective.
