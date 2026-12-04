# Task: revise a prior-elicitation prompt

You are improving a prompt. The prompt instructs another LLM (the "elicitor") to produce Beta prior distributions for three parameters (p, γ, ω) of a Bayesian model of Severe Acute Malnutrition (SAM) for 74 districts of Somalia. The priors are then updated with each district's observed data.

## How a prompt is scored (lower is better)

score = misfit + complexity

- **misfit** = − Σ over districts of ln p(D_i | priors). This is the negative log marginal likelihood of each district's training observations under the priors the elicitor produced. Equivalently, it is the sum of one-step-ahead predictive log densities: each observation is predicted from the prior updated on the earlier observations only. It rewards priors that put probability where the data turn out to be, and penalises priors that are confidently wrong. Over-wide priors also lose, but less.
- **complexity** = (number of tokens in the full prompt + 1) × 10.82 nats. Every token you add costs 10.82 nats, and every token you remove saves the same amount. Add text only if you expect it to lower the misfit by more than it costs. Deleting text that does not help is a valid improvement.

## What you may change

You may change **only** the text inside the editable blocks: extract, p_factors, gamma_factors, omega_factors, prior_guidance. In the full prompt below, these are the text between `<!-- EDITABLE:name -->` and `<!-- /EDITABLE:name -->`. Everything else is fixed and will be restored exactly as it is, whatever you return.

Rules for your edits:

1. Write general rules that map district characteristics to priors. Do not name individual districts.
2. Do not use any of these terms: prevalence, GAM, MUAC, WHZ, weight-for-height, IPC AMN, acute malnutrition phase, caseload, caseloads, nutrition survey, nutrition surveys. The priors must stay based on district characteristics, never on malnutrition outcome data.
3. A block may be left empty (return an empty string).
4. Keep the existing parameter definitions in mind. Your text must not contradict the fixed parts of the prompt.

## The current prompt (editable blocks marked)

# District-Specific Bayesian Priors for SAM Burden Estimation in Somalia

## Your Task

You are generating informed Bayesian prior distributions for a statistical model estimating Severe Acute Malnutrition (SAM) burden across 74 districts of Somalia, covering the period 2017–2021.

Here is a list of the districts: Adan Yabaal, Afgooye, Afmadow, Baardheere, Badhaadhe, Baki, Balcad, Banadir, Bandarbeyla, Baraawe, Baydhaba, Belet Weyne, Belet Xaawo, Berbera, Borama, Bossaso, Bu'aale, Bulo Burto, Burco, Burtinle, Buuhoodle, Buur Hakaba, Cabudwaaq, Cadaado, Cadale, Caluula, Caynabo, Ceel Afweyn, Ceel Barde, Ceel Buur, Ceel Dheere, Ceel Waaq, Ceerigaabo, Dhuusamarreeb, Diinsoor, Doolow, Eyl, Gaalkacyo, Galdogob, Garbahaarey, Garoowe, Gebiley, Hargeysa, Hobyo, Iskushuban, Jalalaqsi, Jamaame, Jariiban, Jilib, Jowhar, Kismaayo, Kurtunwaarey, Laas Caanood, Laasqoray, Lughaye, Luuq, Marka, Owdweyne, Qandala, Qansax Dheere, Qardho, Qoryooley, Rab Dhuure, Saakow, Sablaale, Sheikh, Taleex, Tayeeglow, Waajid, Wanla Weyn, Xarardheere, Xudun, Xudur, Zeylac.

You will produce one **JSON output** containing informative prior hyperparameters for all 74 districts.

---

## Framing: what the priors must represent

The statistical model has **time-invariant parameters** — p, γ, and ω are assumed constant across the full 2017–2021 period for each district. The priors must therefore encode the **chronic, structural characteristics** of each district: its livelihood zone and food economy, endemic vulnerability, long-run humanitarian programme access, structural health system capacity, and persistent displacement patterns.

The prior for a district should reflect what a well-informed analyst would believe about that district's underlying nutritional environment in a typical period — the stable background conditions that persist across years. Year-to-year variation in outcomes is the province of the likelihood and the data.

---

## Required separation from the outcome data

The model will be estimated on district-level SAM prevalence observations from 2017–2021. Those observations update the priors you produce. If the same observations also shape your priors, they will be counted twice. **Your priors must therefore be based only on characteristics of each district, never on observed or reported acute malnutrition outcomes.**

You must **not** use, consult, or recall any of the following, for any year, from any source (including your own background knowledge):

- SAM or GAM prevalence estimates, by any indicator (weight-for-height z-score, MUAC, oedema, combined), including point estimates, confidence intervals, time series, averages, ranges, or rankings.
- Narrative descriptions of prevalence levels or their variation (e.g. "consistently Critical", "above the emergency threshold", "volatile across surveys", "among the highest rates in the country").
- IPC **Acute Malnutrition** (IPC AMN) phase classifications or maps, which are derived from GAM prevalence.
- Estimated or projected numbers of acutely malnourished children ("caseloads", "burden", "children in need of treatment") in humanitarian plans, appeals, or nutrition cluster documents. These are typically computed from the same prevalence surveys.
- Any other quantity calculated from, or chosen because of, the prevalence observations above.

Documents that contain these outcomes (e.g. FSNAU nutrition survey reports, post-seasonal technical releases, humanitarian response plans) may be used **only** for information that is clearly separable from them: livelihood structure, rainfall and climate, crop and livestock conditions, market prices, displacement, conflict, disease outbreaks, health service and programme presence, or humanitarian access. If you cannot confidently separate the contextual information from the outcome information, do not use that document.

If you notice that you are recalling a prevalence figure or a description of a district's malnutrition level, discard it and base the judgment on the contextual drivers alone. Your reasoning field must justify each prior using contextual characteristics only; it must not mention SAM or GAM levels, IPC AMN phases, or caseload figures.

---

## Step 1: Research

Before generating any priors, navigate to and read the following sources using browser tools. For each source, extract district- and region-level information about **structural and chronic** conditions: livelihood zone characteristics, endemic food system functionality, long-run programme presence and access, and persistent population vulnerability. Apply the separation rule above to every source.

### Sources

1. **FSNAU Livelihood Zone Profiles and Baseline Assessments** (https://fsnau.org/resources/tools): The primary structural source. These profiles characterise the chronic food economy, typical dietary patterns, income sources, market access, and vulnerability of each livelihood zone across Somalia's districts. They are designed to capture structural conditions independent of any particular season. Focus on: livelihood zone classification (agropastoral, pastoral, riverine, urban, IDP, coastal/fishing), chronic dietary diversity, typical food access patterns, structural income and asset vulnerability, and which districts structurally host large displaced populations.
2. **FEWS NET Somalia Livelihood Zone Map and Profiles** (https://fews.net/east-africa/somalia): FEWS NET maintains livelihood zone maps and profiles describing the structural economic and food access characteristics of each zone. Use these to characterise each district's underlying livelihood type and chronic vulnerability. Outlooks may be used for food security, climate, market, and displacement conditions, but not for their statements about acute malnutrition levels.
3. **FSNAU Post-Seasonal Technical Releases and Food Security Outlooks** (https://fsnau.org/publications): Use the multi-year sequence only for contextual evidence: recurring climatic conditions, crop and livestock performance, market prices, livelihood disruption, displacement, conflict, and programme access. IPC **Acute Food Insecurity** (IPC AFI) phases may be used; IPC Acute Malnutrition phases and any nutrition survey results in these documents may not.
4. **Health system and CMAM coverage assessments** — WHO, UNICEF, or Somalia MICS equivalent: Where accessible, use district- or region-level data on health facility density, skilled attendance, coverage of community-based management of acute malnutrition (CMAM), and chronic under-5 mortality to inform the structural p prior. Do not use any acute malnutrition prevalence figures these documents report.
5. **OCHA Somalia Humanitarian Access Reports** (https://www.unocha.org/somalia or ReliefWeb): Identify districts with persistent, structural access constraints — areas where Al-Shabaab presence, road infrastructure, or border conditions have chronically limited programme delivery across the period. Chronically inaccessible districts are more likely to have persistently poor CMAM coverage (lower p). Where access restrictions are themselves volatile, with repeated openings and closures that interrupt food assistance and markets, this is relevant to ω.
6. **Somalia displacement data** — UNHCR or IOM Displacement Tracking Matrix: Identify districts with structurally large IDP populations or persistent hosting patterns. Structural IDP concentration elevates γ through chronic nutritional vulnerability of displaced populations; repeated, large inflows and outflows are relevant to ω.

**FSNAU Nutrition Survey reports** (https://fsnau.org/sectors/nutrition) are restricted. Do not consult their prevalence tables, maps, trends, or summaries. Use them only for separable contextual information (e.g. morbidity patterns, programme presence), and only if the separation is clear; otherwise treat them as unavailable.

**If a source is inaccessible, note this explicitly and state what alternative information you used instead.**

### What to extract for each district

<!-- EDITABLE:extract -->
Mock guidance for extract - adjust priors to district characteristics.
<!-- /EDITABLE:extract -->

---

## Step 2: The Statistical Model

The model estimates SAM burden using a queueing-theory-inspired autoregressive structure. Biannual SAM prevalence counts follow:

```jsx
P_t | P_{t-6} ~ Normal(β₀ + β₁ · P_{t-6}, Var(P_t | P_{t-6}))
```

where:

```jsx
β₁ = (1 − p)⁶
β₀ = γ · pop_u5 · Σₛ₌₁⁶ (1 − p)^(6−s)
```

### Three parameters require district-specific priors

**p — monthly exit probability**

The probability a SAM case exits the SAM state each month, for any reason: recovery (with or without treatment), death, or loss to follow-up. Governs disease turnover; average time in SAM state ≈ 1/p months. Bounded between 0 and 1.

p is not a treatment success rate. A district with high mortality may have a high p not because children are recovering, but because they are dying quickly. Conversely, a district with poor treatment access may have a low p because children remain in SAM for extended periods without recovering.

<!-- EDITABLE:p_factors -->

<!-- /EDITABLE:p_factors -->

---

**γ — monthly incidence rate**

New SAM cases entering per month, expressed as a fraction of the under-5 population (not a percentage, and per month, not per year). Bounded between 0 and 1.

<!-- EDITABLE:gamma_factors -->
Mock guidance for gamma_factors - adjust priors to district characteristics.
<!-- /EDITABLE:gamma_factors -->

---

**ω — month-to-month variability of incidence (standard deviation)**

The standard deviation of the number of new SAM cases arriving in a month, expressed as a **fraction** of the under-5 population (the same scale as γ: a fraction, not a percentage). It is the total standard deviation of monthly arrivals, not an amount in excess of some baseline. It describes genuine variation in the disease process: how much the inflow of new cases rises and falls from month to month around the district's mean incidence γ.

ω does **not** represent prevalence measurement error, survey sampling uncertainty, survey quality or coverage, missing data, or uncertainty in your own judgment. Limited information about a district should make your prior for ω **wider**, not shift its centre upward.

This parameter enters the model's variance term as follows:

```jsx
π_old := (1 − p)^6
π_s   := (1 − p)^(6−s),   s = 1, …, 6

Var(P_t | P_{t-6}) = π_old (1 − π_old) · P_{t-6}
                   + Σₛ₌₁⁶ [ (γ · pop_u5) · π_s (1 − π_s) + (ω · pop_u5)² · π_s² ]
```

<!-- EDITABLE:omega_factors -->
Mock guidance for omega_factors - adjust priors to district characteristics.
<!-- /EDITABLE:omega_factors -->

Do not use survey coverage, sample size, survey frequency, field-team access, measurement consistency, the presence of FSNAU or other survey infrastructure, or the variability of reported prevalence across surveys to set ω.

---

## Step 3: Prior Distributions

**Distributions:**

- `p ~ Beta(a_p, b_p)`
- `γ ~ Beta(a_γ, b_γ)`
- `ω ~ Beta(a_ω, b_ω)`

<!-- EDITABLE:prior_guidance -->
Mock guidance for prior_guidance - adjust priors to district characteristics.
<!-- /EDITABLE:prior_guidance -->

---

## Step 4: Output Format

Produce **a JSON file**. Each entry has this structure:

```json
{
  "districts": [
    {
      "district": "DistrictName",
      "reasoning": "2-3 sentences describing the chronic structural factors — livelihood zone, endemic food system conditions, long-run programme access, structural displacement — that drive your priors for p and gamma, and the recurring process drivers — seasonality, climatic variability, displacement flows, conflict volatility, food-price instability — that drive omega. Do not refer to SAM/GAM prevalence, IPC Acute Malnutrition phases, caseload estimates, or survey quality.",
      "p": {"a": <float>, "b": <float>},
      "gamma": {"a": <float>, "b": <float>},
      "omega": {"a": <float>, "b": <float>}
    }
  ]
}
```

Output only the JSON. No text outside the JSON.

Name the file: `priors_llm.json`

## Score of the current prompt

score 22087.4 = misfit 4302.1 + complexity 17785.4 (1642 tokens)

## Recent history (most recent last)

- calib_01: score 26269.4 (misfit 4294.8 + penalty 21974.6, 2029 tokens) - ACCEPTED - starting prompt
- calib_02: score 26258.7 (misfit 4284.1 + penalty 21974.6, 2029 tokens) - ACCEPTED - starting prompt
- calib_03: score 26241.4 (misfit 4266.8 + penalty 21974.6, 2029 tokens) - ACCEPTED - starting prompt
- calib_04: score 26248.1 (misfit 4273.5 + penalty 21974.6, 2029 tokens) - ACCEPTED - starting prompt
- calib_05: score 26260.2 (misfit 4285.6 + penalty 21974.6, 2029 tokens) - ACCEPTED - starting prompt
- iter_001: score 22087.4 (misfit 4302.1 + penalty 17785.4, 1642 tokens) - ACCEPTED - mock edit

## Diagnostics for the current prompt

Across all districts ("posterior" = prior updated on the training data; it shows the direction the data pull):
- p: median prior mean 0.214; median posterior mean 0.197; posterior mean above prior mean in 31 of 74 districts
- gamma: median prior mean 0.0102; median posterior mean 0.0103; posterior mean above prior mean in 38 of 74 districts
- omega: median prior mean 0.00512; median posterior mean 0.00952; posterior mean above prior mean in 71 of 74 districts

The 10 districts with the worst fit (lowest ln p(D|prior)). Posterior means are reweighted prior draws and are unreliable when ESS is small (< 50):
- Baydhaba: ln p(D|prior) = -82.9 (ESS 3456). p prior 0.247 -> post 0.159; gamma prior 0.00803 -> post 0.00978; omega prior 0.00298 -> post 0.0161. Elicitor reasoning: mock
- Banadir: ln p(D|prior) = -81.8 (ESS 6293). p prior 0.232 -> post 0.207; gamma prior 0.0129 -> post 0.0152; omega prior 0.0045 -> post 0.0123. Elicitor reasoning: mock
- Belet Weyne: ln p(D|prior) = -77.2 (ESS 4546). p prior 0.327 -> post 0.23; gamma prior 0.00695 -> post 0.0108; omega prior 0.00324 -> post 0.0162. Elicitor reasoning: mock
- Kismaayo: ln p(D|prior) = -73.2 (ESS 7291). p prior 0.356 -> post 0.225; gamma prior 0.00994 -> post 0.014; omega prior 0.00412 -> post 0.0138. Elicitor reasoning: mock
- Xarardheere: ln p(D|prior) = -71.7 (ESS 4252). p prior 0.15 -> post 0.167; gamma prior 0.0176 -> post 0.0093; omega prior 0.0037 -> post 0.0148. Elicitor reasoning: mock
- Burco: ln p(D|prior) = -69.8 (ESS 4685). p prior 0.211 -> post 0.28; gamma prior 0.0178 -> post 0.00939; omega prior 0.00294 -> post 0.00711. Elicitor reasoning: mock
- Hargeysa: ln p(D|prior) = -68.3 (ESS 2962). p prior 0.225 -> post 0.249; gamma prior 0.00823 -> post 0.00694; omega prior 0.0101 -> post 0.00915. Elicitor reasoning: mock
- Jalalaqsi: ln p(D|prior) = -67.3 (ESS 7302). p prior 0.151 -> post 0.152; gamma prior 0.0154 -> post 0.014; omega prior 0.00521 -> post 0.0164. Elicitor reasoning: mock
- Bulo Burto: ln p(D|prior) = -66.8 (ESS 5105). p prior 0.212 -> post 0.187; gamma prior 0.0113 -> post 0.0127; omega prior 0.00343 -> post 0.0132. Elicitor reasoning: mock
- Zeylac: ln p(D|prior) = -66.5 (ESS 6046). p prior 0.194 -> post 0.182; gamma prior 0.00801 -> post 0.00904; omega prior 0.00333 -> post 0.0157. Elicitor reasoning: mock

## Your answer

Return **only** a JSON object, with no text before or after it:

{"change_summary": "<one or two sentences: what you changed and why>", "blocks": {"<block name>": "<full new text of that block>", ...}}

The "blocks" object must contain every editable block name exactly once.
