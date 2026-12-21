# Task: revise a prior-elicitation prompt

You are improving a prompt. The prompt instructs another LLM (the "elicitor") to produce Beta prior distributions for three parameters (p, γ, ω) of a Bayesian model of Severe Acute Malnutrition (SAM) for 74 districts of Somalia. The priors are then updated with each district's observed data. The elicitor searches the web and uses its own knowledge.

## How a prompt is scored (lower is better)

score = misfit + length penalty

- **misfit** = − Σ over districts of ln p(D_i | priors), the negative log marginal likelihood of the training observations. It rewards priors that put probability where the data turn out to be, and penalises priors that are confidently wrong.
- **length penalty** = − ln Q(prompt), the negative log probability of the prompt text under a language model. Every added sentence costs; deleting text that does not help is a valid improvement.

Your prompt is also judged on districts whose results you cannot see, so only general rules will help.

## What you may change

Only the text inside these editable blocks: extract, p_factors, gamma_factors, omega_factors, prior_guidance. In the prompt below they are the text between `<!-- EDITABLE:name -->` and `<!-- /EDITABLE:name -->`. Everything else is fixed and will be restored.

Rules for your edits:

1. Say which district characteristics matter for a parameter and in which direction. Do not give values, ranges, numbers or percentages for any parameter or prior.
2. Do not name districts, regions, rivers or other places, and do not describe a place so that it is identifiable. Do not write rules for special cases.
3. Do not use any of these terms: prevalence, GAM, MUAC, WHZ, weight-for-height, IPC AMN, acute malnutrition phase, caseload, caseloads, nutrition survey, nutrition surveys. Priors must rest on district characteristics, never on malnutrition outcome data.
4. A block may be left empty.
5. Do not contradict the fixed parts of the prompt.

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
Reliable treatment that reaches vulnerable households raises p; poor reach and barriers to recovery lower it. Facility presence alone is weak evidence of reach. Raise p for disease burden only where it plausibly accelerates death among affected children.
<!-- /EDITABLE:p_factors -->

---

**γ — monthly incidence rate**

New SAM cases entering per month, expressed as a fraction of the under-5 population (not a percentage, and per month, not per year). Bounded between 0 and 1.

<!-- EDITABLE:gamma_factors -->
Persistent food insecurity, poor dietary diversity, recurrent infection, and deprivation among displaced households raise γ. Reliable access to diverse foods lowers γ; functioning markets offer limited protection when households cannot afford what they sell.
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
Recurring swings in food prices, income, disease exposure, displacement, or aid access raise ω when they disrupt vulnerable households. Reliable support and livelihood buffers lower ω; steady hardship raises γ rather than ω.
<!-- /EDITABLE:omega_factors -->

Do not use survey coverage, sample size, survey frequency, field-team access, measurement consistency, the presence of FSNAU or other survey infrastructure, or the variability of reported prevalence across surveys to set ω.

---

## Step 3: Prior Distributions

**Distributions:**

- `p ~ Beta(a_p, b_p)`
- `γ ~ Beta(a_γ, b_γ)`
- `ω ~ Beta(a_ω, b_ω)`

<!-- EDITABLE:prior_guidance -->
Start from a shared baseline for each parameter and shift its centre in proportion to the strength and reach of district evidence. Weigh conditions across the district, not just its main town. Widen priors when evidence is sparse or drivers conflict.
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

score 11181.7 = misfit 2542.4 + length penalty 8639.3 (2813 tokens, 3.07 nats per token)

## Recent history (most recent last)

- iter_001: score 11181.7 (misfit 2542.4 + length 8639.3) - ACCEPTED - I shortened the guidance and emphasized effective treatment reach, household food access, and recurring monthly disruptions over facility counts or livelihood labels. A shared baseline and wider priors under weak or mixed evidence reduce overconfidence.
- iter_002: score 11237.0 (misfit 2588.5 + length 8648.5) - rejected - I emphasized continuity of care, household food affordability, and seasonal stresses that hit many vulnerable households at once. The shorter guidance keeps district adjustments cautious when evidence is sparse or conflicting.
- iter_003: score 11090.4 (misfit 2571.8 + length 8518.6) - rejected - I shortened the guidance and focused it on sustained treatment reach, household food affordability, and seasonal stresses that affect many households together. Shared baselines and wider priors under weak or conflicting evidence limit overconfidence.

## Diagnostics for the current prompt

Parameters across districts ("posterior" = prior updated on the training data):
- p: median prior mean 0.221; median posterior mean 0.15; posterior mean above prior mean in 2 of 49 districts
- gamma: median prior mean 0.00594; median posterior mean 0.00767; posterior mean above prior mean in 42 of 49 districts
- omega: median prior mean 0.00351; median posterior mean 0.00757; posterior mean above prior mean in 48 of 49 districts

Training accuracy, each point predicted from earlier points only: RMSE 1.06e+03; MAE  612; MAD  311; MAPE 40.1; CRPS  489; wRMSE_pop 1.58e+03; bias_pred_over_obs 0.858; mean_log_pred -8.65

The 10 worst-fitting districts:
- Baydhaba: ln p(D|prior) = -73.8. p prior 0.31 -> post 0.157; gamma prior 0.00777 -> post 0.00883; omega prior 0.00462 -> post 0.0149. Elicitor reasoning: Sorghum and livestock anchor the rural economy, but displaced settlements add persistent dependence on purchased food and insecure work. Established treatment services support faster exit near town without implying equivalent rural reach; harvest and wage swings and repeated arrivals raise omega. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-April-2015
- Belet Weyne: ln p(D|prior) = -67.3. p prior 0.28 -> post 0.174; gamma prior 0.00698 -> post 0.00866; omega prior 0.00501 -> post 0.0148. Elicitor reasoning: River farming and a regional market provide food and work, but large displaced settlements and unequal access to land and cash raise gamma. Urban referral options only partly offset rural barriers; repeated Shabelle flooding disrupts food production, roads, and settlement and strongly raises omega. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-April-20
- Borama: ln p(D|prior) = -64.4. p prior 0.329 -> post 0.266; gamma prior 0.0035 -> post 0.00656; omega prior 0.0017 -> post 0.00643. Elicitor reasoning: Urban commerce and access to northwestern crop and cross-border markets broaden food supply; rural and poorer households still face affordability constraints. The town's service base supports a cautiously higher p, while varied supply routes soften seasonal harvest and price shocks. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-April-2015.pdf))
- Hargeysa: ln p(D|prior) = -63.3. p prior 0.36 -> post 0.273; gamma prior 0.00435 -> post 0.00737; omega prior 0.002 -> post 0.00464. Elicitor reasoning: A diversified urban economy and strong regional facility base support a higher p and buffer food supply, but displaced households and poorer peri-urban residents face cost and access barriers. Multiple trade routes keep omega modest despite price and earnings shocks for households dependent on purchased food. ([moh.gov.so](https://moh.gov.so/so/wp-content/uploads/2024/08/Somalia-SARA-Report-2016.p
- Ceel Barde: ln p(D|prior) = -62.0. p prior 0.192 -> post 0.077; gamma prior 0.00631 -> post 0.00843; omega prior 0.00321 -> post 0.0161. Elicitor reasoning: Dry inland herding and dependence on purchased staples leave households with small herds and displaced families exposed to chronic affordability problems. Sparse service options and distances lower expected exit, while dry-season water and milk changes raise omega without assuming frequent border closures. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-
- Zeylac: ln p(D|prior) = -62.0. p prior 0.229 -> post 0.152; gamma prior 0.00467 -> post 0.00615; omega prior 0.00261 -> post 0.0158. Elicitor reasoning: Guban herding and proximity to Djibouti trade give households access to markets, but water costs and low herd ownership still constrain poorer families. Trade access does not establish rural care reach; seasonal water and milk changes raise omega moderately, with some cushioning from purchased supplies. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-Apr
- Kismaayo: ln p(D|prior) = -60.2. p prior 0.323 -> post 0.183; gamma prior 0.00632 -> post 0.00972; omega prior 0.00361 -> post 0.00928. Elicitor reasoning: Port markets and established treatment services support food supply and faster exit for households able to reach them, but displacement and return migration leave many families with precarious incomes and uneven care access. Arrival waves and shifts in wage and staple purchasing power raise omega, partly offset by varied urban supply. ([dtm.iom.int](https://dtm.iom.int/sites/g/files/tmzbdl1461/fil
- Berbera: ln p(D|prior) = -58.9. p prior 0.322 -> post 0.204; gamma prior 0.00414 -> post 0.00702; omega prior 0.00199 -> post 0.00732. Elicitor reasoning: Port trade diversifies urban food supply, whereas Guban herders and displaced households may still struggle to afford it. Town facilities and corridor connections raise p modestly; shifts in imported prices and dry-season livestock output remain relevant but are partly buffered by port supply. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-April-2015.pd
- Buur Hakaba: ln p(D|prior) = -58.7. p prior 0.201 -> post 0.133; gamma prior 0.00651 -> post 0.00832; omega prior 0.00369 -> post 0.0101. Elicitor reasoning: Rainfed sorghum and livestock support households, but poorer families rely on seasonal farm work and food purchases when stocks run low. Bay's road and access constraints limit care beyond town, and changes in crop yields and wages raise omega even without assuming a large recurring influx. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-April-2015.pdf))
- Xarardheere: ln p(D|prior) = -58.6. p prior 0.16 -> post 0.134; gamma prior 0.00693 -> post 0.00416; omega prior 0.00378 -> post 0.0125. Elicitor reasoning: Cowpeas, livestock, and coastal fishing give households several income sources, but poor market links and regional access constraints limit food purchases and continuous care. Seasonal crop and fishing interruptions support higher omega; uncertain local evidence on trade disruption keeps the distribution broad. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones

## Your answer

Return **only** a JSON object, with no text before or after it:

{"change_summary": "<one or two sentences: what you changed and why>", "blocks": {"<block name>": "<full new text of that block>", ...}}

The "blocks" object must contain every editable block name exactly once.
