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
- Livelihood zone classification and its structural implications for food access, dietary diversity, and seasonal vulnerability
- Chronic IPC **Acute Food Insecurity** phase baseline across the period (the typical background level, not peak crisis values)
- Long-run CMAM programme presence and coverage, health system density
- Chronic humanitarian access level: whether the district has been consistently accessible, sporadically accessible, or chronically inaccessible
- Structural displacement hosting or origin patterns
- Whether SAM in this district is characteristically acute-and-fatal or chronic-and-persistent, judged from livelihood type, endemic disease burden, and programme access, never from outcome data
- The recurring drivers of month-to-month variation in new SAM cases: seasonality of food availability and disease, rainfall and flood variability, displacement flows, conflict volatility, and instability in food prices or market access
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
Structural factors **increasing** p:

- Longstanding, well-functioning CMAM programme with high coverage and supply chain reliability
- Structurally high endemic disease burden (AWD, measles) that chronically elevates case fatality
- High spontaneous recovery in less severe cases typical of this livelihood zone

Structural factors **decreasing** p:

- Chronic, persistent SAM without acute mortality — children remain malnourished for extended periods
- Chronically absent CMAM services with no alternative recovery pathway
- Settings where SAM is endemic and stable rather than acute and episodic
<!-- /EDITABLE:p_factors -->

---

**γ — monthly incidence rate**

New SAM cases entering per month, expressed as a fraction of the under-5 population (not a percentage, and per month, not per year). Bounded between 0 and 1.

<!-- EDITABLE:gamma_factors -->
Structural factors **increasing** γ:

- Pastoral or agropastoral livelihood zones with high market dependence and structurally limited dietary diversity
- Chronic IPC Acute Food Insecurity Phase 3+ baseline
- Structurally large IDP populations with endemic nutritional vulnerability
- Chronic conflict or insecurity persistently reducing agricultural and livelihood activity
- Riverine zones with structurally embedded recurrent flood vulnerability

Structural factors **decreasing** γ:

- Diversified livelihoods with multiple food access pathways
- Urban or peri-urban zones with functional market access and dietary diversity
- Historically stable districts with relatively well-served populations (e.g. highland or coastal fishing areas)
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
Structural factors **increasing** ω:

- Pronounced, recurring seasonal changes in food availability, disease exposure, or livelihood conditions (e.g. lean seasons between Gu and Deyr harvests)
- Recurrent drought, rainfall, or flood variability that causes genuine fluctuations in new SAM cases
- Volatile displacement inflows and outflows that repeatedly change the population at risk
- Conflict volatility and repeated disruptions to markets, livelihoods, humanitarian assistance, or physical access to food
- Unstable food prices, agricultural production, or income

Structural factors **decreasing** ω:

- Relatively stable food access, markets, livelihoods, and humanitarian support across months
- Limited exposure to seasonal or recurrent climatic shocks
- Stable displacement and conflict conditions
- Diversified or resilient livelihood systems that smooth seasonal changes in food access
<!-- /EDITABLE:omega_factors -->

Do not use survey coverage, sample size, survey frequency, field-team access, measurement consistency, the presence of FSNAU or other survey infrastructure, or the variability of reported prevalence across surveys to set ω.

---

## Step 3: Prior Distributions

**Distributions:**

- `p ~ Beta(a_p, b_p)`
- `γ ~ Beta(a_γ, b_γ)`
- `ω ~ Beta(a_ω, b_ω)`

<!-- EDITABLE:prior_guidance -->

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

score 12045.8 = misfit 2474.9 + length penalty 9570.9 (3237 tokens, 2.96 nats per token)

## Recent history (most recent last)

(none yet)

## Diagnostics for the current prompt

Parameters across districts ("posterior" = prior updated on the training data):
- p: median prior mean 0.172; median posterior mean 0.147; posterior mean above prior mean in 10 of 49 districts
- gamma: median prior mean 0.00567; median posterior mean 0.00795; posterior mean above prior mean in 39 of 49 districts
- omega: median prior mean 0.00383; median posterior mean 0.00888; posterior mean above prior mean in 48 of 49 districts

Training accuracy, each point predicted from earlier points only: RMSE 1.08e+03; MAE  637; MAD  311; MAPE 43.1; CRPS  496; wRMSE_pop 1.62e+03; bias_pred_over_obs 0.89; mean_log_pred -8.39

The 10 worst-fitting districts:
- Baydhaba: ln p(D|prior) = -69.8. p prior 0.28 -> post 0.17; gamma prior 0.00897 -> post 0.00986; omega prior 0.00603 -> post 0.0165. Elicitor reasoning: Bay's sorghum and livestock economy feeds a major market, but the district's long-running displacement settlements contain households with little land and irregular earnings. Hospital and partner services support faster recovery-related exit than in surrounding rural districts; crop-labor seasons, staple-price swings, and recurring arrivals from the hinterland raise incidence variability. ([fsnau.
- Borama: ln p(D|prior) = -64.5. p prior 0.279 -> post 0.233; gamma prior 0.0024 -> post 0.00527; omega prior 0.000999 -> post 0.00728. Elicitor reasoning: An urban market drawing on the northwestern agropastoral economy provides both purchased food and access to regional crop production. Town health infrastructure supports faster recovery-related exit than in dispersed Awdal settlements, while diversified trade limits the effect of any one crop or rainfall season on monthly arrivals. ([fsnau.org](https://fsnau.org/downloads/Somalia-Livelihood-Profil
- Hargeysa: ln p(D|prior) = -63.3. p prior 0.31 -> post 0.249; gamma prior 0.00336 -> post 0.0065; omega prior 0.00161 -> post 0.00513. Elicitor reasoning: A diversified urban economy and multiple supply routes buffer food access, although displacement settlements and low-income households remain dependent on purchased food. Referral infrastructure supports faster recovery-related exit, while the breadth of urban markets dampens seasonality despite changes in cash income and pastoral arrivals. ([fsnau.org](https://fsnau.org/downloads/Somalia-Liveliho
- Belet Weyne: ln p(D|prior) = -62.9. p prior 0.24 -> post 0.178; gamma prior 0.00798 -> post 0.00924; omega prior 0.00702 -> post 0.0165. Elicitor reasoning: The regional market and Shabelle floodplain supply food and farm work, but river overflow repeatedly displaces households and damages food and income sources. Town services favor faster recovery than in isolated Hiraan districts, while floods, flood-related movement, and low-water interruptions to irrigated farming favor very high arrival variability. ([fsnau.org](https://fsnau.org/downloads/Somal
- Berbera: ln p(D|prior) = -59.0. p prior 0.281 -> post 0.182; gamma prior 0.00265 -> post 0.0058; omega prior 0.00119 -> post 0.00812. Elicitor reasoning: Port trade and wage work diversify food access relative to the surrounding Guban and West Golis pastoral economy. Documented town health services support a higher exit center, and imported supplies buffer local rainfall swings, although livestock export cycles and dry-season water costs still affect arrivals. ([fsnau.org](https://fsnau.org/downloads/Somalia-Livelihood-Profiles-30-June-2016.pdf#pag
- Zeylac: ln p(D|prior) = -58.8. p prior 0.179 -> post 0.14; gamma prior 0.00417 -> post 0.00545; omega prior 0.00261 -> post 0.0176. Elicitor reasoning: Guban pastoral households have access to the Djibouti trade corridor, which buffers some local production shortfalls without removing dependence on purchased grain. Referral remains a challenge for dispersed settlements, and dry-season water costs and border trading conditions sustain moderate arrival variability. ([fsnau.org](https://fsnau.org/downloads/Somalia-Livelihood-Profiles-30-June-2016.pd
- Garoowe: ln p(D|prior) = -57.1. p prior 0.29 -> post 0.172; gamma prior 0.00371 -> post 0.00718; omega prior 0.00199 -> post 0.00762. Elicitor reasoning: Urban trade and services diversify food access relative to the surrounding Hawd and northern pastoral areas, though displaced households have weaker purchasing-power buffers. Town referral options support a relatively high exit prior, and diversified supply limits arrival variability without eliminating effects from inflows and pastoral price cycles. ([fsnau.org](https://fsnau.org/downloads/Somali
- Ceel Barde: ln p(D|prior) = -57.0. p prior 0.151 -> post 0.079; gamma prior 0.00743 -> post 0.00915; omega prior 0.0044 -> post 0.0184. Elicitor reasoning: Southern inland pastoral households rely on livestock and purchased cereals, with long distances to dry-season water and larger markets. Sparse Bakool health infrastructure favors slower recovery-related exit; rainfall and water-price swings raise monthly variability even without assuming large displacement inflows. ([fsnau.org](https://fsnau.org/downloads/Somalia-Livelihood-Profiles-30-June-2016.
- Gaalkacyo: ln p(D|prior) = -56.9. p prior 0.311 -> post  0.2; gamma prior 0.00676 -> post 0.0112; omega prior 0.00452 -> post 0.00606. Elicitor reasoning: An urban trading hub buffers some pastoral food shocks, but displacement settlements and households dependent on casual earnings remain vulnerable. Documented inpatient and outpatient care supports faster recovery-related exit, while displacement, insecure access, and seasonal changes in livestock and staple prices sustain substantial arrival variability. ([fsnau.org](https://fsnau.org/downloads/S
- Kismaayo: ln p(D|prior) = -56.6. p prior 0.262 -> post 0.174; gamma prior 0.00702 -> post 0.00934; omega prior 0.0052 -> post 0.0102. Elicitor reasoning: Port trade and a mixed coastal and agricultural catchment diversify food supply, but persistent displacement and returnee hosting leave many households reliant on informal work and purchased food. Town and partner services favor faster recovery-related exit, while shifts in settlement populations and disruptions in the Lower Juba farm and market catchment raise arrival variability. ([fsnau.org](ht

## Your answer

Return **only** a JSON object, with no text before or after it:

{"change_summary": "<one or two sentences: what you changed and why>", "blocks": {"<block name>": "<full new text of that block>", ...}}

The "blocks" object must contain every editable block name exactly once.
