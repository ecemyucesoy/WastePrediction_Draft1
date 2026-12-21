# Task: revise a prior-elicitation prompt

You are improving a prompt. The prompt instructs another LLM (the "elicitor") to produce Beta prior distributions for three parameters (p, γ, ω) of a Bayesian model of Severe Acute Malnutrition (SAM) for 74 districts of Somalia. The priors are then updated with each district's observed data. The elicitor searches the web and uses its own knowledge.

## How a prompt is scored (lower is better)

misfit = − Σ over districts of ln p(D_i | priors), the negative log marginal likelihood of the training observations. It rewards priors that put probability where the data turn out to be, and penalises priors that are confidently wrong. Repeated runs of the same prompt differ by about 21 nats, so smaller differences are not evidence. A revision is kept only if it lowers the misfit by clearly more than that.

## What you may change

Only the text inside these editable blocks: extract, p_factors, gamma_factors, omega_factors, prior_guidance. In the prompt below they are the text between `<!-- EDITABLE:name -->` and `<!-- /EDITABLE:name -->`. Everything else is fixed and will be restored.

1. Say which district characteristics matter for a parameter and in which direction. Do not give values, ranges, numbers or percentages for any parameter or prior.
2. The diagnostics name districts so that you can see which characteristics go with poor fit. Your edits must not name districts, regions, rivers or other places, or describe a place so that it is identifiable. Write rules that apply to every district with a characteristic.
3. Do not use any of these terms: GAM, SAM prevalence, GAM prevalence, prevalence of acute malnutrition, malnutrition prevalence, malnutrition rate, malnutrition rates, wasting, MUAC, WHZ, weight-for-height, oedema, IPC AMN, IPC Acute Malnutrition, acute malnutrition phase, caseload, caseloads, children in need of treatment, admission, admissions, nutrition survey, nutrition surveys, SMART survey, SMART surveys, nutrition assessment, nutrition assessments. Priors must rest on district characteristics, never on malnutrition outcome data.
4. Deleting text that does not help is as valid as adding text that does. When two prompts fit equally well, the shorter one is chosen.
5. A block may be left empty.
6. Do not contradict the fixed parts of the prompt.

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

Before generating any priors, use web search to find information from the following sources. For each source, extract district- and region-level information about **structural and chronic** conditions: livelihood zone characteristics, endemic food system functionality, long-run programme presence and access, and persistent population vulnerability. Apply the separation rule above to every source.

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

mean misfit 3173.6 nats over 5 runs; 2028 words

## Recent history (most recent last)

- iter_002: misfit 3191.7 nats, 2070 words - rejected - The revision makes low exit probabilities depend on evidence of prolonged barriers to recovery and reserves elevated incidence for hardship that persistently reaches a substantial share of children. It also distinguishes district-wide monthly swings from chronic hardship and asks for less concentrated priors when evidence is indirect.
- iter_003: misfit 3221.0 nats, 1972 words - rejected - I made low p depend on evidence that barriers prolong the condition, rather than on limited programme access alone. For γ and ω, I separated persistent gaps in household food access from recurring disruptions and accounted for how widely each reaches children across the district.
- iter_004: misfit 3200.8 nats, 2109 words - rejected - I separated factors that affect entry from those that affect exit, and made district-wide incidence depend on who remains exposed after accounting for food and income buffers. I also distinguished synchronized monthly disruptions from persistent hardship and tied prior concentration to the strength of the evidence.
- iter_005: misfit 3179.0 nats, 1992 words - rejected - I made routine recovery and other exit pathways count even where formal care is limited, and tied higher district-wide incidence to persistent exposures that reach many children. I separated those exposures from recurring disruptions that move monthly incidence and added guidance on prior concentration.
- iter_006: misfit 3166.0 nats, 1942 words - rejected - I separated exit from full recovery and new onset from ongoing vulnerability. I also distinguished persistent hardship from disruptions that move together across the district, so the same evidence does not automatically raise both γ and ω.
- iter_007: misfit 3163.0 nats, 1998 words - rejected - I distinguished short-term exit from lasting recovery and made incidence depend on how long livelihood disruptions interrupt children’s food access after household buffers are considered. I also clarified when shared disruptions raise monthly variability despite functioning markets, and when weak evidence should widen a prior rather than shift it.
- iter_008: misfit 3218.3 nats, 1999 words - rejected - I made routine exit pathways count even where formal care is sparse, and distinguished persistent hardship from conditions that repeatedly trigger new episodes. The revision also separates widespread monthly disruptions from local shocks and uses weaker evidence to widen priors rather than force districts into high or low tiers.
- iter_009: misfit 3160.7 nats, 2047 words - rejected - I separated restrictions on outside programme delivery from the recovery options families can actually use, and made sustained gaps in food and basic services—not overlapping risk labels—the basis for higher incidence. The revision also distinguishes shocks that affect many households at once from local disruptions and keeps weak evidence from producing extreme or tightly concentrated priors.

## Diagnostics for the current prompt, by district

Parameters across districts ("posterior" = prior updated on the training data):
- p: median prior mean 0.225; median posterior mean 0.299; posterior mean above prior mean in 70 of 74 districts
- gamma: median prior mean 0.011; median posterior mean 0.00722; posterior mean above prior mean in 5 of 74 districts
- omega: median prior mean 0.00675; median posterior mean 0.00546; posterior mean above prior mean in 32 of 74 districts

The 10 worst-fitting districts (lowest ln p(D|prior)):
- Banadir: ln p(D|prior) = -61.7. p prior 0.38 -> post 0.403; gamma prior 0.013 -> post 0.0122; omega prior 0.00701 -> post 0.00821. Elicitor reasoning: Mogadishu's diversified markets and hospital network support a relatively high p, but protracted displacement and reliance on insecure casual income keep gamma elevated. Changes in arrivals, evictions, staple prices, and urban wages support higher omega despite the city's multiple supply routes. ([somalia.un.org](https://somalia.un.org/sites/default/files/2020-02/IOM-Somalia-Consolidated-Appeal-20
- Baydhaba: ln p(D|prior) = -54.2. p prior 0.34 -> post 0.368; gamma prior 0.014 -> post 0.0117; omega prior 0.00901 -> post 0.0101. Elicitor reasoning: The regional market and documented hospital and stabilization services support a higher p, while longstanding displacement and reliance on casual work keep gamma elevated despite productive sorghum areas nearby. Rain-fed production, staple-price cycles, and repeated arrivals into settlements support high omega. ([somalia.un.org](https://somalia.un.org/sites/default/files/2020-02/IOM-Somalia-Consol
- Hargeysa: ln p(D|prior) = -52.2. p prior 0.38 -> post 0.368; gamma prior 0.005 -> post 0.00436; omega prior 0.0025 -> post 0.00294. Elicitor reasoning: Diversified urban employment, trade, and referral options support a high p and a relatively low gamma, without assuming that displaced households share those advantages. Market diversity buffers seasonal shocks, while food-price changes and settlement arrivals keep omega above the lowest tier. ([somalia.un.org](https://somalia.un.org/sites/default/files/2020-02/IOM-Somalia-Consolidated-Appeal-2018
- Gaalkacyo: ln p(D|prior) = -51.8. p prior  0.3 -> post 0.344; gamma prior 0.011 -> post 0.00945; omega prior 0.00701 -> post 0.00601. Elicitor reasoning: A major market and hospital services support a relatively high p, while longstanding displacement and dependence on casual work or livestock markets keep gamma elevated. Changes in displacement, road security, and dry-season purchasing power support higher omega despite the market's size. ([somalia.un.org](https://somalia.un.org/sites/default/files/2020-02/IOM-Somalia-Consolidated-Appeal-2018.pdf?
- Jamaame: ln p(D|prior) = -50.3. p prior 0.16 -> post 0.245; gamma prior 0.015 -> post 0.00658; omega prior 0.01 -> post 0.00672. Elicitor reasoning: Lower Juba gravity irrigation and rain-fed maize create substantial production opportunities, but repeated flood exposure and restricted rural access make farm incomes and recovery services less dependable. Crop losses, seasonal labor demand, and episodes of displacement support high omega. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-April-2015.pdf))
- Bossaso: ln p(D|prior) = -50.2. p prior 0.312 -> post 0.345; gamma prior 0.008 -> post 0.0081; omega prior 0.004 -> post 0.00434. Elicitor reasoning: Port trade and urban services support a relatively high p, while displaced and low-income households that rely on purchased food prevent gamma from being set as low as in more diversified urban populations without comparable displacement pressure. Changes in port-linked earnings, import prices, and arrivals support moderate omega. ([dtm.iom.int](https://dtm.iom.int/sites/g/files/tmzbdl1461/files/r
- Belet Weyne: ln p(D|prior) = -49.9. p prior 0.31 -> post 0.348; gamma prior 0.013 -> post 0.0111; omega prior 0.01 -> post 0.0105. Elicitor reasoning: Shabelle farming, trade, and a regional service hub offer more food and recovery options than remote river settlements, but frequent inundation and displacement erode those advantages. Flood timing changes farm wages, food supply, and population movements together, supporting high omega. ([fao.org](https://www.fao.org/emergencies/resources-repository/news/detail/Improving-flood-response-in-Somalia
- Borama: ln p(D|prior) = -49.3. p prior 0.32 -> post 0.331; gamma prior 0.004 -> post 0.00397; omega prior 0.0025 -> post 0.00421. Elicitor reasoning: A regional service town linked to northwestern farms and trading routes has several sources of food, income, and referral care. Rain-fed cereal and livestock cycles affect the hinterland, but the town market buffers much of that variation, supporting low omega.
- Burco: ln p(D|prior) = -48.5. p prior 0.35 -> post 0.348; gamma prior 0.006 -> post 0.00467; omega prior 0.0035 -> post 0.00399. Elicitor reasoning: A major livestock market and urban service base improve purchasing and referral options, while surrounding agropastoral and Hawd households retain exposure to drought. Seasonal milk production, crop output, and livestock purchasing power support moderate omega rather than the higher scale used for isolated pastoral areas. ([fsnau.org](https://fsnau.org/downloads/Somalia-Livelihood-Profiles-30-June
- Kismaayo: ln p(D|prior) = -48.2. p prior 0.352 -> post 0.392; gamma prior 0.012 -> post 0.00988; omega prior 0.0075 -> post 0.00783. Elicitor reasoning: Port trade and documented hospital and stabilization services support relatively high p, while protracted displacement and unstable earnings keep gamma elevated. Repeated arrivals, evictions, and changes in regional food supply support higher omega than port access alone would imply. ([somalia.un.org](https://somalia.un.org/sites/default/files/2020-02/IOM-Somalia-Consolidated-Appeal-2018.pdf?utm_s

## Your answer

Return **only** a JSON object, with no text before or after it:

{"change_summary": "<one or two sentences: what you changed and why>", "blocks": {"<block name>": "<full new text of that block>", ...}}

The "blocks" object must contain every editable block name exactly once.
