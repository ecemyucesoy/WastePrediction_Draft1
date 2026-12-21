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

## All attempts so far (full text of their editable blocks, worst first, best last)

These are earlier versions of the editable blocks with their misfit. You may build on any of them, combine them, or start afresh. A single run's misfit is noisy, so a small advantage of one version over another may be chance.

### Attempt: iter_006 - misfit 3190.1 nats (mean of 1 run), 2017 words

**Block `extract`:**

Identify where under-five children live, including outlying and displaced settlements. For each major household group, compare what families can afford, the safety of their water, and whether they can start and continue care. Contrast ordinary months with recurring lean or disrupted months: record what changes, who is affected together, and which safeguards still work under stress. Distinguish documented barriers from missing records.

**Block `p_factors`:**

Raise p where dependable CMAM, outreach and referrals let children who need care start promptly and continue through recovery. Lower p where recurring travel barriers, supply interruptions or illness delay recovery and alternatives are scarce. A referral hub does not establish continuity in the communities it serves. Severe infection can raise p through fatal exits; where that mechanism competes with delayed recovery, avoid a strong shift without evidence of which mechanism dominates.

**Block `gamma_factors`:**

Raise γ where insecure earnings or unreliable own production repeatedly make diverse foods unaffordable, especially where the same children face unsafe water or recurrent illness. Persistent displacement raises γ when it leaves a substantial share of children exposed to those conditions. Recurring lean months raise γ when they add to hardship across the year. Lower γ where vulnerable households can reliably afford diverse foods and use safe water and preventive services. Stocked markets or a good harvest alone do not establish those protections.

**Block `omega_factors`:**

Raise ω when recurring shifts in food prices, wages, water safety, illness, displacement or assistance create large changes in exposure across months. Give particular weight to setbacks that coincide, such as rising staple prices and falling earnings, and to disruptions transmitted through shared markets or water systems. Predictable seasonal swings count even when annual conditions look stable. Lower ω where households demonstrably maintain purchasing power and safe water through recurring stress, or where setbacks are limited to small groups or occur at different times. Judge absolute district-wide swings, not relative changes within a subgroup; diversified supply alone does not buffer lost income.

**Block `prior_guidance`:**

Use a common starting judgment for structurally comparable districts. Shift each center according to the reach of the mechanism: children exposed for γ, children who need and can continue care for p, and children affected in the same months for ω. Count overlapping reports only once. Set concentration separately: even clear evidence of a driver may give weak evidence of its effect on the parameter. Keep credible alternatives meaningfully represented, especially when recovery and fatal exits compete or when the reach of recurring disruptions is uncertain. Do not set ω as a fixed share of γ.

### Attempt: iter_004 - misfit 3178.1 nats (mean of 1 run), 2063 words

**Block `extract`:**

- Identify where under-five children live, including underserved outskirts, outlying villages and displaced settlements. Compare what their households can reliably afford and reach: diverse foods, safe water, preventive services and care.
- Trace actual routes to care, including outreach, travel costs, referrals and interruptions in staffing or supplies. Distinguish documented gaps from missing records.
- Separate persistent barriers from recurring disruptions. Identify which households are affected together and which can draw on savings, substitutes or dependable assistance.

**Block `p_factors`:**

Raise p where continuous, reachable CMAM, outreach or referral care supports timely recovery among children most exposed to food insecurity and illness. A well-served center is weak evidence of faster exits if these children live beyond its effective reach. Lower p where documented barriers delay recovery and alternatives are scarce, but check whether mobile services or referral routes reach households despite sparse local facilities. Endemic severe infection can raise p through fatal exits; when delayed recovery and faster fatal exits are both plausible, avoid a strong shift in either direction.

**Block `gamma_factors`:**

Raise γ when households persistently cannot afford diverse foods, lack safe water or face repeated childhood infections. Give greater weight when distinct barriers affect the same children, as when insecure earnings coincide with poor sanitation and unreliable assistance. Persistent displacement matters through these conditions and the share of children exposed. Recurring lean months raise γ when they add to typical hardship, not merely because they contrast with better months. Lower γ where affordable diets and protective services reliably reach vulnerable households; stocked markets and nearby facilities alone do not show that they do.

**Block `omega_factors`:**

Raise ω when recurring lean periods, floods, price increases, loss of work, disease surges, displacement or aid interruptions change exposure for many children in the same months. Look for feedback across livelihoods: a poor season can cut wages or livestock earnings just as staple prices rise, even where shops remain stocked. Give more weight to sharp setbacks that recur under ordinary conditions than to steady hardship or exceptional crises. Lower ω where households can actually use stable earnings, affordable substitutes or dependable support, or where disruptions affect different groups at different times. Judge absolute district-wide swings, not proportional changes within a small group.

**Block `prior_guidance`:**

Use comparable structural conditions as the starting point. Reserve large shifts for evidence that the mechanism reaches the relevant children, and do not count repeated descriptions of the same barrier as separate evidence. Set concentration separately from the center: widen the prior when reach, buffering or competing mechanisms are unresolved. In particular, do not concentrate ω near low variability on the strength of stable food supply alone; retain meaningful weight on larger swings when recurring disruptions to purchasing power or services are documented but their reach is uncertain. Do not set ω as a fixed share of γ.

### Attempt: starting prompt - misfit 3173.6 nats (mean of 5 runs), 2028 words

**Block `extract`:**

- Livelihood zone classification and its structural implications for food access, dietary diversity, and seasonal vulnerability
- Chronic IPC **Acute Food Insecurity** phase baseline across the period (the typical background level, not peak crisis values)
- Long-run CMAM programme presence and coverage, health system density
- Chronic humanitarian access level: whether the district has been consistently accessible, sporadically accessible, or chronically inaccessible
- Structural displacement hosting or origin patterns
- Whether SAM in this district is characteristically acute-and-fatal or chronic-and-persistent, judged from livelihood type, endemic disease burden, and programme access, never from outcome data
- The recurring drivers of month-to-month variation in new SAM cases: seasonality of food availability and disease, rainfall and flood variability, displacement flows, conflict volatility, and instability in food prices or market access

**Block `p_factors`:**

Structural factors **increasing** p:

- Longstanding, well-functioning CMAM programme with high coverage and supply chain reliability
- Structurally high endemic disease burden (AWD, measles) that chronically elevates case fatality
- High spontaneous recovery in less severe cases typical of this livelihood zone

Structural factors **decreasing** p:

- Chronic, persistent SAM without acute mortality — children remain malnourished for extended periods
- Chronically absent CMAM services with no alternative recovery pathway
- Settings where SAM is endemic and stable rather than acute and episodic

**Block `gamma_factors`:**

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

**Block `omega_factors`:**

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

**Block `prior_guidance`:**

(empty)

### Attempt: iter_008 - misfit 3166.2 nats (mean of 1 run), 1994 words

**Block `extract`:**

For each major settlement and livelihood group, compare ordinary months with recurring difficult months. Identify where young children live, how households pay for food and water, and which services they can still use when earnings fall or travel is disrupted. Check whether facilities serve resident children as well as people referred from elsewhere. Distinguish documented barriers from missing records.

**Block `p_factors`:**

Raise p where children most likely to need care can start promptly and continue through recovery, including through dependable outreach and referrals. Lower p where repeated travel, cost or supply barriers interrupt care and alternatives are scarce. Judge effective reach among resident children, not the size of a referral hub or the number of facilities. Poor access can slow recovery, while severe infection without timely emergency care can hasten fatal exits; do not infer the net direction from remoteness or hardship alone.

**Block `gamma_factors`:**

Raise γ where insecure earnings or unreliable production repeatedly leave families unable to afford diverse foods, especially when the same children face unsafe water or recurring infection. Apply this to established low-income and displaced settlements even where markets are well supplied. Count recurring lean periods toward γ when they add to hardship across a typical year. Lower γ where dependable purchasing power or own production keeps diverse food accessible and safe water and preventive services reach vulnerable children.

**Block `omega_factors`:**

Raise ω when recurring changes in staple prices relative to wages, water safety, infection exposure, displacement or assistance produce large swings for many children at once. Check whether lean periods, floods or trade disruptions cut earnings just as food or water becomes more costly. Reliable deliveries can keep shops stocked without buffering these swings. Lower ω where households can maintain food access and safe water through recurring stress, or where disruptions affect small groups at different times. Judge the district-wide swing between ordinary and difficult months, not the severity of steady hardship or an exceptional crisis.

**Block `prior_guidance`:**

Use comparable structural conditions as shared anchors. Before making a large shift, ask whether the mechanism reaches the children relevant to that parameter and whether a documented buffer offsets it. Count overlapping reports once. Evidence that a barrier exists is not necessarily evidence of how strongly it changes a parameter; keep credible alternatives meaningfully represented when that link is uncertain. Elicit ω separately from γ, and do not treat missing evidence of disruption as evidence of stability.

### Attempt: iter_001 - misfit 3165.0 nats (mean of 1 run), 2032 words

**Block `extract`:**

- Identify the main livelihood and settlement groups, including displaced households and underserved rural and peri-urban communities. Assess typical food affordability, dietary diversity, water and sanitation, and reliance on insecure earnings.
- Distinguish nominal CMAM presence from sustained reach: check travel barriers, operating continuity, staffing and supplies.
- Separate persistent conditions from recurring disruptions. Note whether disruptions affect many households at once and whether savings, substitute supplies or dependable assistance cushion them.

**Block `p_factors`:**

Raise p where sustained, reachable CMAM and referral care support timely recovery across the district. Lower p where travel barriers, interruptions or unreliable supplies delay recovery and alternative care is limited. A well-served town does not establish effective reach in outlying villages or displaced settlements. Consider fatal exits where contextual evidence supports sustained exposure to life-threatening illness and delayed emergency care; poor access alone does not resolve the balance between delayed recovery and fatal exits. Do not infer exit speed from the typical pace of food shocks.

**Block `gamma_factors`:**

Raise γ where persistent food insecurity, poor dietary access, unsafe water or recurrent childhood illness increase risk. In displacement-hosting districts, weigh the share of children living in households with insecure earnings and poor basic services, not simply the presence of settlements. Lower γ where diverse foods are consistently affordable, livelihoods are resilient and basic services are broadly accessible. Functioning markets and diversified supply protect only households that can afford to use them. Judge livelihood types by these mechanisms, not by their labels.

**Block `omega_factors`:**

Raise ω where recurring lean seasons, crop or livestock losses, floods, staple-price rises, disease surges, sudden displacement or aid interruptions cause food access or illness exposure to change for many children at once. Diverse supply routes do not stabilize purchasing power when wages and prices move against households that buy most of their food. Lower ω where incomes, substitutes and dependable assistance smooth exposure across months or where shocks are localized and do not coincide. Persistent hardship can raise γ without raising ω; a favorable typical month does not rule out sharp swings. Judge absolute changes across the district's under-five population, not proportional swings within a small subgroup.

**Block `prior_guidance`:**

Start from a common structural judgment for comparable districts and move each prior centre only when the relevant mechanism is supported. Weigh subgroup evidence by the share of under-five children exposed and avoid counting correlated signs of the same mechanism as independent evidence. Keep priors broad when evidence is indirect, spatially coarse or conflicting; for ω, keep the upper tail plausible where recurring disruptions are documented but their reach is unclear. Do not tie ω to a fixed proportion of γ.

### Attempt: iter_003 - misfit 3163.2 nats (mean of 1 run), 2062 words

**Block `extract`:**

- Identify where under-five children live and how their households obtain food, income, safe water and care. Distinguish town centers, outlying settlements and displaced communities.
- Verify sustained CMAM reach through travel, cost, staffing, supply and referral evidence; distinguish documented gaps from missing records.
- Separate persistent hardship from ordinary seasonal swings and exceptional crises. Track which households face changes at the same time and which can actually use substitutes, savings or dependable assistance.

**Block `p_factors`:**

Raise p where continuous, reachable CMAM and referral care support timely recovery for children most exposed to food insecurity and infection. Lower p where travel costs, interrupted services or unreliable supplies delay recovery and alternatives are scarce. Weight access by where children needing care are likely to live, not by facility count or average access among all residents. Endemic illness and delayed emergency care can raise p through fatal exits; where faster fatal exits and slower recovery compete, keep both plausible rather than assigning a strong direction from hardship alone.

**Block `gamma_factors`:**

Raise γ where diverse foods are persistently unaffordable, safe water is unreliable or childhood infections recur. Count recurring lean periods toward higher typical incidence when they repeatedly add months of hardship; do not use an exceptional crisis as the baseline. Persistent displacement raises γ where it exposes a substantial share of children to insecure earnings, poor sanitation or unreliable support. Lower γ where nutritious foods remain affordable and protective services reliably reach vulnerable households. Judge markets by what households can buy, not just what sellers stock.

**Block `omega_factors`:**

Raise ω when ordinary lean seasons, swings in wages or staple prices, recurring floods, illness surges, displacement flows or aid interruptions change exposure for many children in the same months. Give more weight when several pressures peak together, such as falling earnings and rising food prices. Diverse supply routes can keep markets stocked without stabilizing what households can buy. Look beyond local rainfall: trade cycles and shocks elsewhere can affect local wages, prices and arrivals. Lower ω where stable earnings, affordable substitutes or dependable support smooth exposure, or where disruptions are staggered across groups. Judge absolute district-wide swings, not relative changes in a small group. Persistent hardship alone does not raise ω, but large swings need not come from exceptional crises.

**Block `prior_guidance`:**

Anchor districts with comparable conditions similarly. Set each centre from the balance and reach of the relevant mechanisms, and set concentration from the strength of the evidence. Do not turn broad livelihood labels, facility lists or repeated reports of the same fact into strong confidence. Check that each Beta gives meaningful probability to credible structural alternatives, including larger monthly swings where recurring disruptions are documented but buffering is uncertain. Missing evidence alone widens the prior without moving its centre. Do not set ω as a fixed proportion of γ.

### Attempt: iter_002 - misfit 3156.0 nats (mean of 1 run), 2044 words

**Block `extract`:**

- Identify where under-five children live and how their households typically obtain food, income, safe water and care. Distinguish resident and displaced households, and town centers from outlying settlements.
- Document sustained CMAM reach, including travel barriers, staffing, supplies and referral continuity. Distinguish confirmed service gaps from missing information.
- Separate persistent deprivation from recurring within-year disruptions. Record who is affected at the same time and what actually buffers their exposure.

**Block `p_factors`:**

Raise p for sustained, broadly reachable CMAM and referral care that support timely recovery. Lower p where documented barriers delay recovery and alternative care is scarce. A referral hub or a facility list alone warrants little upward adjustment; missing programme records alone warrant little downward adjustment. Endemic illness can raise p through fatal exits, but poor care access alone does not show whether fatal exits outweigh slower recovery. Where these mechanisms compete, keep both possibilities plausible rather than forcing a strong shift.

**Block `gamma_factors`:**

Raise γ where nutritious foods are persistently unaffordable, safe water is unreliable, or childhood infections recur. Give greater weight to persistent displacement when many children live in households with insecure earnings and limited services. Recurring lean periods and flood-related losses can raise typical incidence as well as change its timing when they repeatedly add months of hardship. Lower γ where diverse foods are reliably affordable and safe water and preventive services reach vulnerable households. Stocked markets, favorable harvests and functioning clinics are not by themselves evidence of these protections.

**Block `omega_factors`:**

Raise ω when recurring price jumps, wage losses, disruptions to water or aid, disease surges, or displacement flows change exposure for many children in the same months. Trace indirect effects: a localized harvest or trade disruption can affect many food-buying households through common prices or income losses, even when markets stay stocked. Lower ω when households can actually draw on stable earnings, affordable substitutes or dependable support, or when disruptions are localized and staggered. Judge absolute district-wide swings, not relative swings within a small group. Persistent hardship alone does not imply large swings, but a stable annual average does not rule them out.

**Block `prior_guidance`:**

Anchor each prior in conditions shared by comparable districts; make strong departures only with evidence for the specific mechanism and its reach. Weigh evidence by the share of children affected and count reports of the same mechanism only once. Before finalizing, check whether each Beta gives meaningful weight to credible alternative structural interpretations, not merely mathematical support. Keep faster and slower exits plausible when effective care is uncertain, and retain room for larger monthly swings when recurring disruptions are documented but their reach or buffering is unclear. Do not set ω as a fixed proportion of γ.

### Attempt: iter_005 - misfit 3153.9 nats (mean of 1 run), 2072 words

**Block `extract`:**

- Identify where under-five children live, how their households earn income and obtain food, and which groups face persistent barriers to safe water and care.
- Check whether CMAM and referrals are reachable and dependable in practice, including outreach, travel costs, staffing and supplies. Distinguish documented gaps from missing records.
- Trace recurring changes in wages, prices, water, illness, displacement and assistance. Note who is affected at the same time, how long disruptions last and what households actually use to cushion them.

**Block `p_factors`:**

Raise p where dependable CMAM, outreach and completed referrals support timely recovery for children most exposed to food insecurity and infection. Do not raise p for a referral hub unless those children can reach and continue care. Lower p where recurring barriers delay recovery and alternatives are scarce; sparse facilities alone do not establish poor reach if outreach works. Severe endemic infection can raise p through fatal exits, but poor access alone does not show whether faster fatal exits outweigh slower recovery.

**Block `gamma_factors`:**

Raise γ where households routinely depend on purchased food and insecure earnings, diverse foods remain unaffordable, or unsafe water and recurrent infection compound dietary constraints. Persistent displacement raises γ when these conditions affect a substantial share of children. Recurring lean periods, crop losses or interruptions in assistance also raise γ when they make hardship more common across months. Lower γ where dependable earnings or own production keep diverse foods accessible and safe water and preventive services reach vulnerable households. Do not lower γ for urban status or stocked markets alone.

**Block `omega_factors`:**

Raise ω where recurring price shifts, wage losses, seasonal production changes, floods, water outages, disease surges, displacement flows or aid interruptions change exposure for many children in the same months. Give extra weight when pressures coincide, such as rising staple prices and falling casual earnings, or when disruptions elsewhere reach many households through shared markets. Diverse supply routes may keep shops stocked without stabilizing purchasing power. Lower ω only when there is evidence that households can maintain food access and limit illness exposure through recurring stress, or that disruptions are localized or staggered. Judge absolute district-wide swings; steady hardship and a stable annual average say little about their size.

**Block `prior_guidance`:**

Start from comparable structural conditions and shift each center in proportion to the reach of the supporting mechanism. Use the share of children exposed for γ, effective care reach among the children most likely to need it for p, and the share affected at the same time for ω. Set concentration separately: indirect, coarse or conflicting evidence calls for broader priors, not stronger shifts. Check that faster and slower exits retain meaningful weight when recovery and fatal exits compete, and that larger monthly swings retain meaningful weight when recurring disruptions are documented but household buffers are unverified. Do not set ω as a fixed share of γ.

### Attempt: iter_007 - misfit 3146.4 nats (mean of 1 run), 1998 words

**Block `extract`:**

For each major settlement and livelihood group, identify where young children live, what their households can afford in ordinary and lean months, and whether safe water, assistance and care remain available when conditions worsen. Look beyond the district center. Record which disruptions recur, which groups they reach at the same time, and which safeguards still work under stress. Distinguish documented barriers from missing information.

**Block `p_factors`:**

Raise p where dependable CMAM, outreach and referrals enable timely, sustained care for children most likely to need it. Lower p where travel costs, interrupted supplies or unreliable referrals prolong recovery and alternatives are scarce. A referral facility supports an upward shift only to the extent that children can reach it and continue care. Severe infection can also raise p through fatal exits; where delayed recovery and faster fatal exits plausibly coexist, avoid a strong directional shift without evidence that either dominates.

**Block `gamma_factors`:**

Raise γ where insecure earnings or unreliable own production repeatedly make diverse foods unaffordable, especially when the same children face unsafe water or recurrent infection. Weight persistent displacement by the share of children living under those conditions, not by the presence of settlements alone. Recurring lean periods raise γ when they make deprivation more common across months. Lower γ where affordable diets, safe water and preventive services reliably reach vulnerable households. Stocked markets and good harvests do not establish that protection on their own.

**Block `omega_factors`:**

Raise ω when recurring shifts in prices, earnings, water safety, disease exposure, displacement or assistance change conditions for many children in the same months. Trace shared exposure: a harvest or trade disruption can raise food prices while cutting earnings, even where shops stay stocked. Predictable seasonal swings count. Lower ω where households demonstrably maintain food access and safe water through recurring stress, or where disruptions are localized or staggered. Judge absolute district-wide swings; steady hardship or a stable annual average is not evidence that those swings are small.

**Block `prior_guidance`:**

Start from comparable structural conditions and shift each center only for mechanisms with documented reach. Count overlapping indicators of the same mechanism once. Evidence can establish the direction of a shift without establishing its size; in that case, keep materially different effects plausible. Missing evidence should widen the prior rather than move its center. In particular, do not concentrate ω around small swings when recurring pressures are documented but household buffers are unverified. Elicit ω separately from γ.

### Attempt: iter_009 - misfit 3131.3 nats (mean of 1 run), 2032 words

**Block `extract`:**

Map where young children live and compare household conditions in ordinary months and during recurring lean periods or disruptions. Record who loses earnings, faces higher food or water costs, or loses access to care or assistance, and whether those setbacks coincide. Verify which households can actually use local services and which safeguards still work under stress. Distinguish documented gaps from missing evidence.

**Block `p_factors`:**

Raise p where dependable CMAM, outreach and referral pathways enable children most likely to need care to start promptly and continue through recovery. Lower p where transport costs, interrupted supplies or failed referrals repeatedly delay recovery and alternatives are scarce. A facility serving a wide catchment does not establish effective access for nearby underserved households; sparse facilities do not establish poor access where outreach works. Severe infections can raise p through fatal exits. If delayed recovery and faster fatal exits are both plausible, avoid a strong shift based on hardship alone.

**Block `gamma_factors`:**

Raise γ where insecure earnings or unreliable production leave diverse foods unaffordable, especially when the same children face unsafe water or recurrent infection. Apply this to established low-income households as well as displaced households, weighting each by the share of children exposed. Recurring lean periods, flood losses or interruptions in assistance raise γ when they add to deprivation across a typical year. Lower γ where vulnerable households can reliably afford diverse foods and use safe water and preventive services. Do not average away concentrated hardship by using district-wide market activity or service availability as a proxy for household access.

**Block `omega_factors`:**

Raise ω where recurring setbacks change exposure for many children in the same months. Trace how disruptions spread: crop losses or trade slowdowns can cut casual wages while staple prices rise; floods can disrupt earnings, safe water and transport together; repeated arrivals or evictions can interrupt assistance and water access. Predictable seasonal changes count even if annual conditions look stable. Lower ω where earnings, affordable substitutes, safe water or dependable assistance demonstrably cushion difficult months, or where disruptions are localized or staggered. Diverse supply routes alone do not establish that households can keep buying food. Judge absolute swings across the district, not proportional swings within a subgroup; steady hardship alone does not imply large swings.

**Block `prior_guidance`:**

Anchor structurally comparable districts together. Shift centers according to the reach of the relevant mechanism, not the number of reports describing it. Set concentration separately: evidence that a mechanism exists may not establish its net effect. Keep materially different effects plausible when reach or buffering is uncertain, especially where recurring disruptions are documented but household protection is not. Elicit ω separately from γ.

## Recent history (most recent last)

- iter_002: misfit 3156.0 nats, 2044 words - rejected - The revision gives less weight to facility presence and livelihood labels, and more weight to effective care, household purchasing power, and disruptions that reach many children at once. It also asks the elicitor to check that each prior gives meaningful weight to credible alternative conditions when district evidence is incomplete.
- iter_003: misfit 3163.2 nats, 2062 words - rejected - Separate effective care for children most likely to need it from the presence of services, and distinguish stocked markets from reliable household purchasing power. Give recurring, synchronized changes in food access and illness more weight for ω, while keeping prior concentration proportional to the strength of the evidence.
- iter_004: misfit 3178.1 nats, 2063 words - rejected - Distinguish services and food supplies that exist from those vulnerable households can reliably use. Give more weight to overlapping barriers for γ and to recurring disruptions that hit many households at once for ω, while tempering strong shifts in p based on facility presence or remoteness alone.
- iter_005: misfit 3153.9 nats, 2072 words - rejected - The revision distinguishes market supply from household purchasing power and referral capacity from dependable access to care. It gives more weight to recurring disruptions that affect many children at once and asks for broader priors when the reach of services or buffers is uncertain.
- iter_006: misfit 3190.1 nats, 2017 words - rejected - I replaced district-wide labels with checks on who can use services, who can afford food, and which households are hit by disruptions at the same time. The revision treats seasonal swings separately from persistent hardship and keeps priors from becoming overly narrow when the evidence describes conditions but not their effect on the parameter.
- iter_007: misfit 3146.4 nats, 1998 words - rejected - The revision distinguishes services and supplies that exist from those households can reliably use. It also asks the elicitor to separate what the evidence says about the direction of a shift from what it says about its size.
- iter_008: misfit 3166.2 nats, 1994 words - rejected - The revision separates referral capacity from sustained care and stocked markets from household purchasing power. It makes recurring disruptions to earnings, water and assistance explicit drivers of monthly variability and asks the elicitor to calibrate confidence in each effect separately from confidence that the underlying condition exists.
- iter_009: misfit 3131.3 nats, 2032 words - rejected - I made the district rules distinguish the services and supplies available at a hub from the conditions children actually face. I also gave recurring disruptions more weight when they cut earnings, raise costs, or interrupt essential services for the same households, even while markets remain open.

## Diagnostics for the current prompt, by district

Parameters across districts ("posterior" = prior updated on the training data):
- p: median prior mean 0.282; median posterior mean 0.307; posterior mean above prior mean in 43 of 74 districts
- gamma: median prior mean 0.00681; median posterior mean 0.00727; posterior mean above prior mean in 55 of 74 districts
- omega: median prior mean 0.0037; median posterior mean 0.00466; posterior mean above prior mean in 58 of 74 districts

The 10 worst-fitting districts (lowest ln p(D|prior)):
- Banadir: ln p(D|prior) = -63.2. p prior  0.4 -> post 0.351; gamma prior 0.00702 -> post 0.0103; omega prior 0.004 -> post 0.00685. Elicitor reasoning: Mogadishu's wholesale markets and treatment providers support food access and recovery, but large, longstanding displaced communities face insecure earnings and unequal access to care. Sustained hosting raises the incidence center, while swings in new arrivals, evictions and food purchasing power raise monthly variability. ([unicef.org](https://www.unicef.org/somalia/stories/mobile-relief-children
- Baydhaba: ln p(D|prior) = -55.5. p prior 0.386 -> post 0.34; gamma prior 0.00849 -> post 0.0104; omega prior 0.00452 -> post 0.00805. Elicitor reasoning: The town's market and service network offer better recovery opportunities than the surrounding villages, but sustained displacement from Bay and Bakool leaves many households reliant on casual work and food purchases. Sorghum harvest cycles, cereal prices and repeated inflows raise monthly variability. ([unhabitat.org](https://unhabitat.org/sites/default/files/download-manager-files/Baidoa%20City%
- Hargeysa: ln p(D|prior) = -53.4. p prior 0.425 -> post 0.354; gamma prior 0.00339 -> post 0.00403; omega prior 0.0014 -> post 0.00235. Elicitor reasoning: A large urban economy offers diversified markets, employment and referral options, but these do not guarantee comparable access for displaced and low-income peripheral households. Multiple supply routes buffer rainfall-related food shocks, leaving staple-price and settlement changes as the main reasons not to put variability lower. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Som
- Gaalkacyo: ln p(D|prior) = -52.1. p prior 0.364 -> post 0.346; gamma prior 0.00702 -> post 0.00921; omega prior 0.004 -> post 0.005. Elicitor reasoning: A major trading and referral town anchors the Hawd–Addun catchment, but persistent displaced communities depend heavily on informal incomes and do not have uniform access to care. Arrivals from drought- and conflict-affected areas, together with changes in livestock trade, favor elevated monthly variability. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Ma
- Borama: ln p(D|prior) = -51.7. p prior 0.429 -> post 0.362; gamma prior 0.0032 -> post 0.00415; omega prior 0.0014 -> post 0.00357. Elicitor reasoning: An urban market, nearby northwestern farms and cross-border supply give households alternatives when one source of food falters, and town-based care shortens referrals relative to rural Awdal. Gu and Karan crop cycles still affect prices and wages, but supply diversity moderates monthly variability. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-April-2
- Bossaso: ln p(D|prior) = -51.5. p prior 0.414 -> post 0.357; gamma prior 0.005 -> post 0.00821; omega prior 0.0023 -> post 0.00378. Elicitor reasoning: Port imports and trade diversify food supply and support town-based referrals, but displacement and insecure informal earnings leave some households exposed despite functioning markets. Imported staple prices, livestock export cycles and new arrivals keep variability above that of a more stable port population. ([fsnau.org](https://fsnau.org/downloads/Market-Data-Update-March-2019.pdf?utm_source=o
- Belet Weyne: ln p(D|prior) = -50.9. p prior 0.346 -> post 0.313; gamma prior 0.008 -> post 0.00955; omega prior 0.005 -> post 0.00829. Elicitor reasoning: Shabelle farming, trade and town services provide food and recovery pathways, but recurrent displacement and disrupted water access weaken those advantages for riverbank and displaced households. Flood-linked crop losses, disrupted water supplies and population movements favor a high variability center. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-Apr
- Kismaayo: ln p(D|prior) = -49.3. p prior 0.386 -> post 0.363; gamma prior 0.00678 -> post 0.0088; omega prior 0.00368 -> post 0.00628. Elicitor reasoning: The port, markets and urban services offer food and recovery pathways, while longstanding displaced and returning populations often depend on precarious earnings and uneven assistance. Flood-related arrivals from the Juba basin and changes in staple prices raise variability despite the port's supply buffer. ([unhabitat.org](https://unhabitat.org/knowledge/publications/kismayo-urban-profile-2020?ut
- Burco: ln p(D|prior) = -49.1. p prior 0.371 -> post 0.333; gamma prior 0.0047 -> post 0.00425; omega prior 0.0022 -> post 0.00333. Elicitor reasoning: A major livestock market and the surrounding Togdheer agropastoral economy give households access to trade and town-based services, although poorer herders remain dependent on purchased grain. Changes in animal prices and milk supply matter, but the town's trade network partly buffers local crop and pasture shocks. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Z
- Jamaame: ln p(D|prior) = -48.9. p prior 0.23 -> post 0.29; gamma prior 0.00854 -> post 0.00737; omega prior 0.005 -> post 0.0057. Elicitor reasoning: Lower Juba gravity irrigation supports maize and farm labor, but persistent insecurity and difficult rural access make both market participation and treatment continuity less reliable. Flood damage, seasonal loss of agricultural wages and displacement out of affected villages favor high variability. ([fsnau.org](https://fsnau.org/downloads/FSNAU-FEWSNET-Updated-Somalia-Livelihood-Zones-Map-April-2

## Your answer

Return **only** a JSON object, with no text before or after it:

{"change_summary": "<one or two sentences: what you changed and why>", "blocks": {"<block name>": "<full new text of that block>", ...}}

The "blocks" object must contain every editable block name exactly once.
