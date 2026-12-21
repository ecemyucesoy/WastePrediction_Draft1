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

### Attempt: iter_003 - misfit 3221.0 nats (mean of 1 run), 1972 words

**Block `extract`:**

- Identify how households obtain food and income in ordinary months, including own production, purchases, transfers, and fallback sources. Record which sources remain reliable when others fail.
- Distinguish persistent food insecurity, displacement, and access barriers from recurring changes in them. Note which groups of children are exposed and whether disruptions reach those groups at the same time.
- Record care that households can actually reach, including mobile services, referral routes, transport, and continuity of supplies. Note credible evidence of enduring conditions that speed recovery, delay recovery, or increase case fatality.

**Block `p_factors`:**

Raise p where reliable treatment, functioning referrals, or dependable household access to food and basic care support faster recovery. Raise p where persistent disease exposure credibly increases fatality among affected children; disease exposure alone does not establish that effect. Lower p where sustained barriers to both formal care and recovery outside programmes make prolonged illness likely. Sparse facilities or restricted humanitarian access alone are not enough to infer slow exit.

**Block `gamma_factors`:**

Lower γ where households can usually maintain adequate child diets through own production, affordable purchases, stable income, or dependable support. Raise γ where persistent gaps in food access or recurrent illness affect a substantial share of children. Weight those conditions by the share of children exposed, rather than by the visibility of displaced or isolated groups. Productive land, functioning markets, and aid buffer risk only where households can use them. Treat brief disruptions mainly as evidence for ω unless they recur often enough to worsen ordinary conditions.

**Block `omega_factors`:**

Raise ω when recurring lean seasons, floods, disease cycles, price or wage swings, access closures, or population movements change risk for many children at the same time. Lower ω when production, trade, incomes, or assistance cushion those changes, or when disruptions affect different groups at different times and partly cancel out in the district aggregate. Persistent hardship alone does not raise ω.

**Block `prior_guidance`:**

Use a common starting judgment for each parameter across districts, then shift the prior centre only for documented differences in the relevant drivers. Widen the prior when evidence is sparse, indirect, conflicting, or limited to part of the district. Pool evidence across children, not land area, and do not count several descriptions of the same underlying condition as independent support.

### Attempt: iter_008 - misfit 3218.3 nats (mean of 1 run), 1999 words

**Block `extract`:**

- Identify the main groups of children in the district and their usual sources of food, income, and care, including displaced households and communities outside service hubs.
- Record persistent food and disease pressures, reliable recovery supports, and barriers to reaching them. Distinguish documented gaps from missing information.
- For recurring disruptions, note which households are affected at the same time and which can draw on fallback supplies, income, or assistance.

**Block `p_factors`:**

Anchor p in routine exits from the modelled state, not in full or lasting recovery. Reliable CMAM, reachable referral care, restored feeding, and resolution of short illnesses all support higher p. Persistent illness, sustained feeding constraints, and interruptions to care support lower p when they prolong episodes. Sparse formal services alone do not establish slow exit: assess food-based recovery and other accessible care. Endemic infections support higher p through mortality only where there is contextual reason to expect faster fatal progression; otherwise consider whether they delay recovery.

**Block `gamma_factors`:**

Judge what repeatedly pushes children into new episodes, not what keeps existing episodes going. Raise γ where recurrent feeding interruptions or infections reach a substantial share of children and household reserves, substitute foods, safe water, or assistance cannot reliably protect them. Lower γ where those protections hold even during lean periods. Weigh livelihood and displacement groups by their share of the district’s children. Do not stack labels such as displacement, insecurity, and food insecurity when they describe the same exposure, or treat occasional crises as typical months.

**Block `omega_factors`:**

Raise ω when recurring shocks disrupt feeding or increase infection exposure for many children in the same months. Functioning markets can stabilize supply without stabilizing what households can afford if wages, prices, or assistance move together. Lower ω when disruptions are localized, staggered across livelihood groups, or absorbed by reliable buffers. Persistent deprivation alone does not imply large monthly swings. Judge the absolute district-wide swing, not how large it looks relative to γ.

**Block `prior_guidance`:**

Use a common starting judgment for districts with comparable structural conditions. Shift each prior only for evidence that bears on its own mechanism. Check that the p and γ priors jointly imply plausible episode duration and replenishment: barriers that prolong episodes do not by themselves justify more new episodes. Keep Beta priors broad when evidence is indirect, district coverage is uneven, or competing mechanisms make the net direction unclear. Do not turn a qualitative district ranking into precise separation.

### Attempt: iter_004 - misfit 3200.8 nats (mean of 1 run), 2109 words

**Block `extract`:**

- Identify the main food, income, and care pathways that households can actually use, including differences between settled and displaced households and between service centres and their catchments.
- Separate persistent gaps in food access, safe water, and disease prevention from recurring monthly disruptions. Record whom they reach, which buffers remain usable, and whether disruptions affect different groups at the same time.
- Distinguish functioning recovery services and referral routes from nominal programme presence. Treat missing local evidence as unknown, not as evidence that a service or buffer is absent.

**Block `p_factors`:**

Set p by considering recovery and death as distinct exit pathways. Raise p where reliable outpatient care, community outreach, or reachable referral services make recovery faster; also raise it where restored feeding and timely care for common infections make recovery more likely without specialised services. Persistent exposure to rapidly dangerous infections combined with poor access to lifesaving care can raise p through faster fatal exits. Lower p where sustained feeding and care barriers plausibly prolong episodes without a clear offset from rapid fatal exits. Lack of a local programme does not establish slow turnover: check for mobile services, reachable facilities, and recovery outside formal care. If recovery and mortality mechanisms point in opposite directions, retain uncertainty rather than choosing a direction from service scarcity alone.

**Block `gamma_factors`:**

Raise γ for persistent shortfalls in household food access and recurrent infection exposure that remain after accounting for usable buffers. Lower γ where reliable own production, affordable market substitutes, diversified earnings, transfers, or dependable assistance sustain feeding during ordinary lean periods. Judge these protections by household access, not by production volume or market presence alone.

Assess vulnerability across the district's under-five population. Long-term displacement raises γ where insecure earnings, poor sanitation, or unreliable assistance leave displaced children persistently exposed; do not apply that exposure to children outside the affected groups. Treat conflict, flooding, and livelihood labels as clues, not independent reasons to raise γ: count their lasting effects on food access and infection, and use recurring fluctuations primarily to inform ω.

**Block `omega_factors`:**

Raise ω when recurring changes in food access or infection exposure occur together across substantial parts of the district, such as when flooding, road closures, or seasonal income losses disrupt several household buffers at once. Displacement flows raise ω when they repeatedly change district-wide exposure, not merely because settlements are present. Lower ω where alternative supply routes, staggered livelihood cycles, or dependable assistance smooth disruptions. Local swings that occur at different times need not produce large district-wide swings. Persistent hardship alone does not raise ω.

**Block `prior_guidance`:**

Set each prior centre from the typical structural conditions, not from the worst plausible episode. Count the same mechanism only once when several sources describe it. Keep centres closer to those for districts with comparable documented conditions when local evidence is thin, and use less concentrated priors when evidence is indirect, conflicting, or limited to part of the population. Before finalising, check that the priors for entry and exit jointly describe a plausible balance of new and continuing episodes, without calibrating that balance to observed outcomes.

### Attempt: iter_002 - misfit 3191.7 nats (mean of 1 run), 2070 words

**Block `extract`:**

- Record how households obtain food and income in typical months, who faces persistent gaps in diet or safe water, and how much of the district’s under-five population those gaps plausibly affect.
- Distinguish services listed on paper from care families can reliably reach, including community outreach, referrals, and continuity of supplies.
- Identify recurring changes in food access, illness exposure, and displacement. Note when different groups are affected at the same time and when alternative food or income sources cushion the change.

**Block `p_factors`:**

- Raise p where families can consistently reach functioning care through local services, outreach, or referrals. Include recovery outside formal care: dependable access to food and timely care for common childhood infections supports faster exit even where dedicated services are sparse.
- Lower p where persistent food constraints and barriers to both local care and referral make slow recovery likely. Missing programme records, remoteness, and a high risk of new cases are not by themselves evidence of slow exit.
- Raise p through the mortality pathway only when contextual evidence supports rapid fatal deterioration among affected children. General disease exposure alone does not establish that pathway.

**Block `gamma_factors`:**

- Raise γ where recurring food shortfalls, persistently poor dietary access, or repeated infection affect a substantial share of children in typical months. Chronic displacement, insecurity, and market dependence matter insofar as they sustain those exposures.
- Lower γ where reliable own production, affordable purchases, diversified earnings, or dependable support protect children’s diets in typical months. Give productive livelihoods credit for food and income they reliably provide even when they are exposed to seasonal shocks.
- Weigh vulnerable settlements and better-buffered households by their share of the district’s under-five population, not by how prominently they appear in reports. Do not raise γ for poor recovery access alone or treat crisis peaks as typical conditions.

**Block `omega_factors`:**

- Raise ω when recurring swings in food access or infection exposure reach many children at once, or when repeated displacement materially shifts district-wide risk. Market centres can still have substantial swings when exposed households depend on the same wages, prices, or supply routes.
- Lower ω when food and income sources offset one another, disruptions remain localized, or hardship is persistently similar across months. Count a shared shock and its downstream effects together rather than as separate reasons to raise ω.
- Judge the absolute swing across the district’s under-five population, not how large the swing seems relative to a subgroup’s usual conditions.

**Block `prior_guidance`:**

Shrink centres toward those for districts with comparable structural conditions when local evidence is weak or conflicting. Keep priors broader when evidence is indirect, drawn from a wider area, or describes only part of the district. Do not use the same hardship indicator to justify both high γ and low p unless the evidence separately supports increased entry and delayed exit.

### Attempt: iter_001 - misfit 3191.6 nats (mean of 1 run), 1981 words

**Block `extract`:**

- Identify the main livelihood and settlement groups and their approximate shares of the district's young children. Record typical food and income sources, dietary diversity, and reliable substitutes when a source fails.
- Separate persistent food insecurity and displacement from recurring changes in food access, disease exposure, and population composition.
- Distinguish listed facilities and programmes from services families can reliably reach and use. Note barriers, interruptions, and alternative recovery pathways.

**Block `p_factors`:**

Raise p where reliable community care, referral, and supplies reach families, or where dependable food and low infection pressure support recovery outside formal care. Evidence of rapid fatal progression can also raise p, but endemic illness or high child mortality alone does not establish faster exits. Lower p where persistent food or disease stress impedes recovery and accessible care is also limited. Sparse formal services alone do not imply prolonged episodes; a referral facility alone does not imply broad access.

**Block `gamma_factors`:**

Raise γ where young children face persistent shortfalls in dietary quality, purchasing power, or safe water and sanitation. Lower γ where reliable markets, diversified income, own production, or dependable support protect access to adequate food. Treat livelihood type, food insecurity classifications, conflict, and displacement as evidence to interpret, not automatic increases. Weigh chronically exposed groups by their share of the district's young children, and reserve pronounced increases for widespread, sustained hardship with few effective buffers.

**Block `omega_factors`:**

Raise ω when recurring changes in harvests, prices, earnings, disease exposure, access, or displacement materially change the share of young children exposed from month to month. Lower ω when storage, alternative suppliers, diversified incomes, or reliable support smooth those changes. Persistent deprivation alone does not raise ω. Functional markets can buffer supply swings without buffering swings in wages, rents, or settlement conditions. Count linked disruptions as a single pathway rather than stacking them.

**Block `prior_guidance`:**

Use common starting judgments across districts and shift each prior centre only for a supported mechanism. Combine evidence across population groups rather than letting the district centre or its most vulnerable settlement stand for everyone. Treat reports describing the same conditions as corroboration, not independent reasons to shift the centre or tighten the prior. Keep the Beta priors informative but broad enough to cover plausible alternatives, especially when access, population mix, or the net direction of competing mechanisms is uncertain.

### Attempt: iter_005 - misfit 3179.0 nats (mean of 1 run), 1992 words

**Block `extract`:**

- Identify how households obtain food and income, what alternatives they have when a source fails, and how widely persistent food and disease exposures reach children.
- Identify care and referral pathways families can actually use, their continuity, and barriers to recovery outside formal care.
- Distinguish established displacement from repeated population movements, and chronic access restrictions from recurring interruptions. Note which disruptions affect households at the same time and which are local or staggered.

**Block `p_factors`:**

Start from routine turnover, not prolonged persistence, even where formal services are sparse. Raise p where dependable outreach, referral, supplies, or household access to adequate food and care support recovery. Raise it for a fatal exit pathway only when contextual evidence supports rapid death among affected children; background mortality or disease exposure alone does not establish that. Lower p where sustained barriers to both treated and untreated recovery plausibly prolong episodes. Sparse programme records, a remote location, or recurring hardship alone do not establish slow exits.

**Block `gamma_factors`:**

Start from relatively infrequent monthly entry. Raise γ where sustained shortfalls in food access or quality, recurrent infection, or both expose a substantial share of children despite available buffers. Persistent displacement, insecurity, and severe food insecurity support an increase insofar as they create those exposures; do not add separate increases for labels describing the same hardship. Lower γ where reliable harvests, diversified earnings, functioning markets, or dependable support protect households. In mixed districts, weigh the reach of each condition among children rather than letting the most exposed settlements stand for the district.

**Block `omega_factors`:**

Raise ω when lean seasons, disease cycles, floods, price jumps, access closures, or displacement surges repeatedly shift entry risk for many children in the same months. Lower ω when hardship is steady, shocks are localized or staggered, or alternative food, income, and supply channels absorb disruptions. An established displaced population or a persistently restricted road can affect typical conditions without producing monthly swings. Judge the absolute district-wide change in entry, not how dramatic a disruption sounds or how large it is relative to the local mean.

**Block `prior_guidance`:**

Use the same starting assumptions across districts and move each prior centre only when evidence bears on that parameter. Keep distinctions modest when evidence is regional, indirect, or conflicting. Widen the prior when local evidence is weak or subgroup reach is unclear; missing evidence alone does not justify moving its centre.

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

### Attempt: iter_006 - misfit 3166.0 nats (mean of 1 run), 1942 words

**Block `extract`:**

Identify the main livelihood and food-access buffers, the share of children persistently exposed to hardship, and the recovery services households can reliably reach. For recurring disruptions, note their timing, geographic reach, and whether affected households have alternatives.

**Block `p_factors`:**

Raise p where dependable community care, referral, household food support, or access to basic health care makes it easier to leave the severe state. Improvement can end an episode before full recovery or restoration of household food security. Lower p where persistent barriers to both supported and spontaneous recovery are likely to prolong individual episodes. Do not infer slow exit from persistent district hardship or missing programme records. Endemic infection raises p through mortality only when there is a credible reason to expect faster death among children already in the severe state.

**Block `gamma_factors`:**

Judge new onset across the entire child population in a typical month. Raise γ where recurring shortfalls in affordable food, safe water, or basic care are likely to drive fresh deterioration across a substantial share of children. Lower γ where own production, diversified earnings, reliable markets, or sustained assistance protect most children. Food insecurity and displacement are evidence of exposure, not of new onset: weigh the reach of unbuffered hardship rather than counting every exposed child as newly affected. Use crisis peaks only insofar as they reflect conditions that recur.

**Block `omega_factors`:**

Raise ω when recurring lean periods, floods, disease seasons, price shocks, or interruptions in trade and assistance cause many households to deteriorate in the same months. Lower ω when disruption is localized, staggered across livelihoods, or buffered by alternative supplies, earnings, or assistance. Persistent isolation or displacement alone does not imply large swings. Count linked disruptions as a shared shock rather than separate reasons to raise ω.

**Block `prior_guidance`:**

Set each prior centre from evidence about its own process. Do not offset a higher exit judgment by raising new onset unless there is separate evidence for new onset. When evidence is indirect or covers only part of the district, make smaller adjustments from districts with similar documented conditions and use less concentrated priors.

### Attempt: iter_007 - misfit 3163.0 nats (mean of 1 run), 1998 words

**Block `extract`:**

- Identify how households with young children obtain food and income in ordinary and lean months, and which alternatives remain usable when a source fails.
- Distinguish care and recovery support families can routinely reach from services merely listed as present.
- Separate long-standing displacement from repeated arrivals or evictions, and persistent access barriers from recurring interruptions. Note who is affected, for how long, and whether households are affected at the same time.

**Block `p_factors`:**

Raise p where reliable community or facility care, household feeding support, or restored access to food after short disruptions enables children to leave the severe state. Exit does not require full nutritional recovery or lasting protection from relapse. Endemic infection raises p through mortality only when there is independent reason to expect rapid death among affected children.

Lower p where persistent food shortages, repeated illness, or barriers to care impede recovery and alternatives are also limited. Sparse formal services alone do not establish slow exit.

**Block `gamma_factors`:**

Raise γ where gaps in young children’s food access or repeated infection persist across ordinary months and affect a substantial share of children. Chronic displacement, insecurity, or food insecurity supports an increase only insofar as it creates those exposures.

Lower γ where own production, livestock foods, earnings, trade, or reliable support protect children’s diets when another source fails. Do not let a district’s most vulnerable group stand in for all children. Short floods, price spikes, and arrival surges should not set the typical monthly incidence: weigh their contribution by how much of the year they disrupt access and how many children they reach.

**Block `omega_factors`:**

Raise ω where seasonal food or disease cycles, floods, price or wage swings, access closures, or displacement repeatedly cause many children’s conditions to change in the same months. Functioning markets can buffer local production failures while still transmitting shared price shocks to households reliant on purchased food.

Lower ω where income, food sources, or dependable support absorb disruptions, or where disruptions affect different groups at different times. Persistent hardship or a large long-standing displaced population alone does not imply large monthly swings.

**Block `prior_guidance`:**

Use comparable livelihood and service settings as starting points; shift each prior’s centre only for evidence relevant to that parameter. Avoid large shifts or tight priors based on a livelihood label, a facility listing, or a report from an unusually bad season. Keep priors wider when local evidence is indirect, mixed, or unrepresentative.

### Attempt: iter_009 - misfit 3160.7 nats (mean of 1 run), 2047 words

**Block `extract`:**

- Identify the food, income, safe water, and care options households can actually use, including alternatives when their usual options fail. Distinguish town residents, outlying households, and displaced households where their access differs.
- Separate persistent shortfalls from recurring interruptions. For interruptions, note what fails at the same time, how widely the effects reach, and what buffers remain.
- Distinguish restrictions on outside programme delivery from the reach and continuity of local care, outreach, and referrals. Distinguish a longstanding displaced population from recurring arrivals or evictions.

**Block `p_factors`:**

Raise p where reachable care, reliable supplies, or regular restoration of food and routine care can bring an episode to an end, even if recovery is not lasting. Lower p where distance, cost, interrupted services, or prolonged household deprivation routinely delay recovery and usable alternatives are scarce. A referral facility raises p only for households that can reach and use it; restrictions on outside agencies do not imply that local recovery options are absent. Endemic infection can raise p through rapid fatal exits, but general disease exposure alone does not establish that pathway.

**Block `gamma_factors`:**

Raise γ where sustained gaps in children's diets, safe water, or routine care affect a substantial share of households despite their usual coping options. Lower γ where dependable own production, purchasing power, transfers, or assistance protect children's diets, or where reliable water and basic services reduce recurrent illness. Assess whether displaced households can use those protections rather than treating displacement itself as added exposure. Count food insecurity, high prices, crop losses, and lost wages as a shared pathway when they describe the same shortfall. Flood exposure raises γ when repeated losses leave a lasting gap; reliable irrigation and usable alternative income can reduce that gap.

**Block `omega_factors`:**

Raise ω when recurring changes in prices, wages, disease exposure, food supply, or assistance affect many households in the same months. A well-connected market can buffer a local crop loss yet transmit a common price shock to households that rely on purchases, especially when earnings fall at the same time. Flooding or displacement raises ω when recurring episodes repeatedly disrupt food, water, or care for a substantial share of households. Lower ω where substitutes remain usable during disruptions, shocks are localized or staggered, or hardship is persistent but changes little from month to month.

**Block `prior_guidance`:**

Use comparable districts as a starting point for each parameter and shift the centre only for supported differences in the relevant pathways. Judge district-wide effects by the share of children exposed, not by the most visible settlement or livelihood. Use wider priors when subgroup reach is unclear, sources disagree, or plausible pathways point in opposite directions; repeated descriptions of the same condition do not justify tighter priors.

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
