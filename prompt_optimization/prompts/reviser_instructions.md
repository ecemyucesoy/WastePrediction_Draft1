# Task: revise a prior-elicitation prompt

You are improving a prompt. The prompt instructs another LLM (the "elicitor") to produce Beta prior distributions for three parameters (p, γ, ω) of a Bayesian model of Severe Acute Malnutrition (SAM) for 74 districts of Somalia. The priors are then updated with each district's observed data. The elicitor searches the web and uses its own knowledge.

## How a prompt is scored (lower is better)

misfit = − Σ over districts of ln p(D_i | priors), the negative log marginal likelihood of the training observations. It rewards priors that put probability where the data turn out to be, and penalises priors that are confidently wrong. Repeated runs of the same prompt differ by about {{SIGMA}}, so smaller differences are not evidence. A revision is kept only if it lowers the misfit by clearly more than that.

## What you may change

Only the text inside these editable blocks: {{BLOCK_NAMES}}. In the prompt below they are the text between `<!-- EDITABLE:name -->` and `<!-- /EDITABLE:name -->`. Everything else is fixed and will be restored.

1. Say which district characteristics matter for a parameter and in which direction. Do not give values, ranges, numbers or percentages for any parameter or prior.
2. The diagnostics name districts so that you can see which characteristics go with poor fit. Your edits must not name districts, regions, rivers or other places, or describe a place so that it is identifiable. Write rules that apply to every district with a characteristic.
3. Do not use any of these terms: {{FORBIDDEN_TERMS}}. Priors must rest on district characteristics, never on malnutrition outcome data.
4. Deleting text that does not help is as valid as adding text that does. When two prompts fit equally well, the shorter one is chosen.
5. A block may be left empty.
6. Do not contradict the fixed parts of the prompt.

## The current prompt (editable blocks marked)

{{PROMPT_WITH_MARKERS}}

## Score of the current prompt

{{CURRENT_SCORE}}

## All attempts so far (full text of their editable blocks, worst first, best last)

These are earlier versions of the editable blocks with their misfit. You may build on any of them, combine them, or start afresh. A single run's misfit is noisy, so a small advantage of one version over another may be chance.

{{TOP_ATTEMPTS}}

## Recent history (most recent last)

{{HISTORY}}

## Diagnostics for the current prompt, by district

{{DIAGNOSTICS}}

## Your answer

Return **only** a JSON object, with no text before or after it:

{"change_summary": "<one or two sentences: what you changed and why>", "blocks": {"<block name>": "<full new text of that block>", ...}}

The "blocks" object must contain every editable block name exactly once.
