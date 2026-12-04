# Task: revise a prior-elicitation prompt

You are improving a prompt. The prompt instructs another LLM (the "elicitor") to produce Beta prior distributions for three parameters (p, γ, ω) of a Bayesian model of Severe Acute Malnutrition (SAM) for 74 districts of Somalia. The priors are then updated with each district's observed data.

## How a prompt is scored (lower is better)

score = misfit + complexity

- **misfit** = − Σ over districts of ln p(D_i | priors). This is the negative log marginal likelihood of each district's training observations under the priors the elicitor produced. Equivalently, it is the sum of one-step-ahead predictive log densities: each observation is predicted from the prior updated on the earlier observations only. It rewards priors that put probability where the data turn out to be, and penalises priors that are confidently wrong. Over-wide priors also lose, but less.
- **complexity** = (number of tokens in the full prompt + 1) × {{NATS_PER_TOKEN}} nats. Every token you add costs {{NATS_PER_TOKEN}} nats, and every token you remove saves the same amount. Add text only if you expect it to lower the misfit by more than it costs. Deleting text that does not help is a valid improvement.

## What you may change

You may change **only** the text inside the editable blocks: {{BLOCK_NAMES}}. In the full prompt below, these are the text between `<!-- EDITABLE:name -->` and `<!-- /EDITABLE:name -->`. Everything else is fixed and will be restored exactly as it is, whatever you return.

Rules for your edits:

1. Write general rules that map district characteristics to priors. {{DISTRICT_RULE}}
2. Do not use any of these terms: {{FORBIDDEN_TERMS}}. The priors must stay based on district characteristics, never on malnutrition outcome data.
3. A block may be left empty (return an empty string).
4. Keep the existing parameter definitions in mind. Your text must not contradict the fixed parts of the prompt.

## The current prompt (editable blocks marked)

{{PROMPT_WITH_MARKERS}}

## Score of the current prompt

{{CURRENT_SCORE}}

## Recent history (most recent last)

{{HISTORY}}

## Diagnostics for the current prompt

{{DIAGNOSTICS}}

## Your answer

Return **only** a JSON object, with no text before or after it:

{"change_summary": "<one or two sentences: what you changed and why>", "blocks": {"<block name>": "<full new text of that block>", ...}}

The "blocks" object must contain every editable block name exactly once.
