# Results with the original P0 prior

Snapshot taken before changing the initial-state prior from `P0[d] ~ lognormal(5, 2.5)` to
`P0[d] ~ lognormal(log(2000), 2)` (all three Stan files that carry it).

Contents (per model folder): `outputs/`, `plots/`, `presentation_figures/` (copies) and `cache/` (the fitted
Stan objects, moved here; gitignored). To reuse the old fits, copy a folder's `cache/` back into its model folder.
