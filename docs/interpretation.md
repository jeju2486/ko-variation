# Interpreting KOVAR results

For [DBG cleaner results](conditional.md), Tool 1 reports conditional feature
labels with test IDs. The legacy unitig calculation described here reports
one row per significant locus pair. A small score-test
P-value indicates evidence against zero association under the fitted null.
The fitted beta describes effect size. Its sign and magnitude do not
establish causality or epistasis. The deterministic predictor and response
order has no biological direction.

Read `p_exact` when present. Otherwise report the interval from `p_lower`
and `p_upper`. Check `distance_status`, coverage, `beta_status` and
`beta_method` before interpreting an estimate. SPA fields belong to historical
candidate-table output.

Population correction can weaken a true signal confined to one lineage because
that signal is statistically aligned with ancestry. Conversely, residual
confounding may remain if the tree is inaccurate. A significant pair may also
reflect physical linkage, carriage on one mobile element, co-transfer, shared
environmental selection, or data artifacts.

Recommended reporting includes pair IDs, pair-source metadata, both MAFs, all
four joint counts, primary method and p-value, multiple-testing result, tree
construction, KOVAR version, and null-model convergence. Call results
"phylogeny-adjusted covariation candidates" unless independent evidence supports
a mechanistic epistasis claim.

The separate `ko-variation-annotation` workflow fits alternative logistic mixed
models only after Bonferroni significance and physical-distance filters, using
original genotypes/tree. It reports adjusted ORs and approximate PQL Wald CIs,
plus fit status; it does not calculate raw ORs. It also exports annotated gene
networks. Effects may be inflated by post-selection bias. Gene-edge significance
minima are summaries, not gene-level tests. See [downstream.md](downstream.md).
