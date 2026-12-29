# Tool 2 with DBG cleaner inputs

Use a fresh output directory, the unmodified cleaner directory and a rooted
Newick tree with branch lengths and exactly the graph sample names. Supply a
biologically appropriate root. Tool 2 uses the supplied root as written.

```sh
kovar-calculate --input cleaner-output --tree rooted.nwk \
  --out conditional-run --mode production --threads 2
```

Add `--resume` to continue. For a paired comparison, use `--mode reference`
with another output directory. The default without a mode is exhaustive.
An input containing a Tool 1 manifest follows the existing legacy workflow.
Otherwise `graph.json` selects this experimental branch. Both conditional modes
use dense PQL null and effect fits. The legacy neighbour, tree, hierarchy,
masked-call, memory-budget and manual test-count options are unavailable here.

## Calls and observations

The reader checks the graph schema, sample order, binary tables, IDs, parent
links, copy counts, allele placements and mask consistency. Keep these products
together with the results. The identity records their content digests.

- `carriage.tsv` records assigned copies at a position-specific locus.
  Zero means no assigned detection. Family membership cannot replace it.
- `alleles.tsv` supplies exact sequence calls. Each uses its locus row in
  `allele_callable.tsv`. A marker in `markers.tsv` uses its own
  `marker_callable.tsv` row. A positive outside a mask remains in the input
  evidence and is excluded from that conditional calculation.
- `graph.json` maps IDs to families, alleles, unitigs and placements.
  Retain `hits.tsv`, `uncertainty.tsv` and `intervals.tsv` in place. Their
  hashes are checked on resume. Intergenic tests await interval callability.

The two letters in a component follow lexicographic locus ID order. C denotes
carriage and V denotes a full allele or a locus-specific marker.

| Component | Samples |
|---|---|
| CC | All samples |
| VC | First variant's callable samples, including both states of the other locus |
| CV | Second variant's callable samples, including both states of the other locus |
| VV | Intersection of both variant masks, including allele–marker comparisons |

Each feature must vary and have minor frequency at least 0.05 on its own
population above, before intersecting masks. A constant carriage row can have
informative variants. No carriage significance gate applies. The Bonferroni
denominator counts **all retained cross-locus label pairs** once across all
components before pair eligibility. Multiple labels for an identical test
therefore make the correction conservative. Default family alpha is 0.05.
Each joint table must have at least 20 observations in each cell. Only positive
cell minima are supported.

## Computation and interpretation

Group features with the same role, mask and masked binary vector. Order carriage
before variants, then by the group's smallest (locus, kind, ID) tuple. The later
group is the response. Thus the variant is always the response in mixed tests.
This deterministic convention fits one direction only. A reverse fit may differ.

Within a response, group predictors by the exact intersection mask. Take
the corresponding tree covariance submatrix, rescale to mean diagonal one
and fit the intercept-only null on that subset. Exhaustive mode expands labels
and scores every eligible pair. Production combines identical restricted
predictors and applies the existing conservative variance bound before exact
scoring. No estimate of effect size is inferred from a bound.

`conditional.tsv.gz` contains significant labels and explicit model failures.
Filter on `status=OK`. The cell counts use response then predictor. Within a
run, `test_id` hashes the observation mask and oriented binary vectors.
Count distinct IDs to avoid counting multiple annotations of the same test.
The summary separates significant tests, label counts by distance and actual
fit/score operations. An operation count can include repeated work across
different response groups.

Distances use the shortest uncovered gap between parent CDS spans across
co-positive samples and copies on the same contig, including circular wrap.
Parent spans give a conservative gap for contained markers. A gap at or below
10,000 bp by default is proximal. A distal call requires a larger minimum and
at least one shared contig placement in every co-positive sample. Remaining
cases are unresolved. Unobserved copies or assembly errors may conceal proximity.
Only distal labels get full signed log-odds refits. Check `effect_status` before
using `beta`. The score estimate is reported separately. Covariation alone
does not establish a functional interaction.

`conditional.sqlite` commits one response at a time. Resume checks the separate
revision, inputs, tree, analysis settings and numerical library versions.
Thread count may change. The elapsed time in `conditional_summary.json` covers
the latest invocation. Tool 3 does not consume these outputs.

The graph and dense covariance are held in memory. Distinct callable
intersections can require many dense decompositions and null fits. Pair
enumeration remains quadratic in the retained pattern count. Start with a
pilot before sizing a large cohort. See the [benchmark](../benchmarks/README.md).
