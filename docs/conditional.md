# Calculation and visualisation with DBG cleaner

Verified with DBG cleaner 0.1.2 (4fab302). Its runner defaults to no unitig
mapping. Panaroo membership, annotations and assemblies supply the graph.
You can skip Tool 1, Cuttlefish and `gfa1_parser`. The base KOVAR installation
(`python -m pip install -e .`) suffices for both commands.

Use a fresh output directory, the unmodified cleaner directory and a rooted
Newick tree with branch lengths and exactly the graph sample names. Supply a
biologically appropriate root. Tool 2 uses the supplied root as written.

If you have an existing run, start at `kovar-calculate` and substitute its
path for `cleaner-output`. Otherwise, from the dataset parent directory with
[DBG cleaner installed](https://github.com/jeju2486/DBG_cleaner/tree/4fab302),
run the following with your dataset name.

```sh
OUT=cleaner-output dbg-cleaner-run mydataset run
kovar-calculate --input cleaner-output --tree rooted.nwk \
  --out conditional-run --mode production --threads 2
kovar-visualise --input cleaner-output --results conditional-run --out view
```

The run directory and `cleaner-output/graph` identify the same dataset.
Add `--resume` to the calculation to continue. For a paired comparison, use `--mode reference`
with another output directory. The default without a mode is exhaustive.
An input containing a Tool 1 manifest follows the existing legacy workflow.
Otherwise `graph.json` selects this experimental branch. Both conditional modes
use dense PQL null and effect fits. The legacy neighbour, tree, hierarchy,
masked-call, memory-budget and manual test-count options are unavailable here.

## Calls and observations

Each exact coding allele is tested separately. Neutral sequence changes
can split a shared signal across alleles below the frequency or cell-count
filters. A short marker may pool those backgrounds. For a sensitivity
analysis, use a separate cleaner run with `--with-unitigs` and a fresh
calculation directory. Mapping is optional. KOVAR includes markers when
supplied. The Bonferroni denominator changes with the feature set, so
predefine the primary analysis and report sensitivity runs separately.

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
  Retain `uncertainty.tsv` and `intervals.tsv`. Intergenic tests await
  interval callability. The runner emits header-only marker tables and
  `hits.tsv` without mapping. These three files may be absent in marker-free
  exports. Keep the same file set on resume.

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
the latest invocation.

## Offline matrix

Open `view/matrix.html`. Tool 3 displays signed distal fits by feature,
ordered by family, locus, kind and ID. The zero-based row order in
`conditional_features.tsv.gz` supplies the axis ranks and the numeric IDs
in `bins.tsv.gz`. The ranks do not represent genomic positions. Inspect
the feature pairs and components for each bin. The family table counts
distinct test IDs within each family pair. The matrix counts feature labels.
The same physical locus can contribute several labels. Use `--region`,
`--bins` and `--detail-limit` to control the view. The legacy `--index` option
is unavailable. Resume older conditional runs once to export the feature
table and result hashes without repeating completed responses.

The graph and dense covariance are held in memory. Distinct callable
intersections can require many dense decompositions and null fits. Pair
enumeration remains quadratic in the retained pattern count. Start with a
pilot before sizing a large cohort. See the [benchmark](../benchmarks/README.md).
