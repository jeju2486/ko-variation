# Calculation and visualisation with DBG cleaner

Option C targets DBG cleaner 0.4.0 (2d05da8) with the default unitig-free
runner. Panaroo membership, annotations and assemblies supply the graph.
DBG cleaner supplies the inputs. **Tool 1** (`kovar-calculate`) calculates
associations and **Tool 2** (`kovar-visualise`) draws the results.
You can skip unitig reconstruction, Cuttlefish and `gfa1_parser`. The base KOVAR installation
(`python -m pip install -e .`) suffices for both commands.

Use a fresh output directory, the unmodified cleaner directory and a rooted
Newick tree with branch lengths and exactly the graph sample names. Supply a
biologically appropriate root. Tool 1 uses the supplied root as written.

If you have an existing run, start at `kovar-calculate` and substitute its
path for `cleaner-output`. Otherwise, from the dataset parent directory with
[DBG cleaner installed](https://github.com/jeju2486/DBG_cleaner/tree/2d05da8),
run the following with your dataset name.

```sh
OUT=cleaner-output dbg-cleaner-run mydataset run
kovar-calculate --features profiles --input cleaner-output --tree rooted.nwk \
  --out conditional-run --mode production --threads 2
kovar-visualise --input cleaner-output --results conditional-run --out view
```

Keep `graph/` and `analysis/` together. The run directory and its `graph/`
child identify the same dataset. The compact runner combines both commands.

```sh
DBG_RUN=cleaner-output TREE=rooted.nwk bash examples/run_kovar.sh mydataset
DBG_RUN=cleaner-output TREE=rooted.nwk bash examples/run_kovar.sh mydataset --re-run
```

The first command **starts fresh**. It replaces the previous Option C
calculation and checkpoint after input validation, refreshes the generated
matrix files after calculation and starts a new log. The second command
reuses compatible completed results or continues from saved responses,
refreshes the matrix and appends to the log. It stops if no prior run is
available or the inputs, tree or calculation settings have changed.
The thread count can change. The Bash runner uses `flock` to prevent
concurrent runs in one output directory.

The default paths are `$OUT/results/`, `$OUT/view/matrix.html` and
`$OUT/calculation.log`. Input hashes stay in metadata. Use a separate
`OUT` to keep different runs side by side. A fresh run replaces only
known calculation and view files. It leaves unrelated files, prepared
inputs and older tagged directories alone. When the new results directory
is absent, `--re-run` also looks for the matching historical tagged calculation.
Set `RESULTS` to select an explicit calculation directory.

The Bash runner accepts a rooted Newick tree via `TREE`. With no tree
override it reuses `$OUT/prepared_inputs/<species>_core.rooted.treefile`
when present. Otherwise it looks for `<species>_core.treefile` under
`$ROOT/iqtree_<species>_output/<species>/`, then directly under
`$ROOT/iqtree_<species>_output/`. Set `RAW_TREE` to select a different
IQ-TREE file, even if the old prepared tree exists. Explicit `TREE` takes
priority. A missing explicit path is an error.

For raw input only, the runner uses Biopython (`python -m pip install biopython`)
to midpoint-root the tree and caches the result in
`$OUT/prepared_inputs/<species>_core.midpoint.treefile`. A JSON sidecar
records the source and rooted tree hashes. It requires matching sample IDs and keeps every tip.
Check that midpoint rooting suits the analysis. Supply a reviewed root with
`TREE` when available. A changed tree requires a fresh calculation.

Without `DBG_RUN`, the runner uses `$ROOT/dbg_cleaner_output/mydataset/`
directly. If this stable run is incomplete or includes unitigs, the runner
stops. Only when the stable layout is absent does it search older timestamped
directories for the latest completed unitig-free run. Set `DBG_RUN` to pin
a particular run or its `graph/` child.

Keep the cleaner receipt `.dbg-cleaner.json` when copying a run. If present,
KOVAR checks completed stages and compares the graph and analysis files it
uses against the recorded checksums.

`ROOT` defaults to the current directory. Set `OUT`, `RESULTS`, `THREADS`,
`DISTAL_BP` or `KOVAR_PYTHON` to override the defaults.

For direct commands, `kovar-calculate` still requires an empty directory,
`--resume` to reuse saved work or `--fresh` to replace a profile run.
`kovar-visualise --refresh` replaces a recognised profile view.
For a paired comparison, use `--mode reference`
with another output directory. The default without a mode is exhaustive.
An input containing a reconstruction manifest follows the existing legacy workflow.
Otherwise `graph.json` selects this experimental branch. Both conditional modes
use dense PQL null and effect fits. The legacy neighbour, tree, hierarchy,
masked-call, memory-budget and manual test-count options are unavailable here.

## Calls and observations

`--features profiles` requires the DBG cleaner analysis. This is the default
when the run includes `analysis/`. Incomplete analyses raise an error.
Older graph-only inputs default to `--features alleles`, which preserves
the earlier full-allele and optional marker calculation. Select that mode
explicitly to resume a historical analysis after adding SNP files.
Option C uses revision 2 of the conditional checkpoint and a separate
output directory from revision 1. It excludes unitig markers and full
sequences from the tested feature set.

The reader checks the graph schema, sample order, binary tables, IDs, parent
links, copy counts, allele placements and mask consistency. Keep these products
together with the results. The identity records their content digests.

- `carriage.tsv` records assigned copies at a position-specific locus.
  Zero means no assigned detection. Family membership cannot replace it.
- Each `snp` is one retained within-locus call vector in `analysis/patterns.tsv`
  with its own `pattern_masks.tsv` row. Multiple columns with identical calls
  and masks contribute one SNP label. `variants.tsv` and `pattern_sources.tsv`
  preserve the one-based alignment positions, bases and original allele IDs.
- Each `profile` represents an observed sequence of states across **all**
  retained columns at one locus. Full alleles differing only at excluded
  sites are grouped. Membership uses `alleles.tsv`, `allele_callable.tsv`
  and the SNP calls. The intersection of all retained site masks defines
  complete observations. A missing site excludes that observation from
  the profile comparison but leaves other callable SNPs available.
  Each profile is compared with the other complete profiles. A locus
  without retained sites contributes no profile. Carriage stays independent.
- The cleaner thresholds in `analysis/settings.json` define which sites
  construct profiles. KOVAR applies its own feature MAF filter afterwards.
  A site excluded upstream cannot be recovered by lowering KOVAR's threshold.
  Frequency alone does not establish biological relevance.
- `graph.json` maps IDs to families, alleles, unitigs and placements.
  Retain `uncertainty.tsv` and `intervals.tsv`. Intergenic tests await
  interval callability. Option C ignores marker tables and `hits.tsv`.

The two letters in a component follow lexicographic locus ID order. C denotes
carriage and V denotes a SNP pattern or a filtered profile in Option C.

| Component | Samples |
|---|---|
| CC | All samples |
| VC | First variant's callable samples, including both states of the other locus |
| CV | Second variant's callable samples, including both states of the other locus |
| VV | Intersection of both variant masks, including SNP–profile comparisons |

Each feature must vary and have minor frequency at least 0.05 on its own
population above, before intersecting masks. A constant carriage row can have
informative variants. No carriage significance gate applies. The Bonferroni
denominator counts **all retained cross-locus label pairs** once across all
components before pair eligibility. Multiple labels for an identical test
therefore make the correction conservative. For instance, a profile and
a SNP with identical calls still contribute separate labels. A retained
SNP pattern spanning multiple linked columns contributes just one label.
Default family alpha is 0.05.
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

## Reading progress

Run this from the development checkout while Tool 1 is running. Use the
same output settings as the running job, or set `RESULTS` explicitly.

```sh
bash examples/run_kovar.sh mydataset --progress
# Alternatively, read a specific checkpoint without the runner
python -m benchmarks.conditional_progress /path/to/results
```

The report opens `conditional.sqlite` read-only. It includes all committed
responses and shows the highest 1,000 indices separately for larger runs.
Workers can finish out of order. In-flight work is absent. The counters
measure operations and cannot attribute elapsed time to a particular stage.

- `candidate_visits` sums the response indices. Response i visits i earlier
  predictors before eligibility checks. Later responses therefore cover
  more candidates. `eligible_labels` includes label expansion.
- `null_fits` counts fits across eligible joint sample subsets. A response
  with no eligible pairs needs zero fits. A response with many distinct
  intersections can need many fits. The score bound runs after this work.
- `rejected_by_bound` and `exact_scores` count predictor designs.
  `distal` counts labels. `effect_fits` counts actual signed refit attempts.
  Different labels can share a fit.

The original 0.9.6 bounded scan (`d47c1f3`) counted visited pairs. It grouped
predictors by joint mask too, and used process workers and packed blocks.
It ran distance checks and effects after scanning. The later 0.9.6 path
(`196b2f1`) added global pruning and predictor hierarchies. Current DBG
cleaner production instead uses thread workers, a per-predictor eligibility
loop, grouped dense fits and a variance bound. Each completed response
includes distance checks and any distal refits. Comparing progress lines
alone cannot establish a speed change.

## Offline matrix

To update **only Tool 2** on a completed Option C run, use the same cleaner
input and calculation directory. The viewer checks the original digests.
Keep that cleaner run intact while developing a new graph.

```sh
python -m ko_variation.visualise --input cleaner-output \
  --results conditional-run --out view --refresh
```

The compact equivalent is `bash examples/run_kovar.sh mydataset --view-only`.
It skips tree preparation and Tool 1, and leaves the calculation log alone.
Set `DBG_RUN`, `OUT` and `RESULTS` as needed to select the original files.
To use a specific reference, pass `--reference SAMPLE_ID` to the Python
command or set `REFERENCE=SAMPLE_ID` for the Bash runner. The ID must
match a sample in the original graph. Without an override, Tool 2 selects
the sample with the most single-copy loci, breaking ties by fewer contigs
and then sample ID. Record the reference when comparing runs.

**Interactive figure.** Open `view/matrix.html` offline. Select all pairs or
one of six layers, search by family, locus or feature, and drag to zoom.
Hover to preview a fitted pair on the ring and both neighbourhoods. Click
to pin it, then click the same cell to cycle through its associations.
The arrows step through the selection. Expand the details for the original
predictor and response, alignment columns, source alleles and test ID.
Joint N counts samples used in the fit. The displayed gap is the minimum
parent CDS gap defined above. The PNG button saves the current map.

**Paper figure.** `view/paper.svg` contains six panels with editable vector
text and a shared scale. It uses the original command's region and resolution,
independent of browser filters. Gene denotes carriage and profile denotes
an observed combination of retained sites. In the full map, positive
coefficients occupy the upper triangle and negative coefficients the lower.
The axes encode position, not model direction. A cell shows the largest
absolute fitted β for each sign. Both signs can share a coarse cell and
are drawn as separate triangles. Colours saturate at ±4. Exact coefficients
remain available in the results. Blank cells have no displayed estimate.
Panels can differ in callable samples and can share tests.

**Coordinates.** Both axes and the ring use the same reference assembly.
The display concatenates contigs by decreasing length, then name, with
dashed breaks. Mb coordinates are cumulative. Local coordinates in the
linked tracks and feature details refer to the named contig. A break does
not establish physical adjacency, and the ring does not imply circularity.

- A unique reference occurrence supplies the midpoint of its CDS for
  carriage and all within-locus features.
- For a locus absent from the reference, Tool 2 uses the midpoint between
  the two anchor centres only if DBG cleaner recorded one oriented junction
  for the locus and one matching reference traversal on the same contig.
  The junction must have support from at least two isolates and a strict
  majority at both anchor ends. An explicitly circular contig permits an
  interval across its origin. Alternative loci can share a display point.
- Ticks above and to the right of each matrix mark inferred positions of
  displayed peaks. The interactive view uses ≈ and an open ring marker
  and shows the bounding interval. No inferred position enters the fitted
  association or the minimum gap calculation.
- Multiple reference copies, conflicting intervals and unsupported placements
  stay off the axes. The unplaced list and `unplaced.tsv.gz` cover successful
  distal labels with either endpoint off the map, regardless of zoom or region.

`locus_order.tsv.gz` reports one-based contig and cumulative positions,
placement status and the source interval. Start and end give the CDS span
for reference loci and the two anchor centres for inferred loci. Use
`--region rowStart:rowStop,colStart:colStop` with zero-based, exclusive-stop
ranks from this table. Ranks now follow the selected reference. Regenerate
the full map before choosing new ranges. Tied positions remain together.
The window bounds in `visualisation.json` use zero-based, half-open bp
coordinates. Its contig offsets start at zero.

**Counts and limits.** The explorer groups identical test IDs at the same
two loci and keeps their alternative labels in the details. Family summaries
count distinct test IDs per family pair. `bins.tsv.gz` counts labels in
their displayed orientation, with numeric feature IDs indexing zero-based
rows of `conditional_features.tsv.gz`. `regions.tsv.gz` describes connected
occupied bins at that resolution. Use `--bins` to change the maximum bins
per axis. Above `--detail-limit` (default 50,000 mapped labels), the explorer
retains only each layer's peak per sign and bin. Zoom and search then
operate on these representatives. The off-axis list embeds up to the same
limit separately. The full unplaced export and the paper figure are unaffected.

Older full-allele runs retain the feature-ranked viewer, ordered by family,
locus, kind and ID. The legacy `--index` option is unavailable for conditional
results. Older runs without exported feature tables or hashes still require
a compatible resume to create them.

The graph and dense covariance are held in memory. Distinct callable
intersections can require many dense decompositions and null fits. Pair
enumeration remains quadratic in the retained pattern count. Start with a
pilot before sizing a large cohort. See the [benchmark](../benchmarks/README.md).
