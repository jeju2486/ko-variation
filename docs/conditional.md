# Calculation and visualisation with DBG cleaner

Option C accepts unitig-free DBG cleaner graphs built with Panaroo or
projected onto a PPanGGOLiN species map.
DBG cleaner supplies the inputs. **Tool 1** (`kovar-calculate`) calculates
associations and **Tool 2** (`kovar-visualise`) draws the results.
You can skip unitig reconstruction, Cuttlefish and `gfa1_parser`. Install
`python -m pip install -e .` for the default profile calculation, including Numba.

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
`THREADS` (CLI `--threads`) sets the maximum number of worker processes.
With a single worker the parent scores responses directly. The Bash runner uses `flock` to prevent
concurrent runs in one output directory.

To continue a threaded profile run after updating, stop the old job and
wait for it to exit. Keep the same cleaner run, tree, output directory,
backend, feature set and distance cutoff. The worker count may change.

```sh
THREADS=32 bash examples/run_kovar.sh mydataset --re-run
```

Tool 1 prints the committed and pending response counts before dispatch.
It skips every committed index, even when workers finished out of order.
Responses interrupted before commit start again. No migration is needed.
Omitting `--re-run` requests a fresh calculation.

The default paths are `$OUT/tree/profiles/results/`, `$OUT/tree/profiles/view/matrix.html`
and `$OUT/tree/profiles/calculation.log`. Dense runs omit the `tree/` component.
The new feature set requires a fresh calculation. The previous SNP-inclusive
checkpoints, figures and logs remain in their original directories. To inspect
or resume those runs, keep their original backend and set `FEATURES=profiles-with-snps`.

```sh
FEATURES=profiles-with-snps bash examples/run_kovar.sh mydataset --progress
FEATURES=profiles-with-snps THREADS=32 bash examples/run_kovar.sh mydataset --re-run
```

Input hashes stay in metadata. Use a separate
`OUT` to keep different runs side by side. A fresh run replaces only
known calculation and view files. It leaves unrelated files, prepared
inputs and older tagged directories alone. Only SNP-inclusive mode falls
back to a matching historical tagged calculation when results are absent.
Set `RESULTS` to select an explicit calculation directory. Before refreshing
figures, the runner checks the recorded null backend against `NULL_BACKEND`.

The Bash runner accepts a rooted Newick tree via `TREE`. With no tree
override it reuses `$OUT/prepared_inputs/<species>_core.rooted.treefile`
when present. Otherwise it looks for `<species>_core.treefile` under
`$ROOT/iqtree_<species>_output/<species>/`, then directly under
`$ROOT/iqtree_<species>_output/`. Set `RAW_TREE` to select a different
IQ-TREE file, even if the old prepared tree exists. Explicit `TREE` takes
priority. A missing explicit path is an error.

For raw input only, the runner uses Biopython (`python -m pip install biopython`)
to midpoint-root the tree and caches the result in
`$OUT/tree/profiles/prepared_inputs/<species>_core.midpoint.treefile` for tree runs.
Dense runs use `$OUT/profiles/prepared_inputs/`. SNP-inclusive runs omit
the `profiles/` component. A JSON sidecar
records the source and rooted tree hashes. It requires matching sample IDs and keeps every tip.
Check that midpoint rooting suits the analysis. Supply a reviewed root with
`TREE` when available. A changed tree requires a fresh calculation.

Without `--ppanggolin` or `DBG_RUN`, the runner uses `$ROOT/dbg_cleaner_output/mydataset/`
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
Otherwise `graph.json` selects the conditional workflow. Profile calculations
use tree nulls by default, including `--mode production`. Reference mode
and legacy full-allele runs default to dense nulls. Effects always use dense
fits. Neighbour and tree effects, hierarchy, the legacy `--masked-calls` switch, a manual memory
budget and manual test counts are unavailable here.

### PPanGGOLiN collections

Use a completed DBG cleaner `all` export (contract at `fccef50`).
The `map` and `project` stages alone lack the analysis required for profiles.
No PPanGGOLiN installation is needed in the KOVAR environment.

```sh
THREADS=32 bash examples/run_kovar.sh saureus --ppanggolin
bash examples/run_kovar.sh saureus --ppanggolin --progress
THREADS=32 bash examples/run_kovar.sh saureus --ppanggolin --re-run
bash examples/run_kovar.sh saureus --ppanggolin --view-only
```

The default input is `$ROOT/dbg_ppanggolin_output/<species>/v1/<dataset>/`.
For `saureus_benchmark` the map species is `saureus` and the dataset stays
`saureus_benchmark`. Use `MAP_VERSION` and `COLLECTION` for other releases
or collections. `DBG_RUN` overrides the input location. Keep these choices
consistent across commands. Use a rooted tree matching the query collection.
The default tree profile outputs go under
`$OUT/ppanggolin/<version>/<collection>/tree/profiles/`. The first command
starts fresh there. Panaroo results cannot be reused for regional calls.

Keep `graph/`, `analysis/`, `carriage/`, `overview.html` and the hidden
receipt together. Direct commands detect the regional graph automatically.
Revision 4 covers profiles and revision 5 includes individual SNPs.
The map identifier and `carriage/carriage_callable.tsv` digest are part
of checkpoint identity. The binary calls in `graph/carriage.tsv` only
count as observed where that mask is one. Unspanned regions cannot
support absence. A detected multicopy locus can have callable carriage
while its allele remains unknown. Use the original masked calls when
refreshing figures or auditing scores.

The default panel preview places landmarks at their CDS centres and
other mapped loci at shared regional midpoints. Distinct loci can overlap.
Both tools keep physical gaps based on the original isolate coordinates.
An explicit DBG cleaner chromosome projection remains supported.

### Choosing a null backend

For a new tree run, use the default. Omit `--re-run` only when you intend
to start fresh.

```sh
THREADS=32 bash examples/run_kovar.sh mydataset
bash examples/run_kovar.sh mydataset --progress
```

For an existing dense calculation, keep the original inputs and settings.
Set `NULL_BACKEND=dense` on every invocation, including `--view-only`.

```sh
NULL_BACKEND=dense THREADS=32 bash examples/run_kovar.sh mydataset --re-run
NULL_BACKEND=dense bash examples/run_kovar.sh mydataset --progress
```

Unset any explicit `RESULTS` override or choose a distinct directory when
switching backends. For direct dense commands use
`--search bounded --null-backend dense --effect-backend dense` in place
of `--mode production`. Switching backend requires a separate calculation.
Tool 1 rejects a backend change on resume or fresh replacement.

The [tree solver](tree_null.md) uses the same rooted-tree covariance and
PQL model, with a different numerical evaluation and inner optimisation
tolerance. It contracts the tree to the exact retained tips, keeping their
order and scaling by their mean depth. Failed tree fits retry dense algebra.
Successful fits can still differ numerically. The [paired synthetic
benchmark](../benchmarks/README.md) compared conditional decisions and
effects. Production timing and agreement remain unmeasured.

## Calls and observations

`--features profiles` requires the DBG cleaner analysis. This is the default
when the run includes `analysis/`. Incomplete analyses raise an error.
Older graph-only inputs default to `--features alleles`, which preserves
the earlier full-allele and optional marker calculation. Select that mode
explicitly to resume a historical analysis after adding SNP files.
Revision 3 tests carriage and complete profiles. Use `--features profiles-with-snps`
to resume revision 2 with individual SNP patterns included. Each revision
requires a separate directory, including when using `--fresh`. Both exclude
unitig markers and full sequences from the tested feature set.

The reader checks the graph schema, sample order, binary tables, IDs, parent
links, copy counts, allele placements and mask consistency. Keep these products
together with the results. The identity records their content digests.

- `carriage.tsv` records assigned copies at a position-specific locus.
  Zero means no assigned detection. Family membership cannot replace it.
- Each retained SNP pattern in `analysis/patterns.tsv` has its own
  `pattern_masks.tsv` row. These vectors define profile membership. Only
  revisions 2 and 5 also test them individually. `variants.tsv` and `pattern_sources.tsv`
  preserve the one-based alignment positions, bases and original allele IDs.
- Each `profile` represents an observed sequence of states across **all**
  retained columns at one locus. Full alleles differing only at excluded
  sites are grouped. Membership uses `alleles.tsv`, `allele_callable.tsv`
  and the SNP calls. The intersection of all retained site masks defines
  complete observations. A missing site excludes that observation from
  the profile comparison while leaving carriage unchanged.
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
carriage and V denotes a filtered allele profile in revisions 3 and 4.
Carriage is callable in every sample for the Panaroo workflow.

| Component | Samples |
|---|---|
| CC | Intersection of both carriage masks |
| VC | First variant's callable samples intersected with the second carriage mask |
| CV | Second variant's callable samples intersected with the first carriage mask |
| VV | Intersection of both profile masks |

Each feature must vary and have minor frequency at least 0.05 on its own
population above, before intersecting masks. A constant carriage row can have
informative variants. No carriage significance gate applies. The Bonferroni
denominator counts **all retained cross-locus label pairs** once across all
components before pair eligibility. Multiple labels for an identical test
therefore make the correction conservative. Revisions 3 and 4 exclude individual
SNP labels from this count. The denominator and corrected cutoff change,
so filtering old significant results cannot reproduce the new calculation.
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
and scores every eligible pair. Bounded search skips patterns with fewer
than twice the cell minimum in either state and checks all four observed
cells in packed tiles. It combines identical restricted predictors and
applies the conservative variance bound. Suitable dense batches also use
progressive variance bounds at ranks 8, 32 and 128. The full remaining
batch is scored if the bounds cannot reject every member. The Bonferroni
family is computed before these filters.

### Why the number of null fits changed

The 0.9.5 complete-pattern workflow (`11bc841`) could share fits across
identical and complementary responses on the same samples. Its dense
solver was the default. Tiled tree search was optional. The later
conditional workflow changes the samples used for a test. For example,
two predictors with different callable isolates can produce two different
response vectors and covariance matrices for the same response label.
Even equal subset sizes do not establish equal membership. Pooling those
fits would change the model. PC screening is excluded from this search
because it can omit eligible discoveries.

Each process keeps a local subset cache keyed by the complete joint sample
mask. The bounded null cache also requires the restricted response bits.
Different workers may independently fit the same design. Only bounded
tree mode additionally uses complement symmetry. It maps fitted means
back to the original response orientation before scoring. Full distal
effects always use the original calls and dense algebra. Workers divide
two estimated array budgets of 128 MiB each, one for subsets and one for
nulls. The parent keeps up to another 128 MiB for effect inputs. Each
process also needs its own Python runtime, input patterns and working
memory. Lower `THREADS` if memory is tight. The caches never persist
across runs. Scheduling, eviction and restarts can change the fit counts.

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
Workers can finish out of order. In-flight work is absent. Worker seconds
overlap and cannot be added to obtain elapsed time. Only responses with
timing fields contribute to the time breakdown. Older rows still count
toward the operation totals.

- `candidate_visits` counts earlier predictors reaching the four-cell check
  after global margin pruning. Older rows count all earlier predictors.
  `eligible_labels` includes label expansion.
- `null_fits` counts fits across eligible joint sample subsets. A response
  with no eligible pairs needs zero fits. A response with many distinct
  intersections can need many fits. The score bound runs after this work.
- `null_cache_hits` counts local reuse. Historical threaded rows also
  include waits for another worker.
  For a completed response, fits plus hits must equal the number of eligible
  joint subsets. `subset_hits` counts reuse of covariance preparation for
  new fits. A complement view can require a new fit or reuse an existing one.
  `refinement_rejected` is included in `rejected_by_bound`.
- `rejected_by_bound` and `exact_scores` count predictor designs.
  `distal` counts labels. `effect_fits` counts actual signed refit attempts.
  Different labels can share a fit.

The original 0.9.6 bounded scan (`d47c1f3`) counted visited pairs. It grouped
predictors by joint mask too, and used process workers and packed blocks.
It ran distance checks and effects after scanning. The later 0.9.6 path
(`196b2f1`) added global pruning and predictor hierarchies. Current DBG
cleaner production uses persistent processes, packed eligibility, grouped fits
and conservative variance bounds. Each worker handles a complete response
through scoring. Only the parent holds the placement table, checks distances,
refits distal effects and writes completed responses to SQLite. Comparing progress lines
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
Tool 2 automatically reads the chromosome projection embedded in the
selected DBG cleaner run's `overview.html` when present. DBG cleaner 0.5
creates this projection with its own `--reference` option. To require a
specific preview for the same graph, use `--reference-preview PATH` or

```sh
DBG_PREVIEW=/path/to/reference.html bash examples/run_kovar.sh mydataset --view-only
```

KOVAR reads JSON without executing page scripts. For a recorded preview
it checks the HTML and graph hashes against the DBG cleaner receipt.
For standalone previews it checks sample order, locus IDs, families and
carrier counts. These checks cannot establish byte-for-byte graph identity.
An explicit preview must contain a projection. Keep the original calculation
inputs unchanged. Set `DBG_RUN` and `RESULTS` if the original directories
are no longer the runner defaults.

Without a projection, Tool 2 selects the sample with the most single-copy
loci, breaking ties by fewer contigs and then sample ID. To force a sample
even when a projection exists, use KOVAR's `--reference SAMPLE_ID` or
`REFERENCE=SAMPLE_ID` instead of a preview override.

**Distance evidence.** Run the existing dataset with `--view-only` to refresh a completed view.
The default and paper figures retain only successful strict distal refits.
Use the Evidence menu to inspect all significant score labels, or select
one class. Proximal takes precedence if any observed gap is within the
cutoff. Strict distal requires a measured gap in every co-positive isolate.
Partial means all measured gaps exceeded the cutoff but some isolates
lacked a measured gap. Unknown means no gap was measured. Partial and
unknown labels remain unresolved in the calculation. A reference position
can be available for either class.

The score view colours by signed −log10(p), saturated at ±40. The sign
comes from the score estimate. The side panel shows the score p-value,
measured and co-positive counts, and fitted beta only when available.
The TSV download `evidence.tsv.gz` includes every significant label,
original score and distance fields, placement fraction, one-based display
coordinates, mapping methods and map status. It excludes failed scores.
For large score views peaks are kept separately per class, sign, layer
and bin. Bins, regions, the distal unplaced export and SVGs remain specific
to successful strict refits.

**Interactive figure.** Open `view/matrix.html` offline. Select all pairs or
one of three layers, search by family, locus or feature, and drag to zoom.
Hover to preview a fitted pair on the ring and both neighbourhoods. Click
to pin it, then click the same cell to cycle through its associations.
The arrows step through the selection. Expand the details for the original
predictor and response, alignment columns, source alleles and test ID.
The sample count n refers to the isolates used in the fit. The displayed gap
is the minimum parent CDS gap defined above. Map PNG saves the current map.
Expand Help and interpretation for placement symbols and missing data.

**Paper figures.** `view/paper.svg` compares gene carriage with carriage (A),
carriage with an allele profile (B), and profiles at different loci (C).
Both orientations of a carriage–profile pair appear in B. Only legacy
SNP-inclusive results have six interactive layers and an additional
`view/paper_layers.svg`. Each SVG uses editable text and the region and
resolution specified at export.
Browser filters affect only the interactive map and its PNG.

Each panel selects the largest absolute fitted β per cell and sign and
plots it at the corresponding locus coordinates. Dot diameter stays at
0.76 mm at the exported width of 180 mm, independent of bin count. Marks
may overlap. Opposite signs in a cell use semicircles. For the same range
on both axes, positive coefficients occupy the upper triangle and negative
coefficients the lower. Axis order encodes position. Colours saturate at ±4.
Blank space indicates no displayed estimate. Panels can differ in callable
samples and share tests. `view/paper_caption.txt` reports cutoffs, plotted
peaks, distinct peak tests and omitted labels.

**Chromosome coordinates.** Both axes, the linked ring and the paper figures
use the same chromosome and length. All feature labels inherit
the parent locus position. The ring follows DBG cleaner's orientation and
origin. The ring and neighbourhood tracks identify estimated positions.
Regional SVGs outline pairs with at least one estimated position.

- Exact matches use the CDS centre and a filled ring marker.
- An open circle marks DBG cleaner's interpolated position between two
  exact anchors. The details show the bounding interval.
- A triangle marks a one-sided hint at the sole anchor's position. The
  locus has no known span there. Several loci may share a point.
- Unsupported or ambiguous loci stay off the axes. Tool 2 never fills
  missing chromosome positions from another assembly. The minimum physical
  gap and association estimates always come from the saved calculation.

**Sample coordinates.** The display concatenates contigs by decreasing length, then name, with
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
- The interactive view uses an open ring marker
  and shows the bounding interval. No inferred position enters the fitted
  association or the minimum gap calculation.
- Multiple reference copies, conflicting intervals and unsupported placements
  stay off the axes. The unplaced list and `unplaced.tsv.gz` cover successful
  distal labels with either endpoint off the map, regardless of zoom or region.

`locus_order.tsv.gz` reports one-based contig and cumulative positions,
placement status, method, anchors, strand and the original zero-based DBG
cleaner centre where available. Start and end give the CDS span for direct
placements, the anchor centres for two-sided estimates or blanks for one-sided
hints. `visualisation.json` records the source, counts and preview SHA-256
when used. Use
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

Tree nulls use the restricted tree directly. The deepest shared ancestor
of two retained tips determines whether the covariance has any off-diagonal
entry above the solver tolerance. Only dense fallbacks and signed effect
refits request a dense covariance and eigensystem. Each process reuses
preparation for an exact sample mask within its own bounded subset cache.
The progress report counts these requests under
`dense_subset_builds` and `dense_subset_hits`. Older checkpoint rows lack
those counters. Distinct intersections can still require many null fits. Pair
enumeration remains quadratic in the retained pattern count. Start with a
pilot before sizing a large cohort. See the [benchmark](../benchmarks/README.md).
