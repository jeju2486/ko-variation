# Bounded discovery and neighbour estimates

This page uses the legacy [three-tool numbering](three_tools.md).
For current Tool 1 calculations, see [DBG cleaner runs](conditional.md).
These optional paths apply to unitig inputs. Start
with a small representative panel and keep separate output directories for the
reference and accelerated calculations. Old completed datasets remain readable.
Existing Tool 1 datasets remain usable. Start Tool 2 in a new output directory
when upgrading from any earlier calculation revision, including bounded search
with export-batch groups. Old code fingerprints and effect groups differ. Repeat the new command with `--resume` to continue.

## Example

```bash
kovar-reconstruct --fasta prepared_inputs/cohort.sample_ids.fasta \
    --unitigs graph.unitigs --panaroo panaroo_results \
    --assemblies assemblies --out reconstructed --threads 2

kovar-calculate --input reconstructed --tree rooted.nwk \
    --mode production --distal-bp 10000 \
    --threads 4 --out results_bounded

kovar-visualise --input reconstructed --results results_bounded \
    --out overview --index views.sqlite --bins 384
kovar-visualise --input reconstructed --results results_bounded \
    --out detail --index views.sqlite --region 0:100,200:300
```

On a small panel, use `--mode reference` and change the output path to
run the exhaustive dense reference. Both modes use dense nulls. Production
uses bounded search and neighbour effects. For individual comparisons,
use the separate search and backend flags instead of a preset. Use the same reconstructed input, tree and
testing settings. Compare ordered pattern IDs, qualified locus pairs, signs,
coefficient errors, failed fits, measured gaps and time by stage. Either switch
can also be evaluated independently.

## Reconstruction

Tool 1 records up to eight anchors per arm. Immediate comparisons still use
three anchors to allow short insertions. Tied contexts can use the longer
shared sequence to detect conflicts. Inspect split counts after upgrading.

The optional `--local-absence` changes draft calls. For a split intergenic
locus with unique flanks, Tool 1 allows a zero when the two anchor CDS are
consecutive on one continuous ACGT interval and every observed copy in the
sample is placed by two-sided evidence elsewhere. Overlap with the interval
including its anchors, uncertain placements or contig breaks prevent this
inference. Original absences and explicit complete assemblies retain their
existing rules. Validate on fragmented complete genomes before using this
heuristic. The reconstruction summary counts these additional zeros.

Binary calculations sort the retained representatives by packed presence.
All active patterns share one cohort. The mask-specific steps below also
support legacy `--masked-calls` calculations.

Tool 1's `similar_loci.npy` orders representatives by missing mask and packed presence
bits. This is a locality heuristic. It does not require all-pairs clustering.
The index summary reports distances between adjacent distinct patterns within
each mask. These are not nearest-neighbour distances. MAF filtering precedes
hierarchy construction in Tool 2. Original IDs determine model orientation.

`placed.bin` holds bits for observed, resolved positions. `placed_contig.npy`
and `placed_start.npy` are disk-backed arrays requiring 12 bytes per
locus-sample combination in addition to the catalogue. Intersecting bits
limits coordinate reads to co-placed samples. Every same-contig observation
still contributes to the minimum and coverage. A gap at or below the cutoff in
any measured isolate vetoes the pair. Coverage remains essential because missing
or unchecked placements may conceal a shorter gap.

## Bounded search

`--search bounded` keeps the full Bonferroni family and accounts for every
retained pattern pair. It uses no PC shortlist or random rejection.

1. For a minimum cell count of c, a pattern needs at least 2c observed zeros
   and 2c observed ones. Skip the search for patterns that cannot meet this rule.
2. Within each missingness mask, bisect the existing similarity order into a
   balanced tree. Each node stores a midpoint pattern, maximum Hamming distance
   from it and sorted pattern IDs. A binary search counts the lower-ID
   predictors for each response without enumerating a rejected branch.
3. Process one response per job. Group predictors by the jointly observed
   samples so they can reuse one null fit. Intersecting with the response
   mask can only shrink the radius. Each cell count can change by at most
   that radius. Skip a node when even its best possible smallest cell fails.
4. When the cell bounds establish eligibility, try the score bounds below.
   Descend only when the node is unresolved. Check remaining leaves and
   short runs in packed batches. When all retained patterns are complete,
   each worker counts the ones per pattern once. Given counts a and b in
   n samples, one packed intersection gives h shared ones. The four cells
   are h, a−h, b−h and n−a−b+h. With any incomplete patterns the original
   four intersections still distinguish zeros from missing entries.
5. For complete data, check eligible predictors against a lower bound on
   their score variance before the more expensive batch calculations. This
   step can only reject a pair. Uncertain decisions continue through the
   existing anchor and sparse update paths.
6. Before directly scoring a wide batch, try progressive variance bounds
   for complete data with a dense fit, positive τ, at least 256 samples and
   at least eight remaining predictors. Small batches use direct scoring.

For fitted working weights W and covariance K, the intercept-adjusted
variance V is the minimum over c of
`(x−c1)' (W⁻¹ + τK)⁻¹ (x−c1)`. If L bounds the largest eigenvalue of
`√W K √W`, the inverse in this expression is at least `W/(1 + τL)`
in quadratic form. For binary x, let s be the sum of weights over its
ones and t the total weight. Minimising the simpler weighted sum gives
`V ≥ s(1−s/t)/(1 + τL)`. Dense fits supply the weighted eigenvalues.
For tree fits the largest row sum of KW bounds the same eigenvalue because
KW is nonnegative and similar to the symmetric weighted matrix.

The worker computes s and the ordinary score U together. It rejects only
when U² lies strictly below the critical statistic times the lower bound,
with outward numerical margins. Near-singular or ambiguous cases continue
to the previous calculations. The full testing family and thresholds stay
unchanged. No new checkpoint files are required. Removing rows from a
batch can change which surviving hits receive an interval or an exact P.

For a common response null and callable set, write U = x'r and V = x'Qx.
Here Q is the precision after projecting out the intercept. Logistic working
weights are at most 1/4 and the random-effect covariance is positive
semidefinite. Thus 0 ≤ Q ≤ I/4 in quadratic form. If a predictor differs
from the anchor in at most k entries, the change in U is at most k in
absolute value and the change in sqrt(V) is at most sqrt(k)/2. These bounds
enclose the ordinary score U²/V. A positive lower bound on the denominator
is required. A bound wholly above or below the guarded cutoff can settle
the group. Bounded positives have a P-value interval and empty `p_exact`.

Nearby unresolved predictors share sparse updates on changed indices.
For a wide group, progressive refinement uses the same intercept projection
as the ordinary score. Let A be the projected predictor scaled by √W,
z its coordinates in the weighted eigenbasis and dᵢ = 1/(1 + τλᵢ).
The variance is the sum of dᵢzᵢ². After processing the largest 8, 32 and
128 eigenvalues in turn, bound the remaining contribution from below by
the smallest remaining dᵢ times (‖A‖² minus the sum of processed zᵢ²).
Only unresolved rows need additional coordinates. The critical value stays
fixed. Skip direct scoring only if every row is safely negative. Otherwise
score the original batch intact, preserving the calculation of exact P
values and failure statuses. This step leaves anchor decisions unchanged.

The index stores up to O(P log P) IDs for P patterns. Weak clustering or many different
masks can still require quadratic pair work. The coordinator commits each
response with its hits and failures in a single transaction.

In `calculation_summary.json`, `search_counts.visited` counts pairs accounted
for, including `globally_ineligible`. `excluded_patterns` counts patterns
removed by the margin rule. `nodes_checked` counts hierarchy nodes examined,
`block_ineligible` counts pairs excluded by node cell bounds and
`block_decided` counts pairs resolved by node score bounds. The last count
is already included in `bounded_positive` and `bounded_negative`.
`single_overlap_pairs` counts individual cell checks using one intersection.
`variance_checked` counts eligible predictors reaching the variance check.
`variance_rejected` counts initial rejections. `refinement_rank_8`,
`refinement_rank_32` and `refinement_rank_128` count rows entering each
refinement stage. `refinement_checked` counts rows entering the first stage.
`refinement_rejected` counts rows in batches skipped entirely. Both rejection
counts are disjoint subsets of `bounded_negative`. Older completed
responses contribute their original counters only. A counter may be absent
if no job recorded it.
`score_failures.tsv.gz` records failures for complete and partial comparisons.

The `active_mask_summary` describes distinct masks after the frequency and
margin checks. `search_rates` divides individual, score-bound and ineligible
pair counts by the full retained pair count. Unscored failures are separate.
Individual counts include sparse and ordinary attempts. Anchor evaluations
are work performed to bound a group, not additional hypotheses. The null
cache hit rate counts repeated worker requests. Many predictors may share
one request. `response_mask_groups` counts candidate joint masks per response
before all eligibility checks, while `null_fits` counts actual cache misses.

## Reading the profile

Read `calculation_summary.json` after Tool 2 finishes. Run 0.9.7 in a new
calculation directory because the checkpoint schema now records timings.
Tool 1 data are reusable. The two presets still resolve to the same statistical
settings as in the previous revision.

* `elapsed_seconds` covers input checks through hashing the exports.
  `wall_seconds` partitions this invocation. The original four `seconds`
  fields remain for compatibility. On a completed resume, search time is zero.
  Rechecking the distance file still takes time.
* `index_build` covers ordering and, in bounded mode, the hierarchy.
  `gap_queries` covers the batched coordinate queries. The remainder of the
  distance stage includes expansion, file access, compression and checkpoints.
  `effect_index` covers preparing distinct neighbour jobs. `effect_jobs`
  includes scheduling, fitting and commits. `export_io` includes table
  lookups, classification, formatting, compression and writing. These are
  elapsed phases, not pure disk service times.
* `search_worker_seconds` sums time inside completed worker tasks, including
  restored tasks. Parallel workers overlap, so never add this to wall time.
  In production, `eligibility` times the packed cell pass. `hierarchy`
  includes node cell checks and anchor scoring. `null` includes cached
  lookups and fitting. `variance_bound` times both initial and progressive checks.
  `direct` and `sparse` time individual score kernels.
  `leaves` covers leaf ordering, bounds and processing outside those kernels.
  `grouping` covers remaining work such as joint-mask setup. Reference mode
  exposes the complete engine's native timers plus incomplete comparisons.
  Compare wall time across engines because their internal phases differ.
* In bounded mode, `hamming` covers unresolved batches reaching the sparse
  decision. `mean_individual` averages changes from an anchor per row.
  `mean_union` averages distinct changed positions per batch. `wide_rows_le_8`
  counts individually close rows in batches whose union exceeded 32 positions,
  including batches resolved by refinement. Eight is a diagnostic label only. Empty means
  are null. The direct reasons in `search_counts` are `direct_small`,
  `direct_projection_failure`, `direct_wide` and `direct_recheck`.
  Absent counters are zero. Bounds and sparse updates preserve the score rule.
* In production, `effect_reuse` reports approximations per distinct qualifying
  pattern pair and extra locus rows sharing a fit. Internal audit refits
  count as full fits. Dense and tree caches can span multiple cutoffs, so
  their method counts describe the cache and repeated rows are unspecified.
  Use [independent refits](../benchmarks/README.md#tool-2-decision-and-effect-checks)
  to assess errors by Hamming distance. A completed neighbour cutoff skips
  regrouping on resume. Export still checks that every required record exists.

## Distance restart

Distance output is a single gzip TSV with one header. Each compressed member
holds up to 262,144 locus rows. After flushing the member, the coordinator
atomically records the committed row count, byte offset and cumulative SHA-256.
Repeating the command with `--resume` verifies this prefix before discarding
an incomplete tail. It scans past committed expansions without recalculating
their measurements. A truncated or corrupt committed prefix stops recovery.
Keep the partial file and the entire checkpoint directory together.

## Neighbour effects

`--effect-backend neighbour` acts only after statistical and distance
selection. Identical pattern pairs share a single estimate. A first pass through the distance table
indexes all distinct qualifying pattern pairs in SQLite for this cutoff.
Predictors for each response are sorted by similarity, grouped in sets of
up to 128 and then split by joint sample mask. Each job commits atomically.
Changing the export buffer, repeated locus rows and restarting between jobs
cannot change group boundaries. This costs one extra streaming read per cutoff. Small groups, sparse cells and unusual patterns use full dense fits.

For an anchor fitted by PQL, freeze its last working response z, weights and
phylogenetic variance. Project only the intercept out of the resulting
precision Q. For a neighbour x = a + d, compute the working coefficient

```text
             a'Qz + d'Qz
beta = ------------------------
       a'Qa + 2 d'Qa + d'Qd
```

Each member has its own numerator and denominator. This approximates a
converged alternative fit. It cannot establish direct interaction.

The current experimental guards require four group members, five observations
per cell and at most min(8, max(1, floor(callable / 64))) changed calls.
Check the anchor reconstruction, refit a farthest member and sample a further
set of ceil(neighbours / 32) members with a deterministic seed. The two
audit selections can overlap. Audit fits are retained. A failed audit, sign
disagreement or absolute error above 0.10 sends remaining members for
regrouping or full fitting. Individual nonfinite or opposite-sign candidates
are also refined. Eight subdivision levels cap recursion. These are engineering
choices. The audit is an internal check and cannot guarantee 0.10 error for
unaudited members. Use independent held-out full fits for calibration.

Inspect `beta_method`, `anchor_predictor`, `changed_samples` and
`audit_abs_error` in the association table. An anchor is a predictor pattern
ID with the same response. Rows with an audit error have a full fit.
`NEIGHBOUR` marks an approximation. Check `beta_status` for failures.
`calculation_summary.json` reports method counts and audit errors over
distinct pattern pairs. Changing the distance cutoff with `--resume` reuses
distance evidence but scopes neighbour results to each cutoff because the
qualifying groups can change.

## Regional views

`--bins` sets the maximum resolution per axis from 1 to 768. The optional
`--index` file can live beside a view, with its own filename. Building it costs an extra
pass and disk space proportional to distal rows. Reuse the same SQLite file
to query 256-rank tiles without rereading all associations. Creation verifies
the export digest. Reuse checks the saved digest identity, size and modification
time. A timestamp-only change triggers a digest check, so a byte-identical
copy remains usable. Use a fresh index if the export content changes.

The HTML displays signed effects, positive and negative counts, numbers of
neighbour estimates and mean measured isolate counts. Inspect a bin for the
peak method, pattern anchor and gene families. `regions.tsv.gz` lists
four-connected components of occupied bins with zero-based, half-open bin
bounds. Mirrored regions can appear twice. These descriptive regions change
with resolution and do not define independent biological discoveries.
