# Bounded discovery and neighbour estimates

These optional paths run in the three [existing tools](three_tools.md). Start
with a small representative panel and keep separate output directories for the
reference and accelerated calculations. Old completed datasets remain readable.
Fresh reconstruction creates the reusable coordinate and pattern indices.
Code fingerprints protect old checkpoints. Start a new output after upgrading.

## Example

```bash
kovar-reconstruct --fasta prepared_inputs/cohort.sample_ids.fasta \
    --unitigs graph.unitigs --panaroo panaroo_results \
    --assemblies assemblies --out reconstructed --threads 2

kovar-calculate --input reconstructed --tree rooted.nwk \
    --search bounded --effect-backend neighbour --distal-bp 10000 \
    --threads 4 --out results_bounded

kovar-visualise --input reconstructed --results results_bounded \
    --out overview --index views.sqlite --bins 384
kovar-visualise --input reconstructed --results results_bounded \
    --out detail --index views.sqlite --region 0:100,200:300
```

On a small panel, omit both acceleration switches and change the output path to
run the exhaustive dense reference. Use the same reconstructed input, tree and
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

`similar_loci.npy` orders representatives by missing mask and packed presence
bits. This is a locality heuristic. It does not require all-pairs clustering.
The index summary reports distances between adjacent distinct patterns within
each mask. These are not nearest-neighbour distances. MAF filtering precedes
bucket construction in Tool 2. Original IDs determine model orientation.

`placed.bin` holds bits for observed, resolved positions. `placed_contig.npy`
and `placed_start.npy` are disk-backed arrays requiring 12 bytes per
locus-sample combination in addition to the catalogue. Intersecting bits
limits coordinate reads to co-placed samples. Every same-contig observation
still contributes to the minimum and coverage. A gap at or below the cutoff in
any measured isolate vetoes the pair. Coverage remains essential because missing
or unchecked placements may conceal a shorter gap.

## Bounded search

`--search bounded` covers all retained pattern pairs, including pairs with
missing data. It keeps the existing four-cell gate and Bonferroni family.
Jobs partition the lower-ID predictors for each response. A group of 32
patterns with a common mask has a Hamming medoid and a saved maximum radius.
Mask intersection cannot increase that radius. An anchor cell count can
change by at most the radius. Unresolved eligibility is checked with packed
0/1 intersections. Missing entries belong to neither set.

For a common response null and callable set, write U = x'r and V = x'Qx.
Here Q is the precision after projecting out the intercept. Logistic working
weights are at most 1/4 and the random-effect covariance is positive
semidefinite. Thus 0 ≤ Q ≤ I/4 in quadratic form. If a predictor differs
from the anchor in at most k entries, the change in U is at most k in
absolute value and the change in sqrt(V) is at most sqrt(k)/2. These bounds
enclose the ordinary score U²/V. A positive lower bound on the denominator
is required. A bound wholly above or below the guarded cutoff can settle
the group. Bounded positives have a P-value interval and empty `p_exact`.

Remaining predictors are grouped by joint mask, with recursive subdivision
and sparse updates on changed indices. Wide or numerically ambiguous groups
use ordinary scoring. The sparse updates share a principal submatrix across
members. Building the projections, locating changes and checking masks have
nonconstant costs. The worst case still visits quadratically many pairs.
`search_counts` includes both prepass and later group decisions.
`block_decided` is a subset of bounded decisions. `score_failures.tsv.gz`
records failures for complete and partial comparisons in this mode.

## Neighbour effects

`--effect-backend neighbour` acts only after statistical and distance
selection. Identical pattern pairs share a single estimate. Within an export
batch of 1,024 locus rows, distinct qualifying predictors are ordered by
similarity in groups of up to 128 per response, then split by joint sample
mask. Small groups, sparse cells and unusual patterns use full dense fits.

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
