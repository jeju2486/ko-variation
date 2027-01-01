# Manuscript reproducibility and development

## Conditional score audit and component power

```sh
bash examples/run_kovar.sh saureus --audit-scores
python -m benchmarks.conditional_power --samples 613 --panels 10 --flip 0.37
```

The audit needs the original tree, DBG inputs and completed bounded tree
profiles. Use `TREE` for an external rooted tree. It replays up to
`AUDIT_RESPONSES` (default 3) random eligible responses per component,
plus all responses with exported failures. It compares the production
path with scalar eligibility and unrestricted scoring in the original
orientation, and checks reported hits against the exports. It leaves
checkpoints untouched. A difference in decision or reported probability
(relative tolerance 1e-6, absolute floor 1e-300) returns a nonzero exit.
Shared score code is not independently validated. Sample counts include
targeted failures, so they cannot estimate cohort-wide discovery rates.

The power benchmark uses the nine-locus fixture with independent seeds
for planted and null panels. `--flip` controls how often two linked binary
states differ. It compares global Bonferroni with equal division of alpha
across CC, mixed and VV before distance filtering. Use `--families CC MIXED VV`
to supply the original pre-screen label counts as three integers.
This changes only the cutoffs. The simulation does not reproduce a full
cohort's lineage structure, frequency spectrum or genome-wide null burden.
Neither diagnostic changes production correction.

## Full conditional calculation

```sh
bash examples/run_kovar.sh --benchmark-production --samples 613 --threads 2
```

This runs Tool 1 in temporary directories with synthetic DBG cleaner
profile inputs. Each panel has nine loci, five variable carriage features,
and ten profiles derived from five biallelic SNPs. The planted panel includes CC, CV,
VC and VV associations. The second panel has no planted associations.
The benchmark compares dense exhaustive, dense bounded and default tree
bounded results, including the multiple-testing family, eligibility,
exported labels, physical distance, fit status and signed effects.
It reports score differences separately. Times include input validation,
checkpoint writes and exports, excluding input generation, tree warm-up
and visualisation. It does not read or change production files.

The following historical results include individual SNP tests (revision 2).
One local Windows run at 613 isolates and two workers gave these elapsed
seconds after warm-up. Both bounded methods recovered the same 16 labels
for A–B, C–D, E–F and G–H as exhaustive search. The final fitted coefficients
matched exactly. No method reported a label on the null panel.

| Panel | Dense exhaustive | Dense bounded | Tree bounded |
|---|---:|---:|---:|
| Planted, seed 42 | 7.268 | 5.125 | 3.114 |
| Null, seed 43 | 3.701 | 2.813 | 0.305 |

Nine tree-path effect refits used two dense preparations and seven cache
hits. The null panel required no dense preparations. In a separate paired
run with the same settings, the previous tree code (`62a1eba`) took
3.689 and 0.547 seconds, and the updated tree code took 3.287 and 0.321
seconds respectively. All exported scores and effects matched between
tree versions. These small panels cannot predict whole-cohort runtime or
establish error rates.

## Conditional versus carriage-adjusted regression

The benchmark runs before any production
input selection, output cleanup or checkpoint access.

```sh
python -m pip install -e .
bash examples/run_kovar.sh --benchmark --samples 613 --panels 16 --out synthetic.tsv
```

Equivalent entry point: `python -m benchmarks.hierarchical`. Without arguments
it uses 384 isolates, eight panels and seed 42. The TSV is optional and must
be a new file. The benchmark requires Numba and runs with one BLAS thread.

Each panel contains four prespecified variant–variant tests on a synthetic
12-clade tree. Each pair has correlated gene carriage and independent Gaussian
phylogenetic effects for each generated trait. Among B carriers the simulated
log odds of the B variant include a carriage effect for A and a contrast
between the target and alternative A variants. The scenarios are null,
carriage only, positive variant effect and a negative variant effect with
positive carriage effect. Each variant call has 2% independent missingness.
All three scans require the same 5% feature MAF and at least 20 per cell
among jointly callable carriers. Bonferroni uses all four planned tests
per panel, including ineligible tests. This is a small synthetic family.

- **Dense** and **tree** use the production conditional nulls on joint
  carriers, followed by the same dense effect model.
- **Hierarchical** includes callable B carriers lacking gene A. It excludes
  unresolved A carriers and includes A carriage as a nuisance covariate in
  both the dense null and alternative unless constant. The allele coefficient
  compares target and alternative A carriers. There is no fourth category.

Scan time includes subset preparation, null fitting and scoring after tree
warm-up. Synthetic data generation, shared eligibility checks and per-pair
dense effect refits are excluded. Every successfully scored pair is refitted
to avoid selecting on significance when measuring beta recovery. Reported
FP/TP denominators count successful null/signal scores. Signal MAE uses
successful planted-effect refits. Failures and tree fallbacks are separate.
This measures individual fits with distinct masks. It does not estimate
whole-genome runtime, cache reuse across many predictors, distance filtering
or genome-wide false-positive control.

One local Windows run at 613 isolates, 16 panels, seed 42, after warm-up
gave the following totals. All 64 pairs were eligible. There were no failed
fits or tree fallbacks.

| Method | Scan (s) | All effect refits (s) | False positives | True positives | Signal beta MAE |
|---|---:|---:|---:|---:|---:|
| Dense | 7.875 | 8.454 | 0/32 | 32/32 | 0.210 |
| Tree | 1.140 | 8.620 | 0/32 | 32/32 | 0.210 |
| Hierarchical | 14.244 | 14.062 | 0/32 | 32/32 | 0.215 |

Maximum absolute p-value differences from dense were 3.47e-8 for tree
and 0.188 for hierarchical. The same decisions on this panel do not imply
interchangeable models. A smaller run (384 isolates, eight panels, seed 42)
had 26 eligible pairs and all methods called one of 15 null pairs positive
and detected 10 of 11 eligible planted effects.

## Unresolved carrier sensitivity

Run from the development checkout. Omit the run path for the synthetic
experiment. On real data the rooted tree is optional.

```sh
python -m benchmarks.unresolved
python -m benchmarks.unresolved "$DBG_RUN" --tree "$TREE" --fits 20
```

This read-only diagnostic counts unresolved carriers across all loci.
It keeps the current default MAF 0.05 label set, response order, four-cell
minimum 20 and original Bonferroni family fixed. It samples 50,000 label
pairs with replacement (seed 42), or enumerates smaller sets, skipping
same-locus pairs. Larger runs may miss rare changes. Use `--pairs` to vary
the sample size. Distinct masks are a description of the inputs, not a
prediction of null-fit counts.

- **1** assigns every unresolved carrier the target variant for that
  individual comparison. This is a stress test. Mutually exclusive profiles
  cannot all be the true allele.
- **2** removes carriage where the whole allele is uncallable. This can
  contradict observed gene detections. Variant comparisons already exclude
  these observations. Missing sites alone never erase a known gene.

Compare each with the current mask. Changes in eligibility are reported
separately from changes in unadjusted log odds among jointly eligible pairs.
With a tree, the first `--fits` changed and jointly eligible pairs per
scenario get dense KOVAR score tests and signed refits. Score flips count
changes at the original corrected threshold among successful paired fits.
This diagnostic omits distance filtering and does not recompute the full
discovery set. It writes no results or checkpoints.

Synthetic example with 600 carriers and 600 noncarriers, 12 hidden calls
among carriers, 10,000 random draws per condition and two concentrated
patterns. Values below are mean absolute errors against the complete
table's unadjusted log odds ratio under random masking.

| True variant log OR | Variant masked | Variant forced to 1 | Carriage forced to 2 |
|---|---:|---:|---:|
| 0 | 0.0301 | 0.0830 | 0.0180 |
| 0.8109 | 0.0272 | 0.1003 | 0.0182 |

The last column measures a different outcome. Observed carriage has zero
error in both examples. When the 12 hidden calls all come from a cell with
30 target carriers, masking leaves 18 and the variant pair loses eligibility.
These scenarios do not measure cohort prevalence or solver speed.

For a running DBG cleaner calculation, use the read-only
[Tool 1 progress report](../docs/conditional.md#reading-progress).
Historical unitig benchmarks below retain the three-tool numbering.

## Optional markers

Run `python -m benchmarks.conditional_markers` for a paired comparison with
320 synthetic samples, seed 42 and three alternating single-worker runs per
configuration. The times below cover calculation only on a Windows workstation.

| Allele representation | Markers | Bonferroni family | Null fits | Median seconds | Planted locus pairs recovered |
|---|---|---:|---:|---:|---:|
| Common alleles | Off | 98 | 22 | 2.20 | 4/4 |
| Common alleles | On | 172 | 30 | 2.79 | 4/4 |
| Split alleles | Off | 72 | 12 | 1.57 | 3/4 |
| Split alleles | On | 138 | 29 | 2.51 | 4/4 |

Splitting each of two C states across 25 backgrounds places every exact
allele below 5% frequency. One marker tags a shared C state and recovers
the C–D association. This constructed counterexample demonstrates a possible
loss of sensitivity. The frequency of this problem and the runtime difference
on real graphs remain unknown. The benchmark simulates calls directly and
excludes graph construction. Shared significant non-marker rows agreed in
both comparisons. The two feature sets have different multiple-testing
thresholds and need not give identical results in general.

## Conditional Tool 1 pilot

Run `python -m benchmarks.conditional --null-panels 20` with psutil installed.
The temporary synthetic tables exercise the calculation contract directly.
They do not benchmark assembly or cleaner accuracy. The 320 samples are
arranged in clades of 16. Independent Bernoulli draws and 23% flips plant one
pair per component, with a separate null locus, shared marker IDs at distinct
positions, unresolved carriers and different allele and marker masks.

Three paired single-worker runs on Windows (seed 42) gave median elapsed
times of 3.47 s exhaustive and 2.52 s bounded, about 27% lower. The combined
benchmark process peaked at 111.5 MiB working set. Both modes found the four
planted locus pairs, 11 oriented tests and 16 labels with matching scores and
signed effects (relative tolerance 1e-9). Of 172 eligible labels, compression
left 111 calculations and the bound rejected 100. Null fits fell from 40 to
30, exact scores from 172 to 11 and effect fits from 16 to 11.

Under independent null draws (seeds 45–64), 2 of 20 panels had discoveries.
Exhaustive reruns confirmed both (51 and 57). There were no failed score
labels. This small pilot cannot establish 5% family-wise calibration or
predict performance with population structure, correlated missingness or
large real graphs. Agreement checks implementation consistency only.

For the paper's matched S. aureus evidence benchmark and transferable complex
prediction inputs, see [S. aureus biological validation](saureus_validation.md).

These tools are optional and are not imported by a normal KOVAR run. Keep outputs
outside the checkout, retaining identities, sample selections, checkpoints,
comparison tables and figure source data. Numerical and candidate universes must
match before comparing recovery percentages.

## Progressive variance refinement

Use the development checkout with a trusted copy of the earlier worker.
The benchmark imports that Python file and uses the same installed libraries
and supporting modules for both workers.

```bash
git show 99366b2:ko_variation/bounded_loci.py > ../bounded_99366b2.py
python -m benchmarks.progressive --baseline ../bounded_99366b2.py --out ../progressive.json
```

Each panel tests one response against 32,768 predictors in 768 samples.
Eight predictors copy the response with independent flips at rates from
0.15 to 0.85. The rest are independent binary draws. A block covariance
has diagonal 1 and within-group correlation 0.9. Responses follow balanced
group labels with the indicated flip probabilities. The last setting gives
an independent response. All runs use the 20-count rule and 0.05 divided by
the number of unordered pairs among 257,000 patterns.

The following single-worker measurements used Python 3.11.5, NumPy 2.4.6
and SciPy 1.17.1 on Windows with one BLAS thread. Each row sums both seeds
(712 and 713), averaging two runs per seed in opposite orders. Times include
model setup, fresh null fitting and search. Input generation, indexing,
checkpoint I/O, distance and effects are excluded.

| Groups, flip rate | Direct before | Direct after | Before (s) | After (s) | Exhaustive hits matched |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2, 0.15 | 34,569 | 676 | 5.205 | 3.722 | 10/10 |
| 16, 0.20 | 6,864 | 370 | 3.814 | 3.273 | 12/12 |
| 16, 0.50 | 15 | 15 | 2.052 | 2.011 | 13/13 |

All 196,608 tested pairs were eligible. Both versions matched all 35
exhaustive hits, all among the 48 planted pairs. Baseline and updated hit
records, including P values, matched exactly. Of 41,240 predictors entering
rank 8, 4,273 reached rank 32 and 22 reached rank 128. Whole-batch rejection
avoided 40,387 direct scores. The independent controls never entered
refinement, so their small timing difference reflects run variation.
The 18.6% aggregate time reduction depends on this mix of selected responses.
It does not establish a production speedup.

In a separate full Tool 2 check, 116 patterns across 320 samples took
17.50 s before and 15.92 s after in one fresh run each. Resuming 35
responses committed by 99366b2 preserved their records and completed all
115 response jobs. The decompressed pattern, distance, association, effect
and failure tables matched both fresh runs byte for byte.

## Synthetic publication benchmark

From the development checkout with KOVAR installed, add the benchmark-only
dependency and choose a new table path outside the repository.

```bash
python -m pip install psutil
python -m benchmarks.publication_benchmark --out ../kovar-pilot.tsv
```

The default pilot uses seed 712 and 20 independent families per validity
scenario. Increase `--replicates` for the intended precision of the family-wise
error rate (FWER). For example, 1,000 families per scenario give a Monte Carlo
standard error of about 0.007 at an FWER of 0.05. This runs 2,000 production
calculations in addition to the six timed calculations. The script creates
fresh temporary inputs and results for every family. It accepts no cohort
or checkpoint paths. The only persistent output is one long-format TSV.

All panels use 256 independent samples, a unit-length star tree, artificial
positions 20,000 units apart, one worker and unchanged Tool 2 defaults
(family alpha 0.05, Bonferroni correction, minimum cell count 20).
The table reports proportions on a 0–1 scale and `NA` for undefined metrics.

* **Global null and mixed families.** Each family starts with eight independent
  fair binary variables. In mixed families, columns 1 and 3 copy columns 0 and
  2 respectively, with independent flip probabilities 0.30 and 0.65.
  These are the only two dependent pairs. All 28 pairs count toward the
  family. Sensitivity, precision and false-positive rate pool production
  discoveries across replicates before effect fitting. FWER counts families
  with at least one false discovery. Its exact 95% binomial interval uses
  independent families as the sampling units. Report score failures alongside
  these rates. A small pilot cannot establish calibration.
* **Clustered panels.** Nested sets of 1, 2 and 4 blocks each contain one
  random pattern and 31 single-bit variants. Three targets differ from the
  first pattern at 72, 96 and 184 positions before masking. Each block and
  each target has a distinct single missing sample. These panels exercise
  the incomplete-pattern path. They measure agreement with exhaustive
  calculation separately from recovery of known truth. Inspect the direct,
  incremental and bounded counts to see which paths ran.
* **Effects and peaks.** Compare successfully fitted pairs shared by both modes.
  Report missing, extra and failed pairs separately. The table includes mean
  absolute error (MAE) over all matched fits and over neighbour estimates alone.
  Peak preservation counts identical winning pairs across the union of occupied
  signed bins in a 4 by 4 Tool 3 matrix, counting mirrored cells once. For
  changed winners with both reference effects available, report the largest
  absolute reference difference and count ties within 1e-8.
* **Cost.** Each size has one fresh reference run followed by one production
  run. Wall time covers the Tool 2 subprocess including startup and I/O.
  The sampled peak sums resident memory across its process tree roughly every
  20 ms. Shared pages can be counted repeatedly and short peaks can be missed.
  Log–log time slopes across the three sizes are descriptive. Repeat the
  timed experiment before making performance claims. These panels do not
  establish asymptotic complexity, calibration under population structure,
  or performance on real cohorts.

## PC40 and multilevel discovery

Run from the development checkout with `psutil` installed. Use new output
directories. Each completed panel has a JSON file, and `report.json` collects
the panels when the command finishes.

```bash
python -m benchmarks.pc40 --out ../outputs/pc40_binary --noise 32 128 --retain .1 .01
python -m benchmarks.pc40 --out ../outputs/pc40_lineage --retain .1 .01 --lineage
```

The benchmark compares exhaustive discovery, bounded search, hierarchy
alone and the same hierarchy with PC40 at each requested retention fraction.
Each arm starts in a fresh subprocess with one worker, dense null models,
dense effect fits and default statistical thresholds. The order rotates by
panel. Wall time includes startup, I/O and all Tool 2 stages. Screen time
is part of search time. Peak RSS sums process-tree samples every 20 ms.
It can count shared memory twice and miss short peaks.

Each seed supplies 192 tips in 48 four-tip clades. Four blocks of 36, 8, 8
and 8 related binary patterns each have one associated target. Two targets
have positive and two have negative associations. Block members differ from
the anchor at up to eight positions. Within-block pairs cannot supply the
required 20 observations in both discordant cells. The largest block exceeds
the hierarchy leaf size, so the comparison exercises multilevel refinement.
All synthetic gaps exceed the distal cutoff.

By default, the anchor is a random pattern and the target differs at 52,
56, 64 or 66 positions before any sign reversal. With `--lineage`, both
derive independently from a shared clade-level pattern with half as many
flips each. Each background pattern then has its own clade-level pattern
and 30 flips. This stresses the screen when signal aligns with tree PCs.
These are synthetic associations without a causal interpretation.

`recovery` is the fraction of exhaustive hit IDs also found by each arm.
The target is at least 99% on each panel. Empty reference sets have undefined
recovery. `missed` and `extra` list disagreements. Compare `planted_hits`
and `correct_sign` with all 60 planted pairs, including those excluded by
the four-cell rule. Hits outside the planted set are recorded separately.
For a given seed the two background sizes share signal pairs but have
different testing denominators. Results from overlapping panels and group
members are dependent. Neither high recovery on these small panels nor a
large reduction in coarse comparisons establishes performance on a cohort.

### Local synthetic comparison

The commands above gave the following results on Windows using seeds
712–714. Each entry gives recovered exhaustive hits across seeds and the
median wall time per run. The widths share signals within each seed.

| Search | Independent of tree, 96 | Independent of tree, 192 | Clade-associated, 96 |
|---|---:|---:|---:|
| Exhaustive | 144/144, 15.22 s | 128/128, 19.73 s | 167/167, 19.54 s |
| Bounded | 144/144, 8.12 s | 128/128, 11.08 s | 167/167, 11.71 s |
| Hierarchy alone | 144/144, 15.33 s | 128/128, 20.82 s | 167/167, 20.28 s |
| Hierarchy with PC40, 10% | 144/144, 14.68 s | 128/128, 20.26 s | 82/167, 16.49 s |
| Hierarchy with PC40, 1% | 144/144, 15.26 s | 128/128, 19.96 s | 0/167, 13.48 s |

Each column had 180 planted pairs, of which 174, 174 and 168 respectively
passed the cell rule. All reported pairs were planted and had the intended
sign. On the lineage panels PC40 at 10% recovered 8/52, 22/55 and 52/60.
For seed 712 a single representative ranked 196th among 780 group pairs.
Only 78 survived, losing all 36 hits in that block. Fewer downstream effect
fits explain part of the shorter runtime. Median search time alone was
12.61 s without screening versus 12.09 s at 10% on the lineage panels.
Keep PC40 optional. Bounded search met the recovery target on each panel.

## Binary call benchmark

Run `python benchmarks/binary_calls.py --out ../binary_calls.json` with the
development checkout installed. Each seed generates 32 loci in 192 samples
on a star tree. Four disjoint pairs share a binary signal with 27 flips per
state, two positive and two negative. The remaining loci are independent.
The second panel marks four randomly chosen zeros per locus unresolved,
keeping assigned detections identical. This deliberately creates many
distinct masks. It does not simulate how often real placements fail.

One worker runs both production policies in alternating order across seeds.
The uncertain panel also runs exhaustive binary discovery with dense effects.
Tool 2 elapsed time includes startup and I/O and excludes data generation.
Compare eligible pairs, failures, fitted signs and hit identities alongside
timings. With seeds 712–714 all 496 pairs were eligible in every production
run. Each recovered exactly the four planted signs. Binary effects matched
the reference exports, while switching from masked to binary changed beta
by up to 0.161. Median elapsed seconds were 6.25 masked and 2.83 binary
on uncertain panels (496 versus 31 null fits), and 2.35 and 2.25 on complete
controls (31 fits each). The complete controls had no consistent timing gain.
These local measurements cannot predict cohort runtime or calibration under
population structure. The number of candidate pairs remains quadratic.

## Tool 2 decision and effect checks

Run from an installed development checkout. Choose a new JSON report path.

```bash
python benchmarks/calculation_validation.py --out validation.json --pairs 96
python benchmarks/check_effects.py results_bounded --size 100 --seed 4703
```

The first command uses synthetic data only. It varies the four-cell gate
(0, 1, 5, 20) on the same simulated pairs with the same prespecified family,
including null and nonzero effects. It compares both response orientations
and records failures separately. These sensitivity checks isolate the cell
rule and do not apply a frequency filter. The rejection rate over generated
pairs includes losses to eligibility and fit failure. Small samples cannot
validate rare tail probabilities. Separately, three nested panels compare
reference and production exports, distance classifications, fitted statuses,
signed peak IDs in a four-bin-per-axis view, and all exported approximations.
The comparison includes per-stage wall time, worker time, the ratio of
reference to production elapsed time, and the frequency of wide batches
containing individually similar patterns. Timings include worker startup and
file I/O. The slopes are descriptive for those
panel sizes and do not establish asymptotic complexity.

The second command reads a completed neighbour result and its checkpoints.
It uniformly samples distinct exported NEIGHBOUR pattern pairs without
replacement and refits them with dense PQL. It reports failures, signs,
absolute-error quantiles and counts above the internal tolerance separately.
It also groups successful comparisons by the number of changed sample calls.
No fitted output is changed. A full PQL fit is a computational reference,
not a known true effect.

## Locus validation

With the development checkout installed using `.[loci,tree]`, run
`python benchmarks/locus_validation.py --samples 600 --pairs 24 --seed 811`.
The script compares warm dense and tree PQL effects for prespecified synthetic
pairs with shared ancestry and alternating missingness. It reports fit failures,
fallbacks, sign disagreements and coefficient differences. The score decisions
use the prespecified pairs as their family. A separate set of 512 pairs checks
batched circular gaps, coverage and all three distance classes against a scalar
scan. Its timings exclude placement and file I/O. Neither comparison measures
end-to-end speed against the graph workflow or establishes power.

Run `python -m unittest discover -s tests -p test_loci.py` for synthetic
geometry and masked-model tests. Run the `test*workflow.py` tests for
reconstruction, full-pipeline and resume cases. See the
[workflow guide](../docs/three_tools.md) for assumptions and output definitions.

| Priority | Purpose | Programs |
|---|---|---|
| Essential | Dense versus tree nulls: convergence, score agreement, runtime and cache size | tree_null_benchmark.py |
| Historical | MI versus tree-PC recovery and PC retention | Archived at commit eafaec0 |
| Essential | Exact versus adaptive decisions and hierarchical/PC screening recovery | discovery_benchmark.py, plot_discovery_benchmark.py |
| Supplementary figure | Wall time and result agreement for decision reuse and two-sided bounds | production_replay_benchmark.py |
| Useful | Full beta refitting versus warm fitting and score approximation | beta_benchmark.py |
| Conditional | Consolidated KOVAR/pyseer/AMR checks supporting biological claims | amr_checks.py, run_amr_checks.sh |
| Conditional | S. aureus target-unitig allele audit, censor-aware MIC prediction and random partners | saureus_mic.py, run_saureus_mic.sh |
| Temporary | Trace unresolved tree-null cases | investigate_tree_null.py |

[Tree validation and investigation](../docs/tree_null_benchmark.md),
[beta comparison](beta_benchmark.md), [AMR checks](../docs/amr_checks.md).
[S. aureus MIC workflow](../docs/saureus_mic.md) uses the completed functional map;
it does not rerun discovery or reuse a binary KOVAR beta as a MIC coefficient.
The superseded alternative-eigensolver benchmark was retired; historical source
remains available in Git. Preserve any result used by the manuscript externally.

Install the optional research distribution for functional maps, paper figures and progress inspection with `python -m pip install -e . -e './kovar_research[network]'`. This supplies
`ko-variation-functional-map`, `ko-variation-paper-plots`, `ko-variation-progress`.

PC screening and representative hierarchy are approximate candidate searches.
Their missed-hit rates require measurement; an adaptive score interval certifies
only the queried pair, conditional on its fitted null. The Bonferroni family stays
fixed across benchmark arms. The historical PC benchmark may require an isolated
v0.8.3 reference installation. Production significance comparisons use the current
package. Never reuse a reference generated under different numerical settings as
if it were a matched comparison.

## Search optimization supplementary figure

Use a saved tree-backed discovery run whose PC candidate selection and null
prefit are complete. This replay uses the same candidate interval in four modes:
the v0.9.5 scoring and traversal baseline, decision reuse alone, two-sided
bounds alone, and both changes together.

```bash
python benchmarks/production_replay_benchmark.py \
  --run /path/to/discovery/results --out /path/to/search-optimization \
  --start 400000000 --pairs 1000000 --threads 36 --memory-gb 40 --batch-size 256 \
  --repeats 4 --plot
```

Four repeats rotate the mode order once each. Timing includes worker startup,
traversal, scoring and synchronous SQLite writes. Seed copying and concordance
checks are outside the timer. Saved nulls, candidates and hierarchy are read
from the source checkpoint. All decisions go into a separate scratch SQLite
database. A discrepancy in pair decisions, task states or significant exact
P-values returns a nonzero status.

The output includes `summary.json` with per-repeat timings, decision checks,
tree contrasts and avoided lookups. With `--plot`, the same script renders
`search_optimization.svg` and `search_optimization.png` with individual repeats
and medians. On a server without Matplotlib, omit `--plot`, then run the script
with `--plot-summary /path/to/copied/summary.json` to render locally. Resumed arms
are excluded from figure timings.

Earlier tree-score and checkpoint prototypes are available in Git history.
