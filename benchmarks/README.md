# Manuscript reproducibility and development

For the paper's matched S. aureus evidence benchmark and transferable complex
prediction inputs, see [S. aureus biological validation](saureus_validation.md).

These tools are optional and are not imported by a normal KOVAR run. Keep outputs
outside the checkout, retaining identities, sample selections, checkpoints,
comparison tables and figure source data. Numerical and candidate universes must
match before comparing recovery percentages.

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
