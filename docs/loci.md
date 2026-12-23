# Position-aware discovery

`ko-variation loci` is an experimental development command. It rebuilds a
locus-by-sample matrix, tests for phylogeny-adjusted covariation, checks physical
separation using assemblies and estimates signed effects. The existing
`discover` command and its checkpoints remain separate.

## Run

Install the optional dependencies from the development checkout. The `tree`
extra is needed only when selecting a tree backend.

```bash
python -m pip install -e ".[loci,tree]"
ko-variation loci --fasta calls.fa --tree rooted.nwk --unitigs graph.unitigs \
  --assemblies samples.tsv --out results-loci --threads 4 --prepare-only
```

Review the calls, missingness and number of patterns first. Repeat the same
command with `--resume` in place of `--prepare-only` to run inference. Include
any non-default scientific options in both commands. A single run can omit
both flags. Use a fresh output directory for each configuration.

- `calls.fa` contains one record per sample. A means absent and C means
  present. The first token after `>` must match the manifest and a tip in the
  rooted Newick tree with branch lengths. At least four samples are required.
- `graph.unitigs` has one whitespace-separated ID and ACGT sequence per line.
  IDs start at zero, increment by one and identify original FASTA columns.
  A sequence and its reverse complement share an ID. Duplicate entries are rejected.
- `samples.tsv` contains one row per sample. Assembly FASTA paths are absolute
  or relative to the TSV. Gzip is supported for FASTA. Use a literal dash for
  an unchecked sample. The optional `complete` column defaults to 0 and controls
  whether missing copies can be called absent. The optional `circular` column
  lists comma-separated contig IDs. Other contigs are treated as linear.

```tsv
sample	assembly	complete	circular
s1	assemblies/s1.fa	1	c1,c2
s2	assemblies/s2.fa.gz	0
s3	-	0
s4	assemblies/s4.fa	1	c1
```

## How a call is assigned

Both strands are searched for exact matches, including overlaps and matches
across declared circular origins. A match contradicting an A call stops the
run. An A call otherwise supplies absence for all copies. If a unitig never
has more than one observed occurrence per assembly, its original call stands.
A C without a placement then has unknown or unchecked coordinates.

For repeated sequences the first sample in FASTA order with the largest
observed copy count supplies the template. Each occurrence defines a slot.
Starting at each end of the sequence, the matcher extends orientation-adjusted
context until each side uniquely identifies the same slot. It stops at uncertain
bases, contig ends or `--flank-bp` bases on each side (default 128). A truncated
rival cannot be eliminated by assuming its unknown bases differ. Palindromes
are checked in both orientations. Conflicting or insufficient evidence and
multiple claims for the same slot leave the affected calls missing.

A resolved copy is 1. For an original C, remaining slots are 0 only if the
assembly was declared complete, at least one occurrence was found and every
occurrence was uniquely assigned. Otherwise they are NA.

**Interpretation limits.** Template choice and the context limit can change
assignments. Divergent flanks, assembly errors and unrepresented arrangements
can cause missed or incorrect assignments. Copies that never appear together
can remain conflated. Context agreement alone cannot establish homology.
Check the original absence convention and the completeness declarations before
interpreting the results. Missingness related to lineage or genotype can bias
a complete-case analysis.

## Inference and distance

1. Retain variable loci with minor frequency at least `--min-maf` (0.05)
   among callable observations. Collapse identical calls only when their
   missingness masks also match. With P retained patterns, the Bonferroni
   denominator is P(P−1)/2. An explicit `--bonferroni-tests` may increase it.
   Tests within an identical pattern are omitted.
2. Use the lower pattern ID as predictor. The score test uses `--alpha` (0.05)
   divided by the full denominator, with `--min-cell-count` (20) in each of the
   four joint cells. Complete patterns use KOVAR's discovery engine. Missing
   calls trigger pairwise complete-case testing, with at least four observations,
   a renormalised covariance and a null specific to the response and sample mask.
   The default search is exhaustive. `--search hierarchy` enables heuristic
   pruning only for complete patterns and can miss significant pairs.
3. Expand significant patterns to individual locus pairs. Compute the minimum
   number of uncovered bases between intervals on the same contig in a sample.
   Overlaps and touching ends give zero. Circles use the shorter gap. Different
   contigs provide no measurable gap. No graph traversal or consensus alignment
   coordinate is needed.
4. Fit the full logistic mixed model for each qualifying pattern pair using
   the same callable samples. Share that coefficient across identical pattern
   pairs while retaining each locus pair's own distance decision. `beta` is
   the signed predictor coefficient on the log-odds scale. Its magnitude has
   no role in the significance decision. A failed fit leaves a blank and a
   status. Associations can be indirect and do not establish causal interaction,
   co-selection or biological epistasis.

| Distance status | Evidence | Attempt β |
|---|---|---|
| `LOCAL` | At least one measured gap at or below `--distal-bp` (default 10,000) | No |
| `DISTAL` | At least one measured gap, all above the cutoff, and all possible co-presences measured | Yes |
| `PROVISIONALLY_DISTAL` | All measured gaps above the cutoff, at least one measured, some placements unknown or unchecked | Yes |
| `UNRESOLVED` | No measurable gap | No |

One close observation overrides every distant one. Where neither call is 0,
`measured`, `unknown` and `unchecked` partition possible co-presences. Unknown
includes uncertain calls, unplaced positives and different contigs. Unchecked
covers samples deliberately skipped in the manifest. `co_present` counts 1/1
calls. `missing_call_samples` counts any NA across all samples and can overlap
the other counts. **An exceptional close arrangement can be missed in an
unchecked or unresolved sample.** Report provisional results separately.

## Outputs and resumption

- `loci.tsv.gz`, `calls.tsv.gz`, `patterns.tsv.gz` and `contigs.tsv.gz` preserve
  original sequence IDs, template samples, copy numbers, calls, pattern IDs,
  call counts and contig metadata. Locus and pattern IDs start at zero. Copy
  numbers start at one. A blank pattern means the locus was filtered.
- `.loci_work/{calls,contig,start,reverse}.npy` are locus-by-sample arrays
  in FASTA order. Calls use −1 for NA. A positive contig ID links to the
  contig table. Ignore position and strand for −1 (unknown) or −2 (unchecked).
  Starts are zero-based and intervals are half-open.
- `associations.tsv.gz` includes every significant locus pair for audit,
  including excluded and unresolved pairs. Use `distance_status` to select
  results and `beta_status` to check fit success. `p_exact` can be empty when
  `p_lower` and `p_upper` suffice to decide significance. Failed tests on
  incomplete pairs appear in `incomplete_failures.tsv.gz`.
- `matrix.html` separates distal and provisional effects. Both axes follow
  `--display-sample` (first sample by default), then unplaced loci in ID order.
  `matrix_order.tsv.gz` maps ranks to loci. Each pixel shows the mean signed
  effect in a bin, up to 1,200 bins per axis. Opposite signs can cancel.
  Display order cannot establish proximity.
- `loci_summary.json` records counts, prepared file sizes in aggregate, fit
  methods and stage times for the current invocation. `loci_identity.json`
  and `.loci_work` support resumption. Keep both. Input, code and scientific
  setting changes require a new run. Runtime settings and the display sample
  can change. Resume verifies completed preparation, reuses saved tests and
  fits, and regenerates distances and exports. Interrupted preparation restarts.

## Cost and validation

With S samples, L loci and H expanded significant pairs, placement matrices
take O(SL) space and gap calculations take O(SH) time in bounded batches.
The exhaustive search still visits O(P²) pairs and writing H rows costs at
least O(H). Many different missingness masks can make refitting expensive.
The sequence matcher, staging files, sample covariance, worker caches and
results require extra resources. `--memory-gb` budgets the complete-pattern
search only. Plan disk space for both staged and transposed placements.

Dense fitting is the default. `--null-backend tree` and `--effect-backend tree`
can be selected independently. The experimental effect solver uses tree
contrasts for the two-column PQL fit and retries unsuccessful fits with the
dense solver. Check `beta_method` for fallback. See the
[synthetic comparison](../benchmarks/README.md#locus-validation).
Verify recovery, missingness, power, null calibration and time and storage
on matched inputs before drawing conclusions about a new collection.
