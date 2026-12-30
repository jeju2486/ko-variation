# KOVAR 0.9.7 legacy unitig workflow

For [DBG cleaner runs](conditional.md), use Tool 1 for calculation and
Tool 2 for visualisation. This page retains the original three-tool numbering
for the older unitig inputs.

The three commands exchange files through a versioned dataset (`kovar-loci-1`).
They can run on separate machines. Reconstruction is experimental. Check the
assignment diagnostics before starting a large search. The graph-based
`discover` command still has its own inputs and run directories.

See [bounded search, neighbour estimates and indexed views](accelerated_loci.md)
for the accelerated workflow, new output fields and validation limits. Existing
completed datasets remain readable. Unmodified v0.9.7 checkpoints from
eafaec0 can resume in the same environment. New runs record a compatibility
revision per stage. Input or statistical setting changes still invalidate a
resume. Source hashes remain in the identity for provenance. Tools 1 and 2
accept patch releases within a dependency's major and minor version for new
identities. Direct discovery retains its own stricter checks.
The placement-only recovery below supports one specific earlier reconstruction version.

## Install

Use Python 3.10 or newer in a separate environment. Install from the development
checkout. Reinstall after updating to register the three console commands.

```bash
python -m pip install -e '.[loci,tree]'
kovar-reconstruct --help
kovar-calculate --help
kovar-visualise --help
```

The `tree` extra is optional for dense calculation. The `loci` extra supplies the
exact sequence matcher. Panaroo runs upstream. These commands never run Panaroo,
Bakta, a graph cleaner or an alignment job.

## 1. Reconstruct once

```bash
kovar-reconstruct \
  --fasta prepared_inputs/cohort.sample_ids.fasta \
  --unitigs graph.unitigs \
  --panaroo panaroo_results \
  --assemblies assemblies \
  --out reconstructed --threads 2

python -m json.tool reconstructed/reconstruction_summary.json
```

Start in a fresh directory. Redirected `.log` files and desktop metadata are ignored. To continue an interrupted run, repeat the command
with `--resume`. Matching completed samples are reused and cohort-wide assignment
is rebuilt. Keep all files together. To verify the products of a completed
reconstruction without the original files, use
`kovar-reconstruct --out DATASET --resume`. Including the original inputs
also verifies them. An unfinished run always needs the original inputs.
A new calculation binds to the dataset manifest excluding the reconstruction
summary checksum. Changes to the locus map or sample order still fail.

### Resume after reviewing conflicting placements

An exact hit for a FASTA absence stops ordinary reconstruction. Check sample
order, unitig columns and assembly versions before accepting any discrepancies.
For a reviewed run with all per-sample checkpoints, repeat the original Tool 1
command with `--resume --reviewed-conflicts kovar_placement_check.tsv`.
Keep the same input paths, output directory, environment and absence policy.

The tab-separated audit must include one row per sample with columns
`sample`, `hit_but_A` (distinct count) and `example_unitig_ids_0based`
(all conflicting zero-based IDs separated by commas, or `-` for none).
Additional columns and lines starting with `#` are ignored. A truncated list
of examples cannot authorise masking. Every list must exactly match the
conflicts recomputed from the original calls and saved placements.

This mode never searches assemblies. It still reads inputs to verify their
digests and checks the cached placement arrays. A missing checkpoint stops
the run. In addition to the current code it recognises the Tool 1 fingerprint
from 0.9.6 commit `d47c1f3`. Other identity checks remain in force.
Repeat the same recovery command if interrupted. After successful publication
the normal cleanup releases the temporary placement files.

Each reviewed sample–unitig combination becomes NA across all its loci.
Its hits remain unresolved in the occurrence table and contribute neither
prototype support nor measured distances. Original calls stay unchanged.
The summary counts conflicting combinations, distinct samples and unitigs.

### Required inputs

- The original sample-labelled A/C FASTA must keep its original columns.
  A means absence and C means presence. The first token of each header is the
  unique sample ID. FASTA, unitig catalogue and assembly files may be gzipped.
- The unitig catalogue contains consecutive zero-based IDs and ACGT sequences,
  separated by whitespace. Each original column corresponds to one ID. Supply
  each sequence only once across both orientations.
- The Panaroo directory must contain `gene_presence_absence.csv` and
  `gene_data.csv` from the same analysis. The former supplies sample-specific
  gene family membership. The latter supplies annotation IDs and coding DNA.
  Supply `gff_file`, `dna_sequence` and at least one of `annotation_id` or
  `clustering_id`. Sample names must match exactly. Other Panaroo
  samples do not contribute to the reconstruction. Either core or pan alignment
  mode works. The command derives neighbourhoods from physically placed family
  members. It does not read alignment columns or assume every path through the
  population graph occurs in each sample.
- The assembly directory is searched recursively for one `.fa`, `.fna` or
  `.fasta` per sample, with optional `.gz`. Use exact sample IDs as filename
  stems. Multiple contigs per FASTA are supported. By default assemblies are
  drafts and contigs are linear. Duplicate or unmatched filenames require an
  explicit mapping.

To provide a mapping, pass a TSV instead of a directory to `--assemblies`.
A cohort subset can use a larger manifest. Every requested sample must occur
once. A blank `complete` field means draft. The values `0/1`, `false/true`
and `no/yes` are accepted.
Paths are absolute or relative to the TSV. A dash explicitly leaves an isolate
unchecked. Optional columns `complete` (0 by default) and `circular` (comma-separated
contig IDs) specify independent properties.

```tsv
sample	assembly	complete	circular
s1	assemblies/s1.fna	1	chromosome
s2	assemblies/s2.fna.gz	0
s3	-	0
```

### Interpretation of a locus

1. Map each Panaroo coding sequence on both strands within its sample. A
   single-copy family with exactly one exact CDS placement can anchor other
   occurrences. This avoids relying on identical contig names after annotation.
   A missing anchor is not evidence of gene absence.
2. Find exact unitig occurrences on both strands, including overlaps and
   declared circular origins. Use the family at the midpoint where unambiguous,
   plus up to eight neighbouring families in each direction. The initial
   comparison uses the nearest three. Orient
   the neighbourhood to the unitig. Preserve both coding and intergenic hits.
   Matches must agree with the original calls except for explicitly reviewed conflicts.
3. For each sequence, compare neighbourhoods across all isolates, including
   when no isolate has two copies. Start with two-sided contexts, ordered by
   observed support and then family names. Compatible contexts can share a
   locus when the nearest gene on each comparable arm appears in the other
   arm's window. This allows a local insertion. Every member of a proposed
   group must agree. If immediate neighbours tie but both outer flanks are
   disjoint, retain separate candidates. Consult extended context to resolve
   ties. A unique one-sided match can assign a copy. In the absence of
   two-sided examples, opposite fragments alone cannot establish correspondence.
4. With just one supported locus and no contradictory evidence, an unanchored
   positive may be assigned by consensus. Multiple plausible slots or multiple
   claims to one slot remain ambiguous. If an entire sequence has no usable
   context, preserve it in the catalogue with unresolved positive calls.
5. An original A supplies zeros for all corresponding slots unless masked by review. For an original C,
   a resolved slot receives 1. Unused slots receive 0 only for an explicitly
   complete assembly with at least one hit and every hit assigned uniquely.
   Other uncertain calls receive NA. An optional
   `--local-absence` mode can recover draft intergenic zeros between verified
   flanks when all observed copies have two-sided support elsewhere.

These are proposed heuristics. Eight flanking genes is a working limit.
Incorrect gene clusters, repeated sequence, divergent flanks, annotation gaps,
rare arrangements and fragmented assemblies can all cause assignment errors.
A consensus call is an inference. It can influence a test but cannot supply
a measured physical gap. Numeric IDs are local to this dataset.

### Files to review

| File | Contents |
|---|---|
| `reconstruction_summary.json` | Before/after variable pattern counts and possible pairs, missingness, split sequences, evidence counts, file sizes and elapsed time |
| `presence_absence.tsv.gz` | Reconstructed locus rows and sample columns with 1, 0 or NA |
| `unitigs.tsv.gz`, `loci.tsv.gz` | Original sequences, slot identifiers and representative family neighbourhoods |
| `samples.tsv.gz`, `missingness.tsv.gz` | Sample order, contig policies, anchor and hit counts, missing calls |
| `contexts.tsv.gz`, `contigs.tsv.gz` | Observed neighbourhoods and sample-specific contigs |
| `genomic_order.tsv.gz` | Display ranks from population-supported gene adjacencies |
| `original.npy` | Original packed presence in sample-by-unitig order |
| `placement_conflicts.tsv.gz` | One row per masked sample and original zero-based unitig ID |
| `presence.bin`, `missing.bin` | Row-major packed bits, one byte-aligned row per locus, most significant bit first |
| `occurrences.bin` | Individual hits, including unresolved copies, linked to sample and context IDs |
| `manifest.json` | Schema, sample order, record layout, evidence codes and product digests |

Compare `original_unfiltered` and `reconstructed_unfiltered`. Both count distinct
variable patterns before statistical filters. The latter distinguishes different
missingness masks. Review the change in `pairs_with_missing_calls` and the number
of unanchored sequences. Low missingness alone cannot demonstrate accurate
assignment. Check sensitivity to fragmentation, conflicting copies and cohort
composition before interpreting real results.

To inspect a small portion of the occurrence catalogue without loading it all:

```python
from pathlib import Path
from ko_variation.dataset import file_rows

for block in file_rows(Path("reconstructed/occurrences.bin")):
    print(block[:10])
    break
```

Starts are zero-based, intervals half-open. Use the length of the original
sequence to recover the end. Contig IDs start at one. Locus −1 means unresolved.
Evidence codes 0, 1, 2 and 3 denote unresolved, two-sided, partial context and
consensus respectively. An inferred positive without a physical hit has no
occurrence row.

## 2. Calculate

```bash
kovar-calculate \
  --input reconstructed --tree rooted.nwk \
  --distal-bp 10000 --threads 4 --out results
```

Tool 2 verifies checksums for the inputs its selected path reads. With the
placement index it can skip the large occurrence catalogue. The full dataset
is still checked by reconstruction on resume. Tool 3 can display a matrix
without the optional locus annotation table.

Use a rooted Newick tree with branch lengths for every sample. The statistical
engine requires at least four samples. New calculations use the assigned
presence bits from Tool 1. A one means a detection assigned to this locus,
including a Tool 1 consensus assignment. A zero means no assigned detection.
Unresolved observations and reviewed conflicts therefore contribute zeros.
Inspect the original calls, occurrence catalogue, conflict table and
`missing.bin` for uncertainty. A zero cannot establish biological absence.
Distance coverage, including `missing_call_samples`, still uses that evidence.

Start a fresh Tool 2 directory for binary calculations. To continue a
revision 1 calculation, add `--masked-calls --resume` to its original command.
Keep the original environment for older unversioned checkpoints.
`calculation_summary.json` records the call policy. Tool 1 needs no rerun.

Default MAF is 0.05 across all samples in binary mode. Loci with identical
calls share a statistical pattern but retain separate coordinates and IDs.
The number of retained patterns and hence the numerical cutoff may change.
Each of the four joint cells needs at least 20 observations by default.
The Bonferroni family covers all unordered pairs of retained distinct patterns,
including unqueried or ineligible pairs. Alpha defaults to 0.05.

Default search is exhaustive. [`--search bounded`](accelerated_loci.md#bounded-search)
uses a reusable hierarchy with eligibility and score bounds for both complete
and incomplete patterns. [`--search hierarchy`](#optional-pc40-screening)
screens complete patterns heuristically and can miss associations.
Only legacy `--masked-calls` produces incomplete patterns. It uses callable
samples for MAF and checks incomplete pairs exhaustively under hierarchy.
For incomplete pairs the covariance is restricted and renormalised
to jointly callable samples.
Missingness linked to genotype or lineage may bias results. Both backends
default to dense. `--null-backend tree` and `--effect-backend tree` enable the
existing accelerated alternatives. Failed tree effect fits retry dense fitting.

- `patterns.tsv.gz` maps reconstructed IDs to statistical patterns.
- `distance_evidence.tsv.gz` holds significant expanded pairs, exact or bounded
  P-values and minimum measured gaps independent of the cutoff.
- `associations.tsv.gz` adds the current classification and fit status to
  every significant locus pair. Filter `distance_status` to `DISTAL` and check
  `beta_status` for successful fits. A failed fit leaves an empty coefficient.
- `effect_sizes.tsv.gz` contains cached pattern fits across cutoffs. For the
  current cutoff use the association table. Bounded search reports all failed
  scores in `score_failures.tsv.gz`. Other modes report failed incomplete
  comparisons in `incomplete_failures.tsv.gz`.
- `calculation_summary.json` records [timing and reuse diagnostics](accelerated_loci.md#reading-the-profile),
  counts and provenance.

A gap counts uncovered bases between intervals on the same contig. Touching and
overlapping intervals have zero gap. Circles use the shorter gap. One measured
gap at or below the cutoff makes the pair `LOCAL`. A nonempty set of measured
gaps all above the cutoff makes it `DISTAL`. Without a measurement it remains
`UNRESOLVED`. Keep `measured`, `unknown` and `unchecked` with the result. These
partition possible co-presences. `inferred_samples` counts samples where either
endpoint has a positive call without a directly assigned placement, even when
the other endpoint is absent. Unobserved placements can conceal proximity.

To change only the cutoff, repeat the command with the new value and `--resume`.
This updates exports in place and reuses complete distance evidence, tests and
previous fits with the dense and tree backends. Neighbour estimates are cached
separately by cutoff. Distance export [resumes from verified gzip members](accelerated_loci.md#distance-restart). Other statistical
settings or a new tree require a new calculation output. The reconstruction is
reusable in either case. Do not use legacy checkpoints here.

### Optional PC40 screening

To measure how much screening saves, run these commands in separate directories
on the same small dataset. Use exhaustive search as the recovery reference.

```bash
kovar-calculate --input reconstructed --tree rooted.nwk --out exhaustive --search exhaustive
kovar-calculate --input reconstructed --tree rooted.nwk --out hierarchy \
    --search hierarchy --coarse-screen none
kovar-calculate --input reconstructed --tree rooted.nwk --out pc40 \
    --search hierarchy --coarse-screen pc --coarse-retain 0.10
```

The last command spells out the existing hierarchy defaults. PC40 adjusts
top-level representatives for up to 40 tree PCs and ranks between-group
pairs by absolute residual correlation. The fraction applies to scorable
group pairs. Undefined correlations and within-group searches are retained.
Both hierarchy commands use multilevel representative gates and individual
final tests. Either can miss significant member pairs. All commands use the
same Bonferroni denominator for a given set of retained patterns.

In a [synthetic stress test](../benchmarks/README.md#pc40-and-multilevel-discovery)
where signals followed the tree, retaining 10% lost 44 of 52 exhaustive
hits on one panel. The unscreened hierarchy recovered all 52 on that panel.
For full coverage use exhaustive or bounded search.

The screen operates after null model prefitting. Check both end-to-end time
and recovery against exhaustive results before choosing a retention fraction.
The [screening details](discovery.md#coarse-pc-screening-and-reuse) describe
temporary disk use. New hierarchy summaries report `coarse_screen` (null when
disabled), `hierarchy_metrics` and `complete_unqueried`. Screening time is
included in search time on a fresh run. Resuming saved distance evidence
preserves the original screen summary when available.

Changing the screen or fraction requires a new output directory. An existing
hierarchy calculation can resume with the implicit defaults or their explicit
equivalents. `--mode production` continues to use bounded search and neighbour
effects. Use individual search and backend options to customise a run.

## 3. Visualise

```bash
kovar-visualise --input reconstructed --results results --out figures
kovar-visualise --input reconstructed --results results --out detail \
    --region 0:100,200:300
```

Open `matrix.html` locally. The two default panels show the largest positive
and most negative β per bin on one absolute scale. Grey means no estimate of
that sign. Zero contributes to neither sign. Drag to zoom both panels, or
choose the combined mean, largest absolute effect or counts. Opposing signs
can cancel in the mean. The PNG saves the displayed panels together.
`bins.tsv.gz` retains the combined fields and adds both signed peaks, locus
IDs and family labels. Coverage fields describe the largest absolute effect.

Click a bin to filter the family and unitig tables. Mirrored cells count once
per locus pair in the tables. Families group unordered pairs by annotation,
keeping unnamed loci separate. Distinct pattern pairs use the calculation's
`patterns.tsv.gz` identifiers. Complementary patterns have opposite calls across all samples in binary
mode. Legacy results require identical missing masks and opposite observed calls. Labels refer to partners in the
rendered dataset. Neither a family label nor a complementary pattern alone
identifies alleles. Expand a sequence in the unitig table to inspect it.

By default the offline HTML embeds details, including available unitig
sequences, for annotated views of up to 50,000 fitted pairs. Use
`--detail-limit 0` to omit these records before sharing. Larger views omit
the tables entirely to avoid partial totals. Zoom only enlarges existing
bins. For finer resolution or to enable tables, rerun Tool 3 with the
displayed zero-based, end-exclusive `--region` and a fresh output directory.
Each axis has at most 768 bins. No recalculation of associations is needed.

Family order greedily joins path ends by decreasing observed adjacency support.
Within a family rank, loci follow catalogue order. This display is a population
summary. It cannot establish physical proximity. The coefficient describes
adjusted covariation. It cannot identify causal pairs or establish epistasis.

## Scaling and validation limits

The matcher and per-worker CDS indices require RAM. Start with a small thread
count and inspect memory and temporary disk usage. The uncompressed occurrence
record is 30 bytes per hit. During preparation allow for both per-sample
checkpoints and the merged catalogue. Tool 1 now saves coordinate arrays
using 12 bytes per locus per sample plus a packed placement mask. For old
datasets Tool 2 still builds temporary coordinate arrays. `--memory-gb`
budgets only complete-pattern search with the original discovery engine.
For P patterns, S samples and H significant locus pairs, search can still visit
O(P²) pairs and gap calculation takes O(SH). No cohort-scale speedup or power
claim follows from the synthetic tests.

Run `python -m unittest discover -s tests -p 'test*workflow.py'` for the three-tool
synthetic tests. See [the statistical model](model.md) and the
[solver benchmark](../benchmarks/README.md#locus-validation).
