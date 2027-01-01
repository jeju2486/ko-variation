# KOVAR 0.9.7

KOVAR identifies associations between binary pangenome features after adjustment
for a phylogeny-derived sample covariance. Covariation alone cannot establish
causality or biological epistasis.

## DBG cleaner workflow

For new [conditional analyses](docs/conditional.md), use a DBG cleaner run
and a matching rooted tree. With DBG cleaner 0.4 or 0.5, KOVAR tests locus
carriage and filtered allele profiles. Retained SNP calls define the
profiles. Individual SNPs are excluded from the default association tests.
It requires no KOVAR reconstruction, unitig catalogue, Cuttlefish,
`gfa1_parser`. The standard installation includes Numba for tree nulls.
Install DBG cleaner separately to build the graph. Existing marker-enabled
graphs remain supported.

| Current workflow | Command | Output |
|---|---|---|
| Tool 1 · Calculation | `kovar-calculate` | Conditional association results and checkpoints |
| Tool 2 · Visualisation | `kovar-visualise` | Interactive map and paper figure |

```sh
python -m pip install -e .
kovar-calculate --features profiles --input cleaner-run --tree rooted.nwk --out results --mode production
kovar-visualise --input cleaner-run --results results --out view
```

Use either the run directory or its `graph/` child. Open `view/matrix.html`
for the interactive reference map and `view/paper.svg` for the three-panel
figure comparing carriage pairs, mixed pairs and profile pairs.
`view/paper_caption.txt` reports the cutoffs and placement counts. Tool 2 reads the
DBG cleaner 0.5 chromosome projection in `overview.html` when present.
Otherwise it selects a graph sample. Override with `--reference SAMPLE_ID`
or require a projected HTML file with `--reference-preview PATH`.
To [refresh only the figures](docs/conditional.md#offline-matrix) from
completed Option C results, run just the last command with `--refresh`.
The [compact runner](examples/run_kovar.sh) selects a completed unitig-free
run with an analysis directory. **It starts fresh by default.** Add
`--re-run` to reuse compatible results or resume an interrupted calculation.
For example, after stopping the previous job, use
`THREADS=32 bash examples/run_kovar.sh mydataset --re-run` with the same
inputs and settings. Tool 1 now uses worker processes. It keeps all
committed responses from the threaded calculation.

For a completed DBG cleaner **PPanGGOLiN** collection, run
`THREADS=32 bash examples/run_kovar.sh saureus --ppanggolin` from the dataset
root with the appropriate path to the script. Keep `--ppanggolin` when
resuming or viewing the run. KOVAR excludes unknown regional carriage
calls and stores results separately from Panaroo. See the
[input contract](docs/conditional.md#ppanggolin-collections).
Use `--progress` to [read committed Tool 1 counters](docs/conditional.md#reading-progress)
during a run. Use `--view-only` to update the figures without running Tool 1.
Set `DBG_PREVIEW` to supply a separate preview for the same graph or
`REFERENCE` to choose a sample.
The [default tree solver](docs/conditional.md#choosing-a-null-backend)
writes under `$OUT/tree/profiles/`. Start a new run for this feature set.
To resume or inspect the older SNP-inclusive calculation in its original
directory, set `FEATURES=profiles-with-snps` on the runner or use
`--features profiles-with-snps` with Tool 1. Keep `NULL_BACKEND=dense`
for previous dense runs, including progress checks, resumes and figure refreshes.
Older graph-only datasets retain the
full-allele workflow and checkpoint format.

## Legacy unitig workflow

The legacy [three-tool workflow](docs/three_tools.md) retains its original numbering and separates
Panaroo-based locus reconstruction, statistical analysis and offline display.
Install the development checkout with `python -m pip install -e '.[loci]'`.

| Command | Inputs | Main output |
|---|---|---|
| `kovar-reconstruct` | Unitigs, A/C FASTA, Panaroo directory, assemblies | Reusable locus calls and observed placements |
| `kovar-calculate` | Reconstructed dataset and tree | Distal associations, physical evidence and signed effects |
| `kovar-visualise` | Reconstructed dataset and calculation results | Interactive matrix and regional views |

Legacy calculation records [timing, Hamming distances and effect reuse](docs/accelerated_loci.md#reading-the-profile)
in `calculation_summary.json`. Keep the reconstructed dataset and use a new calculation
output directory when upgrading from 0.9.6.

For [optional PC40 screening](docs/three_tools.md#optional-pc40-screening),
use `kovar-calculate --search hierarchy`. Add `--coarse-screen none` to
measure the same hierarchy without PC screening. Both can miss associations.

For [bounded scoring, neighbour estimates and indexed views](docs/accelerated_loci.md),
use the three commands above. Each accepts `--version`. The former
`ko-variation loci` experiment was retired in 0.9.6. Historical runs can be
reproduced from commit `29c336b` in a separate checkout. Keep those result
directories separate from this workflow.

## Install

From this release checkout, using Python 3.10 or newer:

```bash
python -m pip install -e .
kovar-calculate --version
```

The base distribution installs the three commands above. The legacy workflow
can add the `loci` extra. To keep the older
command aliases and downstream reports, install the optional package from
the same checkout. Omit the extras for the basic research commands.

```bash
python -m pip install -e './kovar_research[network,phenotype]'
```

Downstream Python imports now use `kovar_research`. The core package still
includes direct discovery via `python -m ko_variation.discovery`.

The separate graph discovery command supports tiled pair search for the tree-null
backend. Use `--null-backend tree` with the default
PC-screened hierarchy to enable it. Dense fitting remains the default.

## Direct graph discovery

```bash
python -m ko_variation.discovery \
  --fasta graph.sample_ids.fasta --tree rooted_tree.nwk \
  --unitigs graph.unitigs --paths graph.paths \
  --unitig-distance /path/to/unitig_distance --kmer-length 61 \
  --out results --threads 4
```

The optional package also provides `ko-variation-discover` and `ko-variation discover`. The sample-labelled A/C FASTA must preserve original graph columns:
A=absence, C=presence. The tree needs branch lengths and matching sample IDs.
The external PAN-GWES graph-distance executable is supplied separately.

The [portable Bash runner](examples/run_discovery.sh) takes the same options
and automatically resumes an existing checkpoint. It uses the installed Python
environment, accepts `KOVAR_PYTHON=/path/to/python`, and has no scheduler or
account-specific paths. See [portable running instructions](docs/portable_runner.md).
That guide includes isolated-environment installation, input requirements, full
run/restart commands, logging, output descriptions and troubleshooting.

Defaults are MAF >=0.05, minimum final joint-cell count 20, 40 tree PCs and
10% coarse-pair retention. PC and representative screening are heuristics;
use `--coarse-screen none` or `--search exhaustive` for the corresponding
references. Bonferroni alpha is 0.05 across all unique-pattern pairs, including
pairs not selected by the heuristic screen. The exploration gate is separate.

Significance selects candidate edges; post-hoc beta describes their magnitude.
Significant pairs <=10 kb remain in the table with beta skipped. Distal pairs
are >10 kb by default. Exact P-values are optional when bounds certify the
significance decision. See [discovery](docs/discovery.md),
[model](docs/model.md) and [interpretation](docs/interpretation.md).

## Restart and resources

Repeat the same command with `--resume`. Input cohort and scientific settings
must match. `--threads` is the total CPU budget. Memory follows the allocation;
`--memory-gb` optionally caps it. `--tmp-dir` must persist across jobs.
Borrowed null directories must remain accessible until retained runs finish.

Changing only `--distal-bp` on resume reuses association decisions and graph
distances. Saved pairs are reclassified and only missing, newly eligible beta
fits are calculated. The updated exports replace the earlier distance-filtered
results; graph inputs and the numerical model must still match.

The same `--resume` command skips committed beta fits. Its beta-stage log and
`beta_progress.json` report cumulative saved/remaining pattern pairs, OK/non-OK
statuses and new fits in the current invocation. There is no separate beta
restart command. See [beta checkpoints](docs/discovery.md#beta-checkpoints).

The first discovery output must be empty. For a wrapper that prepares inputs
itself, use sibling directories `run/prepared_inputs` and `run/results`, and
pass only `run/results` to `--out`. [Full run/cache instructions](docs/discovery.md).

## Results

- `unitigs.tsv.gz`: original unitig IDs and their unique-pattern assignments.
- `associations.tsv.gz`: significant candidates, exact/bounded P-value fields,
  distance classification, beta and fitting status.
- `run_summary.json`: hypothesis family, decisions, resources and provenance.
- `.kovar_work`: durable preparation, null models and search/distance/beta state.

## Downstream commands

The development network explorer defaults to a community overview, with member
drill-down, focal gene neighbourhoods, an ordered adjacency matrix and the full
retained graph. [Redraw a saved HTML/layout without refitting](docs/network_views.md).

| Purpose | Command | Guide |
|---|---|---|
| Prepare/resolve annotations | `ko-variation-map-loci` | [annotation](docs/downstream.md) |
| Select/refit existing tables | `ko-variation-select`, `ko-variation-annotation` | [downstream](docs/downstream.md) |
| Draw covariation maps | `ko-variation-network` | [networks](docs/functional_map.md) |
| Build functional maps from discovery exports | `ko-variation-functional-map` | [standalone map workflow](docs/map_and_paper.md) |
| Draw publication overview/focal panels | `ko-variation-paper-plots` | [PNG/SVG paper figures](docs/map_and_paper.md#3-generate-publication-pngsvg-figures) |
| Functional annotation | `ko-variation-prepare-proteins` | [functional map](docs/functional_map.md) |
| Match AMR phenotypes/determinants | `ko-variation-amr-report` | [AMR report](docs/amr_report.md) |
| Quantitative MIC comparison | `ko-variation-phenotype` | [phenotype](docs/phenotype.md) |
| Optional distance/significance plot | [R script](examples/downstream/plot_ko_variation.R) | [downstream](docs/downstream.md) |

Historical result tables remain readable by the downstream helpers. The old
`--pairs` scanner, standalone D audit and fastBAPS wrapper were retired from
this package. Use the historical v0.8.3 tag in a separate environment for old
candidate-table scans; supply externally generated population labels to MIC
analysis. [Package structure](docs/architecture.md).

## Benchmarks

Benchmarks are optional source-checkout programs outside the installed package.
They do not run during discovery. [Benchmark index](benchmarks/README.md) covers
synthetic recovery, exact-versus-bounded significance, beta refits and
tree-null numerical validation. Existing raw benchmark tables/figures are retained separately from
software source. [Validation scope](docs/validation.md).

See [current project state](PROJECT_STATE.md) for branch responsibilities and
[tree-null settings](docs/tree_null.md) for accuracy, storage and restart rules.

The public release on `main` is `v0.9.4`. This development branch retains
supplementary benchmarks and diagnostics.
