# KOVAR: ranked summary of the whole chat

Updated for 0.9.7. Read this instead of replaying the conversation. This covers
the scientific, computational and operational discussions, not only the solver.
Historical results apply to their tested cohorts. Verify the current run identity
before reusing numbers or caches; proposals are distinguished from conclusions.

## P0 -- release, accepted calculation and immediate next step

- DBG cleaner PPanGGOLiN exports (ed19446) use regional carriage masks
  and default to `dbg_ppanggolin_output/<dataset>/`.
  Use `--ppanggolin` on every runner invocation for this workflow.
  Revisions 4 and 5 bind the map ID and mask digest to profile and
  SNP-inclusive runs respectively. Revisions 2 and 3 retain the original
  full carriage mask. Panel landmark and region coordinates are for
  display only. See `docs/conditional.md` for the directory layout.

- The profile viewer separates strict distal fits from significant score
  evidence. Partial and absent gap measurements remain unresolved.
  `--view-only` refreshes the map and `evidence.tsv.gz` from existing
  exports. `--audit-scores` compares sampled bounded tree responses
  with direct scoring and saved results. These additions leave calculation
  fingerprints, checkpoint revisions, profiles and thresholds unchanged.

- Conditional Tool 1 uses persistent processes with local caches and one
  numerical thread each. The parent retains placements, performs distal
  refits and commits responses by original ID. Keep checkpoint revisions
  and settings unchanged. Use `--re-run` after stopping the threaded job.
  A 613-isolate synthetic resume from `b74a20c` preserved existing rows
  and matched uninterrupted feature and association tables, including
  when completed indices had gaps. Server speedup remains unmeasured.

- Tree nulls skip dense cohort and subset matrices. Dense fallback and effect
  fits reuse bounded, mask-specific eigensystems. Numba is a base dependency.
  The runner checks the backend before refreshing figures. The synthetic
  `--benchmark-production` compares full Tool 1 runs through export.
  The 613-isolate planted panel used two dense builds for nine effects.
  Previous tree scores, signed effects and revision 2 resume matched on
  the synthetic panel. See benchmarks/README.md for timings and scope.

- `benchmarks.unresolved` compares masks with forced target or absent
  calls on a fixed family. Keep observed carriage separate from allele
  callability. Synthetic sensitivity is documented in benchmarks/README.md.
  Production sensitivity and any multinomial speedup remain unmeasured.

- Conditional bounded Tool 1 reuses covariance preparation within each worker by exact mask
  and null fits by mask and restricted response. Packed tiles check four
  cells. Progressive dense rejection preserves full candidate coverage.
  Profiles default to tree nulls and dense effects under `$OUT/<workflow>/`.
  Reference and legacy modes retain dense defaults. Set `NULL_BACKEND=dense`
  for existing dense runs, including progress, resume and view refresh.
  Both profile backends use separate checkpoints.
  Never combine nulls across sample sets. Inspect worker seconds and cache
  counts with `--progress`. The synthetic `--benchmark` compared 64 VV
  pairs at 613 isolates. Tree and dense decisions matched and the tree
  scan was 6.9x faster in that run. Carriage-adjusted regression was slower
  and remains research-only. Production parity and timing remain unmeasured.
- After DBG cleaner, Tool 1 calculates associations and Tool 2 visualises
  them. The legacy unitig workflow retains its historical numbering.
  The runner's read-only `--progress` reports committed conditional work
  including null fits per response. No matched 0.9.6 timing is available.
- Tool 2 displays carriage and allele profiles in three panels in
  `paper.svg` and three interactive filters. Only SNP-inclusive runs
  retain six filters and `paper_layers.svg`. Each panel shows the strongest fitted
  coefficient per cell and sign. `paper_caption.txt` reports placement,
  omissions and cutoffs. These are display choices only.
- Option C Tool 2 uses the DBG cleaner 0.5 chromosome projection from
  `overview.html` or `DBG_PREVIEW` for both Mb axes, the ring and paper SVG.
  Preserve exact, between-anchor and one-sided placements separately.
  Unplaced pairs remain accessible. A sample override (`REFERENCE`) or
  missing projection uses the sample map. The runner's `--view-only` mode
  updates completed views without Tool 1 or a tree. Statistical settings
  and checkpoint compatibility are unchanged. Production rendering remains unevaluated.
- The Option C Bash runner starts fresh by default with stable `results/`,
  `view/` and `calculation.log` outputs. Use `--re-run` to reuse compatible
  exports or resume incomplete work. Checkpoint identities retain input hashes.
- The compact DBG cleaner runner can midpoint-root a matching raw IQ-TREE
  file with Biopython when no prepared tree exists. Use `TREE` to supply a
  reviewed root or `RAW_TREE` to select the raw input. No reconstruction is needed.
- [Option C](docs/conditional.md) targets DBG cleaner 0.4.0 runs. Prefer
  the stable species directory and check the stage receipt when present.
  Preserve legacy timestamped run names. Revision 3 tests carriage and
  complete allele profiles only. SNP calls define profiles and never enter
  the revision 3 Bonferroni family separately. Recalculate in a separate
  directory. Use `FEATURES=profiles-with-snps` or `--features profiles-with-snps`
  for revision 2 checkpoints and the original paths. The compact runner requires
  an analysis directory. Graph-only runs retain revision 1. Option C
  performance, recovery and calibration have not been evaluated.
- Historical DBG cleaner 0.1.2 results used carriage and full coding
  alleles. Reconstruction remains available for legacy datasets. Optional markers
  recovered a shared signal lost after splitting exact alleles in a
  [matched synthetic comparison](benchmarks/README.md#optional-markers).
  The [original pilot](benchmarks/README.md#conditional-tool-1-pilot) recovered all
  four planted components. Two of 20 null panels had discoveries in both
  modes. Larger structured calibration and real-cohort scaling remain open.

### Historical unitig workflow, using the original three-tool numbering

- Complete dense bounded search now tightens variance bounds at ranks 8,
  32 and 128 before wide direct scoring. Only fully negative batches skip
  scoring. The [synthetic comparison](benchmarks/README.md#progressive-variance-refinement)
  matched 35/35 exhaustive hits and reduced worker time by 18.6% across
  six selected responses. Production savings remain unmeasured. Revision 2
  checkpoints from 99366b2 resumed with matching exports.

- Bounded search on complete calls now derives four cells from a single
  overlap and uses a [variance lower bound](docs/accelerated_loci.md#bounded-search)
  to reject non-significant predictors. Mixed masks keep the previous path.
  Resume compatible revision 2 checkpoints. Old counters remain unchanged.
  Synthetic worker checks matched 91 direct hits. The 500k-pattern timing
  sampled 16 responses with no hits. Full cohort runtime remains unmeasured.

- Tool 2 exposes the existing hierarchy's PC40 settings. Default hierarchy
  retains 10% of scorable coarse pairs. Use --coarse-screen none to isolate
  representative pruning. Default search remains exhaustive and the production
  preset stays bounded. In the [matched synthetic runs](benchmarks/README.md#pc40-and-multilevel-discovery),
  PC40 missed entire groups when signals tracked clades and failed the 99%
  recovery target. Keep screening optional. Cohort runtime remains open.

- Tool 2 revision 2 uses binary assigned detections and keeps uncertainty
  for distance and reporting. Reuse Tool 1 and start fresh Tool 2 output.
  Use --masked-calls for revision 1 resume. The [synthetic comparison](benchmarks/README.md#binary-call-benchmark)
  found fewer null fits with heterogeneous masks. Real cohort savings,
  frequency shifts and changes in the testing family remain unmeasured.

- Development cleanup keeps the three assembly commands in the core.
  Older command aliases and reports install from `./kovar_research`.
  Historical SPA, the R wrapper and the MI/PC benchmark remain at eafaec0.
  Tool 1 and Tool 2 now record stage compatibility revisions. Bump the
  affected revision in dataset.py when changing saved-work semantics.
  Preserve the original environment for runs made before this change.

- Development 0.9.7 separates [per-run timing from saved search worker time](docs/accelerated_loci.md#reading-the-profile).
  Wide-batch fallbacks, individual Hamming distances and effect reuse are
  measured separately. A complete neighbour cutoff skips regrouping on resume.
  Preserve the Tool 1 dataset and start a separate 0.9.7 Tool 2 directory.
  Statistical settings and the direct-discovery execution revision are unchanged.
- Tool 2 now supports `--mode reference` and `--mode production`. Reuse Tool 1,
  start a new Tool 2 directory and leave earlier runs on their matching code.
  Verified distance prefixes resume between gzip members. Neighbour groups
  are independent of export batches. Mask, null reuse and decision counts are
  reported separately. [Synthetic comparisons and held-out refits](benchmarks/README.md#tool-2-decision-and-effect-checks)
  leave the production four-cell minimum, orientation and threshold unchanged.
  Full-cohort accuracy and speed remain open.
- Tool 2 `--search bounded` now builds a multilevel hierarchy within each
  missingness mask. Impossible margins skip traversal with the full testing
  denominator preserved. Unresolved comparisons use sparse or direct scores.
  Checkpoints commit one response at a time. Reuse Tool 1 datasets and start
  a separate Tool 2 output when upgrading from the fixed-bucket implementation.
  Full-cohort performance and effect calibration remain unverified.
- Tool 3 now shows synchronized positive and negative peak panels. Family
  and unitig inspection embeds sequences for up to 50,000 fitted pairs by
  default. Use --detail-limit 0 to omit the detailed records.

- Tool 1 can resume complete placement checkpoints from 0.9.6 commit
  `d47c1f3` with [a reviewed conflict list](docs/three_tools.md#resume-after-reviewing-conflicting-placements).
  The list must match the observed conflicts exactly. Mask affected calls,
  retain original calls and exclude conflicting hits from locus assignment.
  This recovery mode disables assembly search. Ordinary runs still stop on
  unreviewed discrepancies.
- Development 0.9.6 retires the integrated loci prototype and unused cache
  helper. Use the three commands for assembly-based analysis. Keep historical
  outputs with commit 29c336b. Discovery revision tiled-tree-2 is unchanged.
- [Indexed locus workflow](docs/accelerated_loci.md) adds packed placement
  intersections, longer flanks, optional draft intergenic zeros, bounded
  complete and masked search, audited frozen PQL estimates and regional views.
  Exhaustive search and dense effects remain defaults. Use new output paths.
  Validate error, mask bias, recall and runtime on representative panels before
  scaling. Synthetic equivalence alone cannot establish performance on cohorts.
- The [three-tool development workflow](docs/three_tools.md) uses a versioned
  dataset and separate commands for reconstruction, calculation and display.
  Panaroo family tables and exact CDS placements provide neighbourhoods.
  One-sided matches are allowed. Consensus-only assignments contribute calls
  without supplying physical gaps. A single DISTAL category retains coverage.
  Inspect the original and reconstructed pattern counts and validate locus
  recovery under fragmentation before scaling up. Existing version and
  discovery checkpoint identities are unchanged.
- Future project only — DBG cleaner. It has no dependency or implementation
  in the three KOVAR commands.

- The supplementary S. aureus workflow compares gene-pair functional evidence
  from frozen STRING channels on well-localised coding-allele cases and matched
  distal controls. The primary endpoint uses non-transferred experimental or
  curated evidence. The combined network is exploratory. Earlier IntAct/PDB
  and MRSA252 pilots remain available for reproducing the published-assay checks.
  The STRING comparison and protein-interface follow-up are separate analyses.

- Development v0.9.5 adds bounded tiled admission for tree-backed PC
  hierarchy search, cached batched tree scores with early rejection, and
  compact coarse misses. PC selection and the testing family are unchanged.
  The saved Klebsiella replay measured 1.29x faster search on 100,000 coarse
  candidates with matching decisions. Full-run speed remains to be measured.
  Compatible v0.9.4 runs keep their fitted nulls and position when resumed.

- Development revision tiled-tree-2 reuses freshly scored coarse decisions
  and runs the two-sided variance prepass. Significant tree-score P-values
  remain exact. Keep one four-mode replay for the supplementary optimization
  figure and compare all arms on the same late Klebsiella interval. The
  earlier sibling-tip, checkpoint batching and scoring prototypes stay in
  Git history. Full-data speed for the combined changes is still unmeasured.

- Development discovery layout: `discovery.py` owns stage order and prefit,
  `discovery_search.py` owns hierarchy and eligibility, and
  `discovery_store.py` owns input preparation and SQLite metadata.
  `discovery_nulls.py` stores models without scheduling workers. Both Bash
  launchers call discovery once. Verified v0.9.4 checkpoints have a specific
  migration to this layout with unchanged statistical settings.

- MIC development revision: primary censored ridge models now use no tree PCs;
  retain lineage-separated inner/outer CV. Compare blaZ carriage and unitig
  baselines separately with N1, N1+N2 and budget/MAF-matched random additions.
  Verify gyrA/parC alleles with installed mutation-catalogue reference offsets;
  recover missing calls conservatively from unique TBLASTN reference hits, saving
  provenance and leaving ambiguous calls missing. Compare separate/joint alleles
  and neighbour additions. Preserve raw AMRFinder/prepared caches; revised
  predictions use fingerprinted subfolders, retry failures and expose inner-fit
  errors. The uploaded audit had no callable gyrA/parC sites; previous fitting
  failures were incomplete numerical results, not evidence of no MIC effects.
  Real-data allele correctness and prediction completion remain unverified.

- Public cleanup is deferred until development is finished (user instruction,
  2026-11-17). Keep main unchanged for now. Afterwards remove research-specific
  paper/MIC/AMR helpers and catalogue, project-folder/species assumptions, chat
  history and personal workflow directions; review legacy selection/R plotting
  and unused duplicate cache/SPA code. Retain general discovery, annotation,
  network exploration, progress, resource/checkpoint machinery and focused tests.
- Developing map views now default to a connectivity-community overview with
  drill-down, focal gene neighbourhoods and an ordered adjacency matrix; the
  full graph and original statistics remain accessible. Grouping uses existing
  NetworkX Louvain plus disconnected-group splitting, not Leiden. Saved HTML/
  layout redraw reuses annotation and effects without inference or eggNOG.

- Public release: **main / v0.9.4**. The temporary publication branch was
  deleted after its commits were merged; use main for the minimal public tool.
  Keep discovery, annotation, maps, PNG/SVG figures, AMR/MIC helpers, progress
  and portable runners. Development: **codex/downstream-resume-progress**;
  supplementary benchmarks and temporary diagnostics stay there.
- Revision tree-null-1: dense remains default pending full larger validation.
  Opt in with --null-backend tree; install .[tree].
- Tree nulls: float64 contrasts/solves, same rooted covariance and exact sigmoid;
  inner log-tau tolerance 1e-8, outer PQL tolerance 1e-7, cap 100, damping 0.8.
  Failed tree fits fall back to dense. Full dense beta refits are retained.
- Tree per-response storage is O(n); shared K/eigensystem remain O(n squared).
  Exact tree score variances avoid response-specific spectra. Dense caches keep
  spectral bounds. Serialized cache size is not peak RAM or whole-run time.
- Practical probability agreement criterion: 5e-7, with other accuracy/decision
  checks retained. Convergence does not certify accuracy; fallback detects failed
  fits, not all inaccurate converged fits. Guaranteed agreement needs a justified
  error bound or reference calculation, not merely a status flag.
- NEXT: full 1,000-pattern tighter-optimizer benchmark with frozen responses and
  probes, then a separate validation sample. Do not claim this has already passed.
- Synchronize public changes into development while preserving its research files.
  Metadata-only release bumps may reuse state only with identical scientific
  inputs/settings, numerical code/environment and execution revision. Earlier
  backend/numerical changes need new statistical state.

## P1 -- scientific model and phenotype conclusions

- Goal: find distal genomic associations beyond ancestry, then test whether they
  improve phenotype explanation. Covariation, prediction, statistical interaction
  and functional/fitness epistasis are different claims.
- KOVAR models binary genomic B from binary genomic A:
  logit P(B=1)=alpha+beta*A+b, b~N(0,tau*K). K is normalized shared root-to-MRCA
  covariance. Nulls are response-specific PQL; production discovery uses the
  ordinary score U^2/V with SPA off, not an LRT or exact GMMAT reproduction.
  Output pairs are unordered; internal response orientation is not causality.
- High A-B covariation can be biologically interesting yet predictively redundant
  after B is known: I(Y;A|B)<=H(A|B). Perfect dependence prevents separate A, B,
  A*B effects being identified. Linkage/cassettes, ecology, ancestry and artifacts
  are alternative association causes.
- Test ab/Ab/aB/AB support. Interaction on a chosen MIC scale is
  mu11-mu10-mu01+mu00, not simply AB versus Ab. Sparse discordant states weaken
  inference. MIC interaction is not automatically fitness epistasis.
- Tested mprF/neighbour additive and interaction models did not improve held-out
  MIC prediction over simple benchmarks; predictions were nearly constant.
  This limits those features/models/cohort, not all epistasis or every mprF allele.
- “mprF-only model” differs from genotype Ab (mprF feature present, partner absent).
  A raw 0.3-log2 MIC difference alone establishes neither significance nor
  interaction. Phylogenetic adjustment may increase or decrease it.
- Unitig 0/1 means a sequence feature, not necessarily gene carriage or a known
  resistance mutation. Core mprF/rpoC mechanisms need defined alleles/SNPs.
  Compare models on identical phylogeny-aware held-out folds, training-only
  preprocessing and mean/phylogeny baselines; preserve MIC censoring.
- Current S. aureus follow-up: blaZ carriage and gyrA/parC allele states. The
  development-only `benchmarks/saureus_mic.py` audits target-unitig overlap with
  AMRFinder curated sites, then compares known markers/target unitigs/neighbours
  with matched random partners. Censored Gaussian ridge uses tree-PC covariates,
  not the binary KOVAR model or a full phylogenetic MIC random effect. Actual
  server allele calls and phenotype results remain unverified. mecA remains a
  valid MIC baseline despite absent map partners; no guarantee of improvement.

## P1 -- current pipeline, data and restart contract

- Inputs: PAN-GWES/gfa1_parser unitigs, sample-labelled A/C pseudo-FASTA and rooted
  tree. A=absence, C=presence; preserve original unitig columns. Repeated contig
  headers require authoritative sample order; never guess.
- MAF filtering -> exact unique patterns and original-unitig mapping -> reusable
  canonical/complement nulls -> PC/hierarchy search -> score decisions -> expanded
  unitig pairs -> graph distance -> distal-only beta.
- Defaults: MAF >=0.05; each final 2x2 cell >=20; PC40; 10% coarse retention.
  max(2% of n,10) was proposed as sensitivity analysis, not silently made default.
  Bonferroni alpha=0.05 uses all unordered unique-pattern pairs, not retained pairs.
- Significant close candidates remain exported. Beta is skipped at/below the
  configured cutoff. PAN-GWES unitig_distance supplies minimum graph-derived
  distance over connected genomes; this is not LD or plotted spacing.
  Default distal >10 kb; Neisseria 3 kb is a chosen analysis cutoff, not universal.
- Cutoff-only resume reclassifies saved distances and fits newly eligible missing
  effects. No separate beta-only mode: commit every beta attempt, including
  non-OK statuses; repeats skip committed work. Expanded unitig pairs can share
  a pattern fit. exact_pairs/queried counts are not the queued distal beta count.
- --threads is total CPU budget, one BLAS thread per worker. Use bounded tasks,
  adaptive memory/cache budgets, durable temporary state and atomic checkpoints.
  Null fitting is once per needed response, but many responses remain expensive.
  Prefitting changes scheduling; PC40 does not replace the null model.
- Never merge cohort counts: some runs had 613 raw/612 filtered samples; another
  standalone input had 821. GOLD-GWAS used the paper's 806 isolates. Pattern counts
  such as ~487k, 537,873 or 970,383 belong to particular filtering/canonical pools.

## P2 -- screening, categories, bounds: conclusions and rejected shortcuts

- Exhaustive pairs are quadratic. Exact-pattern compression is useful. MAF,
  entropy and phylogenetic D describe individual loci; none safely excludes all
  significant partners. Low D does not imply no adjusted association. Exploratory
  D/fastBAPS helpers were retired from the public tool.
- Tree-PC residual correlation adjusts each locus once, then ranks pairs cheaply;
  search both signs. Benchmarks favoured 40 PCs over 10/20/80/120 for significant
  reference recovery; more PCs were not monotonically better. Weak overall rank
  correlation can coexist with useful extreme-tail recall. Panel/coarse-pool
  recall percentages are not interchangeable or exhaustive guarantees.
- MI/SpydrPick is no longer a required production candidate input. Low marginal
  MI can coexist with strong adjusted evidence. Earlier simulated rank agreement
  does not establish a universal MI/p-value relationship.
- Global r-squared categories compress similar patterns, not physical locations.
  Representatives are proxies. Significance is not transitive; representative
  nonsignificance does not certify all members, nor within-category tests all
  cross-category associations. Singleton/category discard remains heuristic.
- Independent cluster-only screening misses cross-cluster pairs. ARACNE=1 does
  not guarantee direct KOVAR association or causality. Fixed 10 kb coordinate
  boxes are awkward for mobile/rearranged pangenomes. Group globally and measure
  physical distances after discovery.
- Hierarchy refines categories, representatives and leaf blocks; depths interleave.
  Top-level coverage is not time completion. Tiny panel categories do not describe
  full-pool category sizes. Blocked enumeration reduces memory, not quadratic work.
- Bounds certify only queried score decisions conditional on a fitted null.
  Loose bounds alone did not solve 100-billion-pair enumeration; PC/hierarchy
  reduce queries with measurable missed-hit risk. Keep exact reference panels.

## P2 -- AMR mapping, GOLD/pyseer and figure design

- Diagnose missing targets by tracing original unitigs -> annotation -> variable/
  unique patterns -> eligibility -> screen/hierarchy -> significance -> distance/
  beta -> aggregation/plot. Gene-catalogue presence alone does not imply a map edge.
  Thousands of unitig edges can collapse to hundreds of genes.
- Display annotation names, not group_####; retain internal IDs, ambiguous mappings
  and all unitig support. Multiple clusters may share tetM or another label.
  Distant genes assigned to one unitig require per-isolate full-length sequence/
  coordinate checks for repeated/shared sequences or annotation ambiguity.
- Prefer established presence/absence AMR determinants matched to each species'
  available metadata. Mutation mechanisms are a separate task. mecA/tet/graR/sen
  and mprF/rpoC were diagnostic examples, not universal validated interactions.
  The tet-specific tracer was retired in favour of general reports.
- Match phenotype definition (unitig, gene, mecA or SCCmec), cohort, relatedness,
  filtering and hypothesis family before comparing pyseer LMM with logistic scores.
  SCCmec is not identical to a single mecA unitig. LMM h2 near 1 calls for
  calibration/identifiability checks; it does not by itself prove GOLD-GWAS wrong.
- Functional maps: eggNOG role colours, annotation-name search, small grey unknowns,
  preserved supporting loci. Edge distance, annotation proximity and graphical
  layout are distinct. Gene-edge minima are summaries, not new gene-level tests.
- Paper figures: components >=3 plus a count of 1-to-1 components; large labelled
  named nodes, restrained hypothetical labels, collision-aware layout, focal mprF
  panels, SVG/PNG. Tree panels: midpoint root, consistent contaminant exclusion,
  remove group track/borders, white missing MIC, neighbour-section whitespace.
  Prediction panels mainly black. QQ plotting was explicitly omitted.
- Keep the consolidated AMR/pyseer/SCCmec diagnostic only on development. Preserve
  completed fits when source SQLite comparison fails; avoid blind full refits.

## P2 -- numerical evidence and supplementary material

- Earlier 1,000-pattern test (+6 controls, 3 repeats): median paired null-fit
  speedup ~26.5x, compact-cache reduction ~96%; 9 real tree convergence failures.
  No significance mismatches among jointly successful tested probes, but none
  within 0.01% of the Bonferroni critical statistic. Repeats are not independent.
- Targeted 11-case investigation: baseline tree now converged for all cases, so
  prior failures were not reproduced. Traces showed small eta oscillations near
  tolerance. More iterations/lower damping did not improve acceptance counts.
  Tighter optimization passed 10/11 at the old strict criteria and ran faster.
- Remaining pattern 288718: probability error 1.066e-7 versus strict 1e-7; relative
  P difference ~0.000186%; no tested significance disagreement. Accepted as
  practically negligible, not an error bound for unseen patterns. Environment/
  execution differences remain plausible; exact source of changed convergence
  remains unresolved without the matching earlier identity.
- Score-based beta approximation materially disagreed with full refits and was
  rejected despite speed. Warm refitting gave little gain. Alternative eigensolver
  benchmarks did not justify production complexity; their scripts were retired.
- ESSENTIAL supplementary: final dense/tree accuracy, convergence, decisions,
  fitting/scoring times and storage; MI/PC-count/budget recovery; exact/bounded/
  hierarchy recall, query counts and runtime. USEFUL: beta comparison.
  CONDITIONAL: AMR/MIC figures actually supporting manuscript claims.
  TEMPORARY: current null investigation. DISCARD: duplicate runners, tet tracer,
  legacy scanner, exploratory D/BAPS tools and superseded benchmark code.

## P3 -- operational lessons and evidence handling

- Public runners are host-independent. ARC scheduler/account wrappers remain
  outside Git; zoo-ardbeg uses Bash. ROOT/RESULTS override paths independently
  of hostname. Functional maps/paper plots/progress are installed runtime tools.
- Copied ARC identities may retain inaccessible FASTA paths: supply local prepared
  sample-ID FASTA. A folder containing only identities is not a completed result.
  First-run --out must be empty; prepare inputs in a sibling directory.
- Recover missing Bakta-style inputs from retained Panaroo GFFs with embedded DNA,
  preserving CDS IDs and flagging uncertain protein translations. Pyseer mapping
  needs BWA, BEDTools and BEDOPS/gff2bed in an appropriate separate environment.
  eggNOG requires emapper and nonempty matching DB files; a downloader finishing
  after DNS failure is not evidence of success.
- SQLite WAL/SHM and shared-filesystem behaviour matter. Snapshot on the writer
  node when needed; never delete live WAL/SHM. Deleting borrowed caches can break
  dependent runs. Fresh discovery needs upstream files, not old benchmarks.
- Use isolated noneditable installs/checkouts/PYTHONPATH for v0.8.3 versus current
  KOVAR. git pull updates the current branch; fetched changes on another branch
  do not imply checkout changes.
- Keep identities, seeds, selections, tables and figures outside source. Uploaded
  investigation evidence was copied to workspace outputs/supplementary_evidence/
  tree_null_investigation. Some Downloads filenames have since been overwritten:
  retrieve historical values from their actual frozen runs, not guessed files.
- User preferences: concise updates, focused checks, useful comments, genuinely
  fewer/clearer functions, commit/push authorized work; respect “do not change
  scripts yet” and distinguish local tests from external server execution.

## Prioritized to-do list

1. [ ] Validate the tighter tree optimizer on the frozen 1,000-pattern selection;
   retain dense comparison, original probe provenance, all fitting failures and
   significance decisions. Use the agreed probability criterion of 5e-7.
2. [ ] Validate on an independent selection and improve coverage immediately
   around the Bonferroni decision threshold. Resolve the earlier execution/
   environment discrepancy using the matching original benchmark identity.
3. [ ] Measure integrated runtime, peak memory, cache I/O and storage rather than
   transferring per-fit speedups to the whole pipeline. Keep dense default until
   the larger evidence supports changing it.
4. [ ] Recheck PC40/retention/hierarchy recovery against exact small-panel
   references using the same cohort, eligibility rules and full hypothesis family;
   quantify missed hits before tightening query budgets. For the three-day
   Klebsiella goal, profile a fixed slice, compare 0.5–1% PC40 budgets against
   10%, then benchmark batching by response, safe block pruning and writes
   separately. Measure total runtime including distance and beta.
5. [ ] Run final species-specific configurations with frozen cohort/sample order,
   documented cell and distance cutoffs, durable state and restart checks.
6. [ ] Revisit missing AMR targets and any GOLD/pyseer differences only from
   matched feature definitions, cohorts, relatedness and test families; preserve
   unresolved findings rather than infer absence or epistasis from a map.
7. [ ] Generate final functional maps and publication SVG/PNG panels. Select
   biological interpretation/phenotype analyses according to observed support.
8. [ ] Assemble supplementary figures: null accuracy/runtime/storage; PC-budget
   recovery; exact/bounded/hierarchy recovery. Add beta and AMR/MIC evidence only
   where useful to manuscript claims, with frozen tables/settings and provenance.
9. [ ] Retire temporary investigation code after validation; keep only main and
   the development branch for this workflow, preserving reproducibility sources
   on development and the concise handoff here.
10. [ ] After development is finished, remove paper plotting, MIC comparison and
    their research-only helpers from the publishing tool/main, including
    `ko-variation-paper-plots`, `ko-variation-phenotype`, `paper_plots.py`,
    `phenotype.py` and `phenotype_lmm.py`, plus their study runners, documentation
    and exclusive dependencies. Retain these capabilities, source, tests and
    reproducibility materials on `codex/downstream-resume-progress`. Preserve
    shared utilities needed by general annotation/network tools. This is a
    deferred to-do only: no script edits or branch merges are authorized now.
11. [ ] Consider AlphaFold 3 for candidate pairs with a plausible direct protein
    contact. Resolve unitigs to full annotated coding sequences from carrier
    assemblies, check mapping ambiguity, compare predicted interfaces with
    controls and report structural confidence separately from MIC interaction.
12. [ ] Make a supplementary SVG/PNG figure from the existing blaZ four-cell
    analysis of first neighbours. Show counts of exact and censored MICs and
    lineage support in all four cells, highlighting discordant 01 and 10
    (blaZ state first). For representative unitig 449486, plot held-out
    censored NLL gains over blaZ alone by fold alongside matched random
    controls and annotate sparse cells; retain the 50-unitig overview for
    context. Use the frozen `observed_cells.tsv`, `fold_scores.tsv`,
    `random_comparison.tsv` and `random_matches.tsv`. Label the fixed-penalty
    comparison and keep predictive gains distinct from interaction evidence.
