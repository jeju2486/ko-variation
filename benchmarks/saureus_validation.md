# S. aureus biological validation on Zoo-Ardbeg

Run the benchmark from the development checkout. Set the project root to the directory containing
the confirmed KOVAR and Panaroo outputs. Relative data arguments resolve against this root.
The Python environment needs the KOVAR dependencies and Biopython. The prepare command also
uses the existing Pyseer and PAN-GWES distance executables.

## Prepare the matched panel

Run the following commands from the project directory on Zoo-Ardbeg.

~~~bash
export ROOT="$(pwd -P)"
run="$ROOT/benchmarks/biological_validation/saureus-pilot-01"
kv() { bash "$ROOT/ko-variation/benchmarks/run_saureus_validation.sh" "$1" --root "$ROOT" --run-dir "$run" "${@:2}"; }

kv preflight
kv templates
kv prepare --case-limit 100
~~~

The default discovery directory is
**kovar_output/saureus/discovery/results** and the default functional map is
**kovar_output/saureus/plots/functional_map**. Preparation checks that the map support agrees
with the discovery table. When the checkpoint records graph checksums, preparation verifies
them and replays up to five case distances. If the graph-distance record is missing, it
checks the checkpoint's unitig catalogue against the export, recovers the cutoff from
the discovery summary or the functional map's **selection_counts.json**, and replays up to
32 case distances and connected-isolate counts. This mode records the source of the distance
settings in **prepare_summary.json**. If the cutoff is absent or the map filter disagrees with
the discovery labels, supply the recorded **--distal-bp**. Use **--kmer-length** when the
graph k-mer size is absent from both the metadata and the unitig filename.

Use **--work** for a copied discovery checkpoint, **--graph-paths** for a different graph list,
**--pyseer-python** for the existing annotation environment, or **--gene-data** for a relocated
Panaroo sequence table. Use **--bakta** or **--gff-dir** if annotation inputs are elsewhere.
A supplied **--annotation** must cover the case and proposed control loci.
The functional map's case-only annotation will usually leave too few controls mappable.

Draft mapping discards BWA hits that extend past the end of a contig. A unitig whose hits
all cross a boundary remains eligible to map in later references. Rejected intervals
and their contig lengths are listed in **prepare/annotation/contig_boundary_hits.tsv**.

Preparation draws potential controls sharing either case endpoint from frequency-compatible
unitigs in the eligible discovery pool. It checks the run's joint-cell rule, reconciles both ends
with the same annotation workflow, and uses the original graph-distance rule. Previously queried
controls use their certified decision. For a new pair, preparation uses KOVAR's score test
and records the result. If the optional decision cache is corrupt, matching restarts with
exact scores from the checksummed discovery arrays. This recovery is reported in
**prepare_summary.json**. An identical retry can reuse completed locus annotation.
Matching compares controls by annotation class, frequency, lineage
dispersion, graph distance and connected-isolate count. It also matches gene prevalence and
the number of typed opportunities observed in the sampled panel. Independent gene-level
publication counts are optional via **--gene-context**. Report their availability in the paper.
Avoid using the outcome evidence ledger to build these counts.

Use **prepare/matching_qc.tsv**, **prepare/matching_balance.tsv** and
**prepare/prepare_summary.json** to choose a run size
and proposal budget before scoring any evidence. The pilot subsamples cases by seed.
Omit **--case-limit** in a new run directory for the full map. If few cases match, increase
**--draws-per-endpoint** or **--witnesses-per-case** in a new run before reviewing evidence.
The primary population is the set of typed and comparable matched pairs.
Use **prepare/pair_review.tsv** for blinded work.

If few cases have a typed witness, run **kv audit-typing** in the completed pilot directory.
It uses the saved mappings and reports whether alternative witnesses would have passed.
**prepare/typing_qc.json** counts failure reasons among excluded cases, and
**prepare/typing_qc.tsv** reports per-witness checks for missing CDS records, ambiguous
copies and disagreements between unitig and CDS occurrence. A case may have multiple
reasons. The audit uses the frozen inputs and takes no part in matching or evidence scoring.

Coding overlap alone is an unresolved call. For gene carriage, the unitig must follow Panaroo
gene presence. For a coding allele, the exact unitig sequence must distinguish carrier states
within an unambiguous CDS. The absence of an independent target assignment leaves a nearby
intergenic hit labelled **intergenic_proximity** in the audit. To include intergenic variants in
the enrichment test, supply **--regulatory-targets** with a target cluster, reference, contig,
mapped variant coordinate and citation supporting the assignment independently of the
relationship under review.

## Score the evidence and run IntAct validation

Keep the downloaded snapshots and the reviewed tables in the project data directory.
The **templates** command creates TSV headers in **$run/input_templates**. Fill copies of them.

- **regulatory_evidence.tsv** contains reviewed CollecTF and AureoWiki records with Panaroo
  regulator and target IDs. Supply the record ID, underlying PMID, assay and decision.
  Use **target_experiment** for a pair-specific *S. aureus* experiment that experimentally
  links the factor to the named target. Use **binding_only** for binding-site evidence without
  that target link. Use **rejected** or **uncertain** for other records that need tracking.
  For an exact site, supply the reference, contig and resolved binding interval.
  Fill **compared_variant_position** only if the publication compares the mapped DNA states.
- **accessions.tsv** contains reviewed Panaroo-to-UniProt mappings with provenance. A frozen
  UniProt TSV with **Entry**, **Sequence** and **Organism (ID)** can instead be passed as
  **--uniprot-proteome** to match exact full sequences. Both inputs may be used together.
  The primary matched result uses sets with ascertainable identifiers in both arms.
- **intact_mutations.tsv** can record reviewed IMEx mutation entries. Supply both accessions,
  a PMID, assay, mutation description, tested molecule (**protein** or **cds**) and SHA-256
  of the reconciled full state. A hash must identify the unitig-present state among gene
  carriers. When a protein sequence occurs in both unitig states, the protein hash cannot
  support an exact-allele call. Use **pair_experiment**, **mutation_only**, **rejected** or
  **uncertain** and record the reported effect in **effect**.

The following commands use frozen data files under **benchmark_inputs**.

~~~bash
kv score-evidence --regulatory-evidence benchmark_inputs/regulatory_evidence.tsv \
  --regulatory-release collectf-snapshot-name aureowiki-snapshot-name

act=(--intact-mitab benchmark_inputs/intact.mitab.gz --intact-release snapshot-name \
     --uniprot-proteome benchmark_inputs/saureus_uniprot.tsv)
kv validate-intact "${act[@]}"
~~~

The first IntAct pass writes **intact/intact_hits.tsv** and **intact/intact_review_template.tsv**
when records need review. Review against the cited experiment without the matched-set labels.
Mark genuine pair-resolved assays **pair_experiment** and the other rows **rejected** or
**uncertain**. Preserve the hit ID and add rationale in **notes**. Expanded complex records,
negative records and records without a publication cannot count toward the primary endpoint.

~~~bash
kv validate-intact "${act[@]}" --intact-review benchmark_inputs/intact_review.tsv
~~~

Set **--taxids** to the verified *S. aureus* species and strain taxonomy IDs represented in
your snapshots. The default uses species ID 1280. Supply **--intact-mutations** when wanted.
The main results are **intact/enrichment.tsv**, **intact/leave_top_publication_out.tsv**, and
the evidence ledger. No qualifying record means none found in the frozen search. Incomplete
or ambiguous sets are counted. Sparse or strongly dependent sets can leave the interval
unestimable.

Sources for the input formats and scoring protocol are
[CollecTF](https://pmc.ncbi.nlm.nih.gov/articles/PMC3965012/),
[AureoWiki](https://aureowiki.med.uni-greifswald.de/Main_Page),
[PSI-MITAB](https://github.com/HUPO-PSI/miTab/blob/master/PSI-MITAB27Format.md), and
[the IMEx mutation dataset](https://www.ebi.ac.uk/intact/download/datasets).

## Export inputs for ARC

The **housekeeping.tsv** list uses Panaroo cluster IDs with a cited function and compartment.
For this initial shortlist, use genes annotated to **central_metabolism** or
**housekeeping_biosynthesis**. The script checks for distinct full CDS translations from
the same isolate carrying both unitig states. The first rank pass writes the literature,
IntAct and PDB review template in the candidates directory.

~~~bash
kv rank-candidates --housekeeping benchmark_inputs/housekeeping.tsv
kv rank-candidates --housekeeping benchmark_inputs/housekeeping.tsv \
  --prior-search benchmark_inputs/prior_search.tsv
kv export-af3 --seeds 19 43
~~~

For each reviewed pair, record the search date, queries, outcome for each source and whether
an orthologous precedent was found. Use **no_report**, **known_report** or **uncertain**.
The smallest demonstration can use **--limit 1** for ranking and review. Only the
eligible and reviewed no-report pairs enter the manifest.

Copy **<run-id>.af3-input.tar.gz** and **<run-id>.af3-input.tar.gz.sha256** from the **af3**
output directory. On ARC, check the archive sidecar in the transfer directory and check
the inner **SHA256SUMS** from the extracted run directory. The archive contains the
two-chain [AlphaFold 3 JSONs](https://github.com/google-deepmind/alphafold3/blob/main/docs/input.md),
a relative-path job manifest, model seeds and sequence provenance.

Every completed stage has a checksum marker and can be rerun with the same arguments.
Use a new run directory to change a completed stage. Review templates are written before
their stage is frozen.
