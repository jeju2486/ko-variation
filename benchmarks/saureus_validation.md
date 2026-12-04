# S. aureus biological validation on Zoo-Ardbeg

Run the benchmark from the development checkout. Set the project root to the directory containing
the confirmed KOVAR and Panaroo outputs. Relative data arguments resolve against this root.
The Python environment needs the KOVAR dependencies and Biopython. The prepare command also
uses the existing Pyseer and PAN-GWES distance executables.

## Run the STRING functional benchmark

Run the following commands from the project directory on Zoo-Ardbeg.

~~~bash
export ROOT="$(pwd -P)"
run="$ROOT/benchmarks/biological_validation/saureus-database"
kv() { bash "$ROOT/ko-variation/benchmarks/run_saureus_validation.sh" "$1" --root "$ROOT" --run-dir "$run" "${@:2}"; }

kv validate-string
~~~

The command uses the existing prepared cases and matched controls. If this is a new run,
prepare the panel first.

~~~bash
kv preflight
kv prepare --controls 1
~~~

For a new run, **--reuse-case-annotation** can reuse a verified case annotation from another
run's prepare directory. The runner remaps case loci if the cache does not verify and maps
any additional control loci for the new cohort. Freeze control settings before scoring evidence.

**prepare/cases.tsv** contains the entire eligible KOVAR set when no case limit is supplied.
**prepare/matched_sets.tsv** contains the cases with a comparable random distal control.
Raising **--draws-per-endpoint** yields more control proposals at greater annotation and
distance-query cost.

The runner freezes the [STRING v12.5 full evidence, aliases and proteome files](https://string-db.org/cgi/download?species_text=Staphylococcus+aureus)
for NCTC 8325 (taxon 93061). They go under **evidence_sources/string** with SHA-256 checksums.
If downloads are blocked on Zoo-Ardbeg, copy the three organism-specific gzip files there
and rerun. Use **--panaroo** if the original Panaroo table moved.

The mapping uses exact full-protein matches and unique annotated names or locus aliases.
**string/identifier_crosswalk.tsv** shows which mapping each cluster used. The score is at
gene-pair level. **string/pair_coverage.tsv** preserves the unitig IDs and classes and records
all STRING subscores. Empty score fields mean an unresolved endpoint. A score of zero on a
mapped pair means the release supplies zero support in that channel. The two
**other_native_links** columns record the number of qualifying neighbours of each protein
excluding the tested pair, for checking differences in annotation coverage.

The primary outcome requires a score of at least 400 out of 1,000 in **experiments** or
**database**, using the channels without evidence transfer. **string/enrichment.tsv** uses
matched sets where every member has two resolved protein IDs. **string/channel_summary.tsv**
reports experimental, curated, transferred and combined-score counts. Treat the combined
score as exploratory because it includes genomic co-occurrence and neighbourhood evidence.
**string/coverage_summary.json** shows coverage and informativeness. This benchmark assesses
external support for functional association. Selection on the exact unitig combination
requires separate state-specific evidence.

## Earlier IntAct and PDB pilot

~~~bash
kv validate-intact --protein-only --fetch --pdb --preview
~~~

**intact/preview_summary.json** reports identifier coverage for all eligible cases, matched
cases, matched controls and unmatched cases. Inspect **intact/intact_pair_coverage.tsv** for
the accessions used for each pair. For unresolved genes, optionally supply a verified
**--accessions** crosswalk and rerun the preview before making review decisions. Use strain
locus tags and stable database cross-references to establish these mappings.

Review **intact/intact_hits.tsv** against the assay and use the associated template. Review
**intact/pdb_hits.tsv** against the PDB entry and its cited experiment. The SIFTS screen finds
entries with distinct chains mapped to the two proteins. For a qualifying PDB record, verify
the two *S. aureus* identities and that the chains share an interface in the same experimentally
determined biological assembly. Record the assembly ID, two chain IDs (using the SIFTS chain
labels), PMID, method and rationale. Apply **pair_experiment**, **rejected**, or **uncertain**
to every queued record. Keep each review blind to case/control status.

Copy and fill the generated **intact_review_template.tsv** and **pdb_review_template.tsv**
where there are records to review. Finalize using the same source and mapping options as the
preview. Omit each review option whose template has no records.

~~~bash
kv validate-intact --protein-only --fetch --pdb \
  --intact-review "$run/intact_review.tsv" --pdb-review "$run/pdb_review.tsv"
~~~

The main outputs are **intact/evidence_coverage.tsv** for case and control coverage and
review decisions, **intact/pair_evidence.tsv** for per-pair status, and **intact/enrichment.tsv**
for the matched comparison. Only matched sets with resolved identifiers and classifiable
evidence contribute to enrichment. Unmatched cases contribute to descriptive recovery.
**intact/leave_top_publication_out.tsv** checks the contribution of the most frequent paper.
A PDB interface supports the gene pair. Exact-allele calls require experimentally tested,
reconciled sequence states via **--intact-mutations**. Both claims are tracked in the evidence
ledger. **evidence_sources** contains checksummed UniProt, IntAct and PDBe SIFTS snapshots.
Use **--pdb-sifts** instead of **--pdb** if you already have a frozen SIFTS chain-mapping TSV.

## Earlier MRSA252 gene-pair comparison

Use the same prepared run directory. Install `xlrd` into the runner's Python environment if
it is missing. The runner uses the original Panaroo table recorded by prepare. Supply
**--panaroo** if that file has moved.

~~~bash
kv validate-mrsa252
~~~

The command saves the original [bait–prey workbook](https://ndownloader.figshare.com/files/4356823)
and checksummed name and protein-hash tables derived from NCBI RefSeq under
**evidence_sources/mrsa252**. Transfer the snapshot folder for an offline retry. The archived
study protein must match one translation in the MRSA252 reference to inherit that locus's
names. The study catalogue and bait flags define coverage before
the comparison looks at the reported bait–prey records.

The mapping accepts gene names and reference aliases that identify one Panaroo cluster
and one MRSA252 locus. It preserves one-to-one exact-protein matches when a usable name
is unavailable. **mrsa252/gene_name_crosswalk.tsv** records which method mapped each
cluster and flags conflicting assignments. Both endpoints of a pair must occur in the
study's protein catalogue, with at least one listed bait. **mrsa252/pair_coverage.tsv**
records eligibility and reported co-complex recovery for all selected cases and controls.
**mrsa252/coverage_summary.json** and **mrsa252/enrichment.tsv** describe matched sets
in which both arms have study coverage. The endpoint is reported co-complex evidence at
the gene-pair level. A blank report for an eligible pair means no positive record in
this study's table. The run estimates enrichment only from informative matched sets.

## Preparation options

For a pilot prepared before the strict allele rule, use **kv prepare --case-limit 100 --replace-pilot**
with the same run directory. This refreshes the existing panel and invalidates its old typing
audit. A completed annotation cache can be reused. If a dependent stage already has results,
the existing panel is frozen and a separate directory is required for a new benchmark.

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
With automatic annotation, the workflow reuses verified coverage from **prepare/annotation**
and maps additional control loci under **prepare/annotation_controls**.

Draft mapping discards BWA hits that extend past the end of a contig. A unitig whose hits
all cross a boundary remains eligible to map in later references. Rejected intervals
and their contig lengths are listed in **prepare/annotation/contig_boundary_hits.tsv**.

Preparation first checks the saved witnesses for every KOVAR gene pair. A case enters
the eligible pool when a witness reproduces both map assignments and resolves both endpoints
as coding alleles. The first eligible witness in unitig-ID order represents that pair.
**--case-limit** then draws a seeded sample from the eligible cases.

Preparation draws up to 64 potential controls per case endpoint by default from frequency-compatible
unitigs in the eligible discovery pool. The same coding-allele rule applies to both control
endpoints. The workflow checks the run's joint-cell rule, reconciles both ends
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
and proposal budget before scoring any evidence. The **allele_resolved** column counts
control proposals that pass allele eligibility and gene-pair checks before the matching
calipers. Omit **--case-limit** to use every eligible case. If comparable controls are scarce,
increase **--draws-per-endpoint** before evidence review. The primary population is the set
of comparable matched pairs with resolved coding alleles.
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
intergenic hit labelled **intergenic_proximity** in the audit. For later intergenic analyses,
**--regulatory-targets** records a target cluster, reference, contig, variant coordinate and a
citation supporting the assignment independently of the relationship under review.

## Optional regulatory scoring and literature review

Start the blinded IntAct review and accession coverage check with the matched panel.

~~~bash
kv validate-intact --fetch --preview
~~~

The command saves checksummed public UniProt and IntAct snapshots under **evidence_sources**
and reuses them on retry. UniProt's *S. aureus* species query supplies the protein sequences
and strain taxids used to retrieve IntAct MITAB records. **intact/preview_summary.json** gives
panel and accession coverage counts, including complete matched sets. **intact/intact_hits.tsv**
and **intact/intact_review_template.tsv** list records for review. This preview uses just the
matched pairs and precedes the reviewed regulatory input.

For a separate literature review, run the same PubMed-indexed Europe PMC search for every
matched case and control.

~~~bash
kv search-literature
~~~

It searches the species name and the public gene names, aliases or UniProt accessions
for both endpoints. **literature/pair_search.tsv** records the exact query, completion
status and hit count. **literature/candidate_papers.tsv** lists citations for blinded
review. Copy that table before entering decisions. Count only a paper's pair-specific
experiment after checking the underlying assay. A search hit is a candidate for review.
The command caches public query results and prints **literature/search_summary.json**.
For pairs with missing or indistinguishable names, fill the **literature_aliases.tsv**
template with reviewed aliases and provenance, then rerun with **--aliases**.
Searches above **--max-hits** are marked truncated and should be resolved before
interpreting absence of evidence.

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

When the draft came from **--fetch**, finish with **kv validate-intact --fetch --intact-review
benchmark_inputs/intact_review.tsv** after the regulatory evidence stage. The run reuses the
frozen snapshots that generated the review IDs.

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

## Prepare AF3 inputs from the displayed map

Run the protein coverage check on Zoo-Ardbeg before preparing jobs:

~~~bash
kv audit-af3-coverage --housekeeping benchmark_inputs/housekeeping.tsv
~~~

**af3-coverage/coverage_summary.json** counts distinct supporting unitigs with at
least one verified full-length protein, edges with verified proteins in the same
isolate, edges that meet the minimum number of isolates carrying the same protein
pair, and the number of distinct protein-pair inputs after deduplication. These
map-wide technical coverage counts cover every named edge. The optional
**--housekeeping** file adds the corresponding counts for the reviewed export panel.
The audit reports aggregate counts, and **prepare-af3-map --gene-pair** creates the
transferable bundle from the reviewed panel.

Run the map inventory on Zoo-Ardbeg. It uses the HTML's existing gene names and checks the
number of supporting unitig pairs for every named edge against **gene_pair_support.tsv.gz**.
Use **--map-html** if the displayed HTML is stored outside the functional-map directory.
Use **--annotation** if the map's **locus_to_gene.tsv** was stored separately.

~~~bash
kv prepare-af3-map
kv prepare-af3-map --housekeeping benchmark_inputs/housekeeping.tsv
~~~

The first command writes **af3-map/map_unitig_pairs.tsv.gz** and **edge_qc.tsv**. The second
uses the same paths and also prepares AF3 inputs for reviewed, same-compartment housekeeping
pairs. Both genes must have a resolved coding-allele witness by default. A full-length protein is taken
from a unique complete CDS that contains the supporting unitig in the relevant isolate.
Carriage, intergenic and unresolved witnesses are recorded separately in **unitig_typing.tsv**
for the reviewed genes. Several unitig pairs can support one protein pair in an isolate.
Each isolate contributes once per edge.

If no pairs pass locus typing, use the `reason` column and the carrier counts in
**unitig_typing.tsv**. The summary prints counts per affected unitig, and a unitig can
have several reasons. **edge_qc.tsv** counts supporting unitig pairs, so one unresolved
unitig can account for several rejected witnesses.

For gene-pair structural follow-up, add **--gene-pair**. This mode can use a coding
unitig that fails cohort-wide allele typing if its protein is verifiable in an individual
isolate. Both unitigs must occur in the same isolate and each must match a unique,
complete CDS in its assigned cluster in that isolate. Isolates with multiple features,
a missing matching CDS or incomplete translations cannot support the selected pair.
The reviewed housekeeping panel and the minimum joint isolate count apply in both
modes. The manifest and **edge_to_job.tsv** label this analysis **gene_pair**.

The selected input is the most frequent observed joint protein pair, supported by at least
three distinct isolates by default. Change this with **--min-shared-isolates**. Equal counts
are resolved reproducibly by protein sequence hash and flagged in the edge report. Identical
amino-acid pairs across edges share an AF3 job. **af3_jobs.tsv** lists the jobs, and
**edge_to_job.tsv** preserves the mapping to genes and AF3 chain IDs.

The reviewed export also writes **af3-map/inputs/** and **af3-map/protein_pairs.fasta**
for local use. The FASTA headers identify the job, chain, and protein sequence checksum.
Run the same command again to add these files to a verified older export.

Transfer the checksummed **<run-id>.af3-input.tar.gz** from **af3-map** with its **.sha256**
sidecar. The archive uses relative paths and contains inputs, a job manifest, edge links and
internal checksums. This stage prepares KOVAR cases for structural follow-up. An enrichment
test requires comparable controls evaluated under the same rules.
