"""Match published MRSA252 co-complex records to KOVAR gene pairs."""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import md5, sha256
from io import StringIO
import json
from pathlib import Path
import re
import tempfile
import time
from urllib.parse import urlencode

from Bio import SeqIO

from ko_variation.discovery_store import digest
from .saureus_validation_evidence import matched_analysis, panel, public_download
from .saureus_validation_pool import pair_key, save_json, table, unique, write_table


WORKBOOK_URL = "https://ndownloader.figshare.com/files/4356823"
WORKBOOK_MD5 = "ba5d7e4ded6a64dbfb384dec9d8142b1"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
REFERENCE = "NC_002952.2"
PMID = "21166474"
SOURCE_FILES = ("supplementary.xls", "reference_loci.tsv", "study_proteins.tsv")
ACCESSION = re.compile(r"YP_\d+\.\d+")


def published_pairs(workbook):
    try:
        import xlrd
    except ImportError as error:
        raise ValueError("The MRSA252 workbook requires xlrd. Install it in the runner's Python environment.") from error

    raw = workbook.read_bytes()
    if md5(raw).hexdigest() != WORKBOOK_MD5:
        raise ValueError(f"Unexpected Cherkasov et al. supplementary workbook: {workbook}")
    book = xlrd.open_workbook(file_contents=raw)
    reports = book.sheet_by_name("Supplementary Table 1")
    proteins = book.sheet_by_name("Supplementary Table 2")
    observed = {(str(reports.cell_value(i, 0)).strip(), str(reports.cell_value(i, 2)).strip())
                for i in range(1, reports.nrows)}
    flags = {str(proteins.cell_value(i, 0)).strip(): proteins.cell_value(i, 3)
             for i in range(1, proteins.nrows) if ACCESSION.fullmatch(str(proteins.cell_value(i, 0)).strip())}
    baits = {accession for accession, flag in flags.items() if flag in (1, 2)}
    if not observed or any(a not in baits or b not in flags for a, b in observed):
        raise ValueError("MRSA252 bait–prey records disagree with the study's protein catalogue")
    return set(flags), baits, {pair_key(a, b) for a, b in observed if a != b}


def gene_symbols(value):
    return {term for part in re.split(r"[;,|]+|~~~", value) if (term := part.strip().casefold())
            and re.fullmatch(r"[a-z][a-z0-9_.-]*", term)
            and not re.fullmatch(r"group_\d+|hypothetical|unknown|unnamed", term)}


def protein_hash(sequence):
    return sha256(sequence.upper().removesuffix("*").encode()).hexdigest()


def write_reference_loci(path, raw):
    reference = SeqIO.read(StringIO(raw.decode()), "genbank")
    if reference.id != REFERENCE:
        raise ValueError(f"Expected RefSeq {REFERENCE}, received {reference.id}")
    loci, translated = defaultdict(set), defaultdict(set)
    for feature in reference.features:
        q = feature.qualifiers
        if len(q.get("locus_tag", ())) != 1:
            continue
        locus = q["locus_tag"][0]
        for name in q.get("gene", []) + q.get("gene_synonym", []):
            loci[locus].update(gene_symbols(name))
        if feature.type == "CDS" and q.get("translation"):
            translated[locus].add(protein_hash(q["translation"][0]))
    if not loci or not translated:
        raise ValueError(f"No annotated loci or CDS translations in {REFERENCE}")
    write_table(path, ("locus_tag", "gene_symbols", "protein_sha256"),
                (dict(locus_tag=locus, gene_symbols="|".join(sorted(loci[locus])),
                      protein_sha256="|".join(sorted(translated[locus]))) for locus in sorted(loci.keys() | translated.keys())))


def study_proteins(path, expected):
    fields = ("accession", "protein_sha256")
    records = unique(table(path, fields), "accession")
    if records.keys() != expected:
        raise ValueError(f"RefSeq response differs from the expected {len(expected)} study proteins")
    return {accession: row["protein_sha256"] for accession, row in records.items()}


def mrsa252_sources(folder):
    folder.mkdir(parents=True, exist_ok=True)
    paths = [folder / name for name in SOURCE_FILES]
    manifest = folder / "source_manifest.json"
    if manifest.is_file():
        recorded = json.loads(manifest.read_text(encoding="utf-8"))
        for path in paths:
            if not path.is_file() or digest(path) != recorded["sha256"][path.name]:
                raise ValueError(f"Frozen MRSA252 evidence file changed or is missing: {path}")
        return manifest

    reference_url = EFETCH + urlencode(dict(db="nuccore", id=REFERENCE, rettype="gbwithparts", retmode="text"))
    protein_queries = []
    with tempfile.TemporaryDirectory(prefix=".download-mrsa252-", dir=folder) as scratch:
        workbook, features, proteins = [Path(scratch) / path.name for path in paths]
        workbook.write_bytes(public_download(WORKBOOK_URL)[0])
        accessions, _, _ = published_pairs(workbook)
        reference = public_download(reference_url)[0]
        write_reference_loci(features, reference)
        ids = sorted(accessions)
        rows = []
        for offset in range(0, len(ids), 65):
            batch = ids[offset:offset+65]
            url = EFETCH + urlencode(dict(db="protein", id=",".join(batch), rettype="fasta", retmode="text"))
            protein_queries.append(url)
            raw = public_download(url)[0].decode()
            found = {entry.id: protein_hash(str(entry.seq)) for entry in SeqIO.parse(StringIO(raw), "fasta") if entry.seq}
            if found.keys() != set(batch):
                raise ValueError(f"RefSeq returned unexpected protein versions for the batch starting with {batch[0]}")
            rows.extend(dict(accession=accession, protein_sha256=found[accession]) for accession in batch)
            time.sleep(0.35)
        write_table(proteins, ("accession", "protein_sha256"), rows)
        for path in paths:
            (Path(scratch) / path.name).replace(path)
    save_json(manifest, dict(pmid=PMID, reference=REFERENCE, workbook_url=WORKBOOK_URL,
                            reference_url=reference_url, reference_sha256=sha256(reference).hexdigest(),
                            protein_queries=protein_queries,
                            retrieved_utc=datetime.now(timezone.utc).isoformat(),
                            sha256={path.name: digest(path) for path in paths}))
    return manifest


def original_panaroo(run, override):
    prepared = run / "prepare"
    summary = json.loads((prepared / "prepare_summary.json").read_text(encoding="utf-8"))
    manifest = json.loads((prepared / "complete.json").read_text(encoding="utf-8"))
    original = manifest.get("arguments", {}).get("panaroo")
    if original:
        sources = [row for row in summary["sources"] if Path(row["path"]) == Path(original)]
    else:
        sources = [row for row in summary["sources"] if Path(row["path"]).name in
                   {"gene_presence_absence_roary.csv", "gene_presence_absence.csv"}]
    if len(sources) != 1:
        raise ValueError("Could not identify the Panaroo table recorded by prepare")
    path = override or Path(sources[0]["path"])
    if not path.is_file() or digest(path) != sources[0]["sha256"]:
        raise ValueError(f"Supply the Panaroo table used during prepare, with --panaroo if it moved: {path}")
    return path


def map_genes(panaroo, protein_hashes, reference_features, records):
    names, loci_by_hash = defaultdict(set), defaultdict(set)
    for row in table(reference_features, ("locus_tag", "gene_symbols", "protein_sha256")):
        for name in gene_symbols(row["gene_symbols"]):
            names[name].add(row["locus_tag"])
        for hashed in filter(None, row["protein_sha256"].split("|")):
            loci_by_hash[hashed].add(row["locus_tag"])
    clusters = unique(table(panaroo, ("Gene",), delimiter=","), "Gene")
    symbols = {gene: gene_symbols(row.get("Non-unique Gene name", "") or gene) for gene, row in clusters.items()}
    clusters_by_name = defaultdict(set)
    for gene, gene_names in symbols.items():
        for name in gene_names:
            clusters_by_name[name].add(gene)
    accessions_by_locus, accessions_by_hash = defaultdict(set), defaultdict(set)
    for accession, sequence_hash in records.items():
        if len(loci_by_hash.get(sequence_hash, ())) == 1:
            accessions_by_locus[next(iter(loci_by_hash[sequence_hash]))].add(accession)
        accessions_by_hash[sequence_hash].add(accession)
    exact = defaultdict(set)
    for row in table(protein_hashes, ("gene", "protein_sha256")):
        exact[row["gene"]].update(accessions_by_hash.get(row["protein_sha256"], ()))

    rows = {}
    for gene, gene_names in symbols.items():
        loci = {next(iter(names[name])) for name in gene_names
                if len(clusters_by_name[name]) == 1 and len(names.get(name, ())) == 1}
        locus = next(iter(loci)) if len(loci) == 1 else ""
        candidates = accessions_by_locus.get(locus, set())
        status, method, accession = "unresolved", "", ""
        if len(loci) > 1 or len(candidates) > 1:
            status = "ambiguous_name"
        elif candidates:
            candidate = next(iter(candidates))
            if exact[gene] and exact[gene] != {candidate}:
                status = "name_sequence_conflict"
            else:
                status, method, accession = "resolved", "unique_gene_name", candidate
        elif locus:
            status = "locus_outside_study"
        elif len(exact[gene]) == 1:
            accession = next(iter(exact[gene]))
            status, method = "resolved", "exact_protein_fallback"
        elif len(exact[gene]) > 1:
            status = "ambiguous_protein"
        elif any(len(clusters_by_name[name]) > 1 or len(names.get(name, ())) > 1 for name in gene_names):
            status = "ambiguous_name"
        elif not gene_names:
            status = "no_gene_name"
        rows[gene] = dict(gene=gene, gene_symbols="|".join(sorted(gene_names)), reference_locus=locus,
                          study_accession=accession, mapping_method=method, status=status)
    assigned = Counter(row["study_accession"] for row in rows.values() if row["study_accession"])
    for row in rows.values():
        if assigned[row["study_accession"]] > 1:
            row.update(study_accession="", mapping_method="", status="reference_shared_by_clusters")
    return rows


def validate_mrsa252(run, stage, panaroo, source_manifest):
    sources = source_manifest.parent
    workbook, features, proteins = [sources / name for name in SOURCE_FILES]
    accessions, baits, published = published_pairs(workbook)
    records = study_proteins(proteins, accessions)
    pairs, _ = panel(run, include_unmatched=True)
    crosswalk = map_genes(panaroo, run / "prepare/gene_protein_hashes.tsv", features, records)
    panel_genes = {pair[f"gene_{side}"] for pair in pairs.values() for side in "ab"}
    write_table(stage / "gene_name_crosswalk.tsv", ("gene", "gene_symbols", "reference_locus", "study_accession",
                                                 "mapping_method", "status"),
                (crosswalk[gene] for gene in sorted(panel_genes)))
    coverage = {}
    for pid, pair in sorted(pairs.items()):
        a, b = (crosswalk[pair[f"gene_{side}"]]["study_accession"] for side in "ab")
        mapped = bool(a and b and a != b)
        eligible = mapped and (a in baits or b in baits)
        reported = eligible and pair_key(a, b) in published
        coverage[pid] = dict(pair_id=pid, gene_a=pair["gene_a"], gene_b=pair["gene_b"], study_accession_a=a,
                             study_accession_b=b, both_mapped=int(mapped), study_eligible=int(eligible),
                             reported_co_complex=int(reported), pmid=PMID if reported else "")
    write_table(stage / "pair_coverage.tsv", tuple(next(iter(coverage.values()))), coverage.values())
    matched = list(table(run / "prepare/matched_sets.tsv", ("set_id", "arm", "pair_id")))
    cases = {row["pair_id"] for row in matched if row["arm"] == "case"}
    controls = {row["pair_id"] for row in matched if row["arm"] == "control"}
    reported = {pid for pid, row in coverage.items() if row["reported_co_complex"]}
    eligible = {pid for pid, row in coverage.items() if row["study_eligible"]}
    both_mapped = {pid for pid, row in coverage.items() if row["both_mapped"]}
    by_group = {name: dict(pairs=len(ids), both_mapped=len(ids & both_mapped), study_eligible=len(ids & eligible),
                           reported_co_complex=len(ids & reported))
                for name, ids in (("all_cases", coverage.keys()-controls), ("matched_cases", cases),
                                  ("matched_controls", controls), ("unmatched_cases", coverage.keys()-cases-controls))}
    result = matched_analysis(matched, reported, eligible, set())
    write_table(stage / "enrichment.tsv", tuple(result), (result,))
    methods = Counter(crosswalk[gene]["mapping_method"] for gene in panel_genes)
    summary = dict(pmid=PMID, reference=REFERENCE, evidence="gene_pair_co_complex", study_baits=len(baits),
                   unique_name_clusters=methods["unique_gene_name"], exact_fallback_clusters=methods["exact_protein_fallback"],
                   by_group=by_group, matched_sets_eligible=result["case_pairs"], informative_sets=result["informative_sets"])
    save_json(stage / "coverage_summary.json", summary)
    print(json.dumps(summary, indent=2))
