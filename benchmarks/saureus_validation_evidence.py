"""Join frozen experimental evidence and estimate matched recovery."""
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import gzip
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
import re
import tempfile
import time
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import urlopen

from scipy.optimize import brentq
from scipy.special import expit

from ko_variation.discovery_store import digest
from .saureus_validation_pool import pair_key, save_json, table, unique, write_table


EVIDENCE_FIELDS = ("pair_id", "source", "record_id", "pmid", "assay", "status", "gene_pair",
                   "exact_coding_allele", "exact_intergenic_site", "variant_effect", "notes")
REG_FIELDS = ("source", "record_id", "regulator", "target", "pmid", "assay", "status",
              "reference", "contig", "site_start", "site_end", "compared_variant_position", "notes")
MUTATION_FIELDS = ("record_id", "pmid", "mutated_accession", "partner_accession", "assay",
                   "hgvs", "tested_molecule", "tested_sequence_sha256", "status", "effect", "notes")
ACT_FIELDS = ("hit_id", "pair_id", "accessions_a", "accessions_b", "pmid", "interactor_taxids",
              "assay", "interaction_type", "expansion", "negative", "record_id", "eligible")
PDB_FIELDS = ("hit_id", "pair_id", "record_id", "chains_a", "chains_b", "accessions_a", "accessions_b", "url")
PDB_REVIEW_FIELDS = ("hit_id", "status", "assembly_id", "chain_a", "chain_b", "pmid", "assay", "notes")


def prepared_pairs(run, *, include_unmatched=False):
    prepared = run / "prepare"
    pairs = unique(table(prepared / "matched_sets.tsv", ("pair_id", "gene_a", "gene_b",
                                                        "unitig_a", "unitig_b", "set_id", "arm")), "pair_id")
    if include_unmatched:
        cases = unique(table(prepared / "cases.tsv", ("pair_id", "gene_a", "gene_b", "unitig_a", "unitig_b")),
                       "pair_id")
        pairs = cases | pairs
    if not pairs:
        raise ValueError("The prepared panel has no pairs in the requested scope")
    return pairs


def panel(run, *, include_unmatched=False):
    pairs = prepared_pairs(run, include_unmatched=include_unmatched)
    loci = json.loads((run / "prepare/unitig_map.json").read_text(encoding="utf-8"))
    return pairs, loci


def pair_groups(pairs, matched):
    cases = {row["pair_id"] for row in matched if row["arm"] == "case"}
    controls = {row["pair_id"] for row in matched if row["arm"] == "control"}
    return {"all_cases": pairs.keys() - controls, "matched_cases": cases,
            "matched_controls": controls, "unmatched_cases": pairs.keys() - cases - controls}


def publication(value):
    p = value.removeprefix("pubmed:").removeprefix("PMID:")
    if not p.isdigit() or int(p) <= 0:
        raise ValueError(f"An experiment requires a valid PMID: {value!r}")
    return str(int(p))


def evidence(pid, source, row, *, gene_pair=False, allele=False, site=False, effect=""):
    return dict(pair_id=pid, source=source, record_id=row["record_id"], pmid=row.get("pmid", ""),
                assay=row.get("assay", ""), status=row.get("status", ""),
                gene_pair=int(gene_pair), exact_coding_allele=int(allele),
                exact_intergenic_site=int(site), variant_effect=effect, notes=row.get("notes", ""))


def as_pair_lookup(pairs):
    return {pair_key(r["gene_a"], r["gene_b"]): pid for pid, r in pairs.items()}


def score_evidence(args, run, stage):
    pairs, loci = panel(run)
    lookup = as_pair_lookup(pairs)
    records = []
    for row in table(args.regulatory_evidence, REG_FIELDS):
        source, status = row["source"], row["status"]
        if source not in ("CollecTF", "AureoWiki") or status not in (
                "target_experiment", "binding_only", "rejected", "uncertain"):
            raise ValueError(f"Invalid regulatory source or decision on row {row['record_id']}")
        pid = lookup.get(pair_key(row["regulator"], row["target"]))
        if pid is None:
            continue
        if not row["record_id"] or not row["notes"]:
            raise ValueError(f"Record ID and rationale required for {pid}")
        if status in {"target_experiment", "binding_only"}:
            row["pmid"] = publication(row["pmid"])
            if not row["assay"]:
                raise ValueError(f"Missing regulatory assay for {row['record_id']}")
        pair = pairs[pid]
        by_gene = {pair[f"gene_{side}"]: loci[pair[f"unitig_{side}"]] for side in ("a", "b")}
        target = by_gene[row["target"]]["target"]
        regulator_is_coding = by_gene[row["regulator"]]["unitig_class"] in {"coding_allele", "gene_carriage"}
        site = False
        if target and regulator_is_coding and status in {"target_experiment", "binding_only"}:
            site = (row["reference"] == target["reference"] and row["contig"] == target["contig"]
                    and bool(row["site_start"] and row["site_end"])
                    and 0 < int(row["site_start"]) <= int(target["variant_position"]) <= int(row["site_end"]))
        effect = ""
        if row["compared_variant_position"]:
            if not site or int(row["compared_variant_position"]) != int(target["variant_position"]):
                raise ValueError(f"Compared variant disagrees with mapped site for {row['record_id']}")
            effect = "tested_intergenic_effect"
        records.append(evidence(pid, source, row, gene_pair=status == "target_experiment" and regulator_is_coding,
                                site=site, effect=effect))
    write_table(stage / "regulatory_evidence.tsv", EVIDENCE_FIELDS, records)
    save_json(stage / "source_manifest.json", dict(
        regulatory_tsv=dict(path=str(args.regulatory_evidence), sha256=digest(args.regulatory_evidence)),
        releases=args.regulatory_release, rows=len(records)))


UNIPROT_TSV_COLUMNS = ("Entry", "Sequence", "Organism (ID)")
UNIPROT_API = "https://rest.uniprot.org/uniprotkb/"
INTACT_QUERY = "https://www.ebi.ac.uk/Tools/webservices/psicquic/intact/webservices/current/search/query/"
PDB_SIFTS_URL = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv/pdb_chain_uniprot.tsv.gz"
EUROPE_PMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
LITERATURE_ALIAS_COLUMNS = ("gene", "alias", "provenance")


def public_download(url):
    with urlopen(url, timeout=90) as response:
        return response.read(), response.headers


def literature_terms(values):
    terms = {}
    for value in values:
        for term in re.split(r"[;|]|~~~", value):
            term = " ".join(term.split())
            if (re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9 ()_./-]{1,79}", term)
                    and any(char.isalpha() for char in term)
                    and not re.fullmatch(r"group_\d+", term, flags=re.I)):
                terms.setdefault(term.casefold(), term)
    return sorted(terms.values(), key=str.casefold)


def literature_query(terms_a, terms_b):
    if not terms_a or not terms_b:
        return ""
    left, right = (set(term.casefold() for term in terms) for terms in (terms_a, terms_b))
    # A shared symbol cannot distinguish two endpoint identities in a search.
    blocks = [" OR ".join(f'"{term}"' for term in terms if term.casefold() not in left & right)
              for terms in (terms_a, terms_b)]
    if not all(blocks):
        return ""
    return ('("Staphylococcus aureus" OR "S. aureus") AND '
            + " AND ".join(f"({block})" for block in blocks) + " AND SRC:MED")


def europe_pmc_snapshot(url, ceiling, snapshots, path):
    if url not in snapshots:
        for attempt in range(3):
            try:
                raw, _ = public_download(url)
                break
            except HTTPError as error:
                if attempt == 2 or error.code not in {429, 500, 502, 503, 504}:
                    raise
                time.sleep(2 ** attempt)
        response = json.loads(raw)
        count = int(response["hitCount"])
        results = response["resultList"]["result"]
        if count < 0 or len(results) != min(count, ceiling) or any(
                row.get("source") != "MED" or not str(row.get("pmid", "")).isdigit() for row in results):
            raise ValueError("Europe PMC returned an incomplete or unexpected publication search response")
        snapshots[url] = dict(retrieved_utc=datetime.now(timezone.utc).isoformat(), hit_count=count,
                              api_version=response.get("version", ""), results=results)
        save_json(path, snapshots)
    return snapshots[url]


def search_literature(args, run, stage):
    pairs = prepared_pairs(run)
    additions = defaultdict(list)
    if args.aliases:
        for row in table(args.aliases, LITERATURE_ALIAS_COLUMNS):
            if not row["gene"] or not row["alias"] or not row["provenance"]:
                raise ValueError("Provide gene, alias and provenance for each reviewed alias")
            additions[row["gene"]].append(row["alias"])

    coverage_path = run / "intact/intact_pair_coverage.tsv"
    coverage = {}
    if coverage_path.is_file():
        coverage = unique(table(coverage_path, ("pair_id", "accessions_a", "accessions_b")), "pair_id")
    snapshots_path = stage / "search_snapshot.json"
    snapshots = json.loads(snapshots_path.read_text(encoding="utf-8")) if snapshots_path.is_file() else {}
    searches, papers = [], []
    for pid, pair in sorted(pairs.items()):
        terms = []
        entry = coverage.get(pid, {})
        for side in ("a", "b"):
            gene = pair[f"gene_{side}"]
            accessions = entry.get(f"accessions_{side}", "") if entry.get(f"gene_{side}") == gene else ""
            terms.append(literature_terms([gene, pair.get(f"label_{side}", ""), accessions, *additions[gene]]))
        query = literature_query(*terms)
        search = dict(pair_id=pid, gene_a=pair["gene_a"], gene_b=pair["gene_b"],
                      terms_a="|".join(terms[0]), terms_b="|".join(terms[1]), query=query,
                      status="missing_distinguishing_terms", hit_count="", papers_queued=0,
                      retrieved_utc="")
        if query:
            url = EUROPE_PMC_SEARCH + "?" + urlencode(dict(query=query, format="json",
                                                           resultType="lite", pageSize=args.max_hits))
            result = europe_pmc_snapshot(url, args.max_hits, snapshots, snapshots_path)
            count = result["hit_count"]
            records = {str(row["pmid"]): row for row in result["results"]}
            search.update(status="truncated" if count > args.max_hits else "complete",
                          hit_count=count, papers_queued=len(records), retrieved_utc=result["retrieved_utc"])
            papers.extend(dict(pair_id=pid, pmid=pmid, title=row.get("title", ""),
                              journal=row.get("journalTitle", ""), year=row.get("pubYear", ""),
                              url=f"https://europepmc.org/article/MED/{pmid}",
                              status="", assay="", notes="")
                          for pmid, row in records.items())
        searches.append(search)
    write_table(stage / "pair_search.tsv", tuple(searches[0]), searches)
    write_table(stage / "candidate_papers.tsv", ("pair_id", "pmid", "title", "journal", "year", "url",
                                                "status", "assay", "notes"), papers)
    complete = {row["pair_id"] for row in searches if row["status"] == "complete"}
    sets = defaultdict(set)
    for pid, pair in pairs.items():
        sets[pair["set_id"]].add(pid)
    result = dict(matched_pairs=len(pairs), matched_sets=len(sets),
                  complete_pair_searches=len(complete),
                  sets_with_complete_searches=sum(ids <= complete for ids in sets.values()),
                  pairs_with_candidate_papers=sum(row["papers_queued"] > 0 for row in searches),
                  candidate_pair_paper_rows=len(papers),
                  distinct_candidate_papers=len({row["pmid"] for row in papers}),
                  truncated_pair_searches=sum(row["status"] == "truncated" for row in searches),
                  pairs_missing_search_terms=sum(row["status"] == "missing_distinguishing_terms" for row in searches))
    save_json(stage / "search_summary.json", result)
    print(json.dumps(result, indent=2))
    print(f"Blinded literature review files: {stage}")


def write_uniprot_snapshot(path):
    fields = dict(query="taxonomy_id:1280", format="tsv", fields="accession,sequence,organism_id")
    url = UNIPROT_API + "stream?" + urlencode(fields | {"compressed": "true"})
    try:
        raw, headers = public_download(url)
        if not raw.startswith(b"\x1f\x8b"):
            raise ValueError("Expected a gzip-compressed UniProt TSV response")
        path.write_bytes(raw)
        return url, headers.get("X-UniProt-Release")
    except HTTPError as error:
        if error.code not in {429, 502, 503, 504}:
            raise

    # The stream can be saturated. Follow UniProt's own cursor URL and
    # verify the total count, format and database release on every page.
    url = UNIPROT_API + "search?" + urlencode(fields | {"size": 500})
    cursor = url
    release = expected = None
    seen = 0
    with gzip.open(path, "wt", encoding="utf-8", newline="") as stream:
        while cursor:
            page, headers = public_download(cursor)
            lines = page.decode("utf-8-sig").splitlines()
            if not lines or tuple(lines[0].split("\t")) != UNIPROT_TSV_COLUMNS or len(lines) == 1:
                raise ValueError("UniProt returned an empty or malformed TSV page")
            page_release = headers.get("X-UniProt-Release")
            page_total = int(headers.get("X-Total-Results", "0"))
            if release is None:
                release, expected = page_release, page_total
                stream.write(lines[0] + "\n")
            if not release or page_release != release or page_total != expected:
                raise ValueError("UniProt release or result count changed during the snapshot")
            stream.writelines(line + "\n" for line in lines[1:])
            seen += len(lines) - 1
            next_page = re.search(r'<([^>]+)>;\s*rel="next"', headers.get("Link", ""))
            cursor = next_page[1] if next_page else None
        if seen != expected:
            raise ValueError(f"UniProt snapshot is incomplete ({seen} of {expected} entries)")
    return url, release


def download_intact_sources(folder):
    """Freeze species-level public snapshots without sending pilot proteins."""
    folder.mkdir(parents=True, exist_ok=True)
    manifest = folder / "source_manifest.json"
    uniprot_path = folder / "saureus_uniprot.tsv.gz"
    intact_path = folder / "intact.mitab.gz"
    if manifest.is_file():
        metadata = json.loads(manifest.read_text(encoding="utf-8"))
        for path in (uniprot_path, intact_path):
            if not path.is_file() or digest(path) != metadata["sha256"][path.name]:
                raise ValueError(f"Frozen evidence source changed or is missing: {path}")
        return uniprot_path, intact_path, metadata

    with tempfile.TemporaryDirectory(prefix=".download-", dir=folder) as scratch:
        uniprot_temp = Path(scratch) / uniprot_path.name
        intact_temp = Path(scratch) / intact_path.name
        uniprot_url, uniprot_release = write_uniprot_snapshot(uniprot_temp)
        taxids, n_proteins = {"1280"}, 0
        for row in table(uniprot_temp, UNIPROT_TSV_COLUMNS):
            taxid = row["Organism (ID)"]
            if not taxid.isdigit() or not row["Entry"] or not row["Sequence"]:
                raise ValueError("Invalid row in the UniProt species snapshot")
            taxids.add(taxid)
            n_proteins += 1
        if not n_proteins:
            raise ValueError("UniProt returned no proteins for the S. aureus species query")

        ordered = sorted(taxids, key=int)
        query = " AND ".join("(" + " OR ".join(f"{field}:{taxid}" for taxid in ordered) + ")"
                             for field in ("taxidA", "taxidB"))
        base = INTACT_QUERY + quote(query, safe="")
        count_raw, _ = public_download(base + "?format=count")
        count = int(count_raw.strip())
        page_size = 500
        with gzip.open(intact_temp, "wt", encoding="utf-8", newline="") as stream:
            for offset in range(0, count, page_size):
                page, _ = public_download(base + "?" + urlencode(dict(
                    format="tab27", firstResult=offset, maxResults=page_size)))
                lines = [line for line in page.decode("utf-8-sig").splitlines()
                         if line.strip() and not line.startswith("#")]
                if len(lines) != min(page_size, count-offset) or any(len(line.split("\t")) < 36 for line in lines):
                    raise ValueError("IntAct snapshot is incomplete or its MITAB format differs from the request")
                stream.writelines(line + "\n" for line in lines)
        retrieved = datetime.now(timezone.utc).isoformat()
        metadata = dict(uniprot_url=uniprot_url, uniprot_release=uniprot_release,
                        uniprot_rows=n_proteins, intact_query=base, intact_rows=count,
                        intact_release=f"IntAct PSICQUIC queried {retrieved}", retrieved_utc=retrieved,
                        taxids=ordered, sha256={path.name: digest(path) for path in (uniprot_temp, intact_temp)})
        uniprot_temp.replace(uniprot_path)
        intact_temp.replace(intact_path)
        save_json(manifest, metadata)
    return uniprot_path, intact_path, metadata


def download_pdb_source(folder):
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "pdb_chain_uniprot.tsv.gz"
    manifest = folder / "pdb_source_manifest.json"
    if manifest.is_file():
        metadata = json.loads(manifest.read_text(encoding="utf-8"))
        if not path.is_file() or digest(path) != metadata["sha256"]:
            raise ValueError(f"Frozen PDBe SIFTS snapshot changed or is missing: {path}")
        return path
    raw, headers = public_download(PDB_SIFTS_URL)
    with tempfile.TemporaryDirectory(prefix=".download-pdb-", dir=folder) as scratch:
        staged = Path(scratch) / path.name
        staged.write_bytes(raw)
        with gzip.open(staged, "rt", encoding="utf-8") as stream:
            release = stream.readline().strip()
            if not release.startswith("#") or stream.readline().split()[:3] != ["PDB", "CHAIN", "SP_PRIMARY"]:
                raise ValueError("Unexpected PDBe SIFTS chain mapping format")
        staged.replace(path)
    save_json(manifest, dict(url=PDB_SIFTS_URL, release=release, last_modified=headers.get("Last-Modified"),
                             retrieved_utc=datetime.now(timezone.utc).isoformat(), sha256=digest(path)))
    return path


def pdb_hits(path, id_gene, lookup):
    opener = gzip.open if path.suffix == ".gz" else open
    chains_by_entry = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader((line for line in stream if line.strip() and not line.startswith("#")), delimiter="\t")
        if not rows.fieldnames or not {"PDB", "CHAIN", "SP_PRIMARY"}.issubset(rows.fieldnames):
            raise ValueError(f"Expected SIFTS PDB, CHAIN and SP_PRIMARY columns in {path}")
        for row in rows:
            accession = (row["SP_PRIMARY"] or "").strip().upper()
            if (gene := id_gene.get(accession)) is None:
                continue
            entry, chain = ((row[field] or "").strip() for field in ("PDB", "CHAIN"))
            if not re.fullmatch(r"(?:[0-9][a-z0-9]{3}|pdb_[a-z0-9]{8})", entry.lower()) or not chain:
                raise ValueError(f"Invalid SIFTS entry or chain in {path}: {entry!r}, {chain!r}")
            chains_by_entry[entry.upper()][gene][chain].add(accession)
    hits = {}
    for entry, genes in sorted(chains_by_entry.items()):
        for a, b in combinations(sorted(genes), 2):
            pid = lookup.get((a, b))
            if not pid or len(genes[a].keys() | genes[b].keys()) < 2:
                continue
            record = dict(pair_id=pid, record_id=entry, chains_a="|".join(sorted(genes[a])),
                          chains_b="|".join(sorted(genes[b])),
                          accessions_a="|".join(sorted(set().union(*genes[a].values()))),
                          accessions_b="|".join(sorted(set().union(*genes[b].values()))),
                          url=f"https://www.rcsb.org/structure/{entry}")
            hid = sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()[:24]
            hits[hid] = dict(hit_id=hid, **record)
    return hits


def confirmed_pdb(hits, path):
    review = unique(table(path, PDB_REVIEW_FIELDS), "hit_id")
    if extra := review.keys() - hits.keys():
        raise ValueError(f"Review includes a stale PDB hit ID: {min(extra)}")
    if missing := hits.keys() - review.keys():
        raise ValueError(f"{len(missing)} PDB hits need review; first missing ID {min(missing)}")
    rows = []
    for hid, hit in sorted(hits.items()):
        row = review[hid]
        status = row["status"]
        if status not in {"pair_experiment", "rejected", "uncertain"} or not row["notes"].strip():
            raise ValueError(f"Missing or invalid decision for PDB hit {hid}")
        if status == "pair_experiment":
            row["pmid"] = publication(row["pmid"])
            if (not re.fullmatch(r"[1-9]\d*", row["assembly_id"]) or not row["assay"].strip()
                    or row["chain_a"] == row["chain_b"] or row["chain_a"] not in hit["chains_a"].split("|")
                    or row["chain_b"] not in hit["chains_b"].split("|")):
                raise ValueError(f"Provide the experimental method and verified assembly and chains for PDB hit {hid}")
            row["notes"] = f"Assembly {row['assembly_id']}, chains {row['chain_a']} and {row['chain_b']}. {row['notes']}"
        rows.append(evidence(hit["pair_id"], "PDB", hit | row, gene_pair=status == "pair_experiment"))
    return rows


def uniprot(field):
    return set(re.findall(r"(?:^|\|)uniprotkb:([A-Z0-9]+(?:-\d+)?)(?=$|[|(\s])", field, flags=re.I))


def uniprot_sequence_mappings(path, gene_hashes, taxids):
    if path is None:
        return
    genes = defaultdict(set)
    for row in table(gene_hashes, ("gene", "protein_sha256")):
        genes[row["protein_sha256"]].add(row["gene"])
    for row in table(path, UNIPROT_TSV_COLUMNS):
        if row["Organism (ID)"] in taxids:
            checksum = sha256(row["Sequence"].strip().upper().encode()).hexdigest()
            for gene in sorted(genes[checksum]):
                yield dict(gene=gene, accession=row["Entry"],
                           provenance="Exact full sequence match to frozen UniProt export")


def accession_index(rows):
    genes_by_id = defaultdict(set)
    ids_by_gene = defaultdict(set)
    for row in rows:
        gene, accession = row["gene"], row["accession"].upper()
        if not gene or not re.fullmatch(r"[A-Z0-9]+(?:-\d+)?", accession) or not row["provenance"]:
            raise ValueError(f"Invalid accession mapping {row}")
        genes_by_id[accession].add(gene)
        ids_by_gene[gene].add(accession)
    # Never resolve an accession mapping to multiple clusters by name or ordering.
    conflicts = {accession for accession, mapped in genes_by_id.items() if len(mapped) != 1}
    return ({acc: next(iter(mapped)) for acc, mapped in genes_by_id.items() if acc not in conflicts},
            {gene: ids - conflicts for gene, ids in ids_by_gene.items()})


def mitab_hits(path, id_gene, lookup, taxids):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        hits = {}
        for line, row in enumerate(csv.reader(stream, delimiter="\t"), 1):
            if not row or row[0].startswith("#"):
                continue
            if len(row) < 36:
                raise ValueError(f"{path}:{line} needs MITAB 2.6 or 2.7, including the negative field")
            ids = [{u.upper() for u in uniprot(row[i])} for i in (0, 1)]
            taxa = [set(re.findall(r"(?:^|\|)taxid:(\d+)", row[i])) for i in (9, 10)]
            if not all(ts & taxids for ts in taxa):
                continue
            genes = [{id_gene[u] for u in id_set if u in id_gene} for id_set in ids]
            if any(len(g) != 1 for g in genes):
                continue
            pid = lookup.get(pair_key(*(next(iter(g)) for g in genes)))
            if not pid:
                continue
            pmids = sorted(re.findall(r"(?:^|\|)pubmed:(\d+)", row[8]))
            negative = row[35].strip().lower()
            expansion = row[15].strip()
            if negative not in {"true", "false", "-"}:
                raise ValueError(f"Unexpected MITAB negative-inference field at line {line}")
            for pmid in pmids or [""]:
                record = dict(pair_id=pid, accessions_a="|".join(sorted(ids[0])),
                              accessions_b="|".join(sorted(ids[1])), pmid=pmid,
                              interactor_taxids="|".join(sorted(taxa[0] | taxa[1])),
                              assay=row[6], interaction_type=row[11], expansion=expansion,
                              negative=negative, record_id=row[13],
                              eligible=int(bool(pmid) and negative == "false" and expansion in {"-", "", "none"}))
                hid = sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()[:24]
                hits[hid] = dict(hit_id=hid, **record)
        return hits


def confirmed_intact(hits, path):
    review = unique(table(path, ("hit_id", "status", "notes")), "hit_id")
    rows = []
    missing = []
    for hid, hit in sorted(hits.items()):
        row = review.get(hid)
        if hit["eligible"] and not row:
            missing.append(hid)
        if not row:
            continue
        status = row["status"]
        if status not in {"pair_experiment", "rejected", "uncertain"} or not row["notes"]:
            raise ValueError(f"Missing or invalid decision for IntAct hit {hid}")
        if status == "pair_experiment" and not hit["eligible"]:
            raise ValueError(f"Expanded, negative or unpublished IntAct hit cannot count: {hid}")
        rows.append(evidence(hit["pair_id"], "IntAct/IMEx", hit | row, gene_pair=status == "pair_experiment"))
    if missing:
        raise ValueError(f"{len(missing)} eligible IntAct hits need review; first missing ID {missing[0]}")
    if extra := review.keys() - hits.keys():
        raise ValueError(f"Review includes a stale IntAct hit ID: {min(extra)}")
    return rows


def exact_mutation_evidence(path, pair_lookup, pairs, id_gene, sequence_table):
    if path is None:
        return []
    candidates = []
    wanted = set()
    for row in table(path, MUTATION_FIELDS):
        a, b = (id_gene.get(row[k].upper()) for k in ("mutated_accession", "partner_accession"))
        pid = pair_lookup.get(pair_key(a, b)) if a and b else None
        if not pid:
            continue
        row["pmid"] = publication(row["pmid"])
        if not row["assay"] or not row["hgvs"] or not row["notes"] or not row["record_id"]:
            raise ValueError(f"Incomplete IMEx mutation review record for {pid}")
        if row["status"] not in {"pair_experiment", "mutation_only", "rejected", "uncertain"}:
            raise ValueError(f"Unknown mutation evidence status on {row['record_id']}")
        if row["tested_molecule"] not in {"protein", "cds"}:
            raise ValueError(f"Choose protein or CDS state for {row['record_id']}")
        hashed = row["tested_sequence_sha256"].lower()
        if not re.fullmatch(r"[0-9a-f]{64}", hashed):
            raise ValueError(f"Expected reviewed full-sequence SHA-256 for {row['record_id']}")
        pair = pairs[pid]
        side = "a" if pair["gene_a"] == a else "b"
        unitig = pair[f"unitig_{side}"]
        coding = pair[f"class_{side}"] == "coding_allele"
        candidates.append((pid, row, unitig, coding, hashed))
        wanted.add(unitig)
    signatures = defaultdict(set)
    if wanted:
        for row in table(sequence_table, ("unitig", "unitig_present", "protein_sha256", "cds_sha256")):
            if row["unitig"] in wanted:
                for molecule in ("protein", "cds"):
                    signatures[(row["unitig"], molecule, row["unitig_present"])].add(row[f"{molecule}_sha256"])
    result = []
    for pid, row, unitig, coding, hashed in candidates:
        # A protein sequence shared by both unitig states is ambiguous. The
        # reviewed sequence contract also requires a state-specific contrast.
        valid = row["status"] in {"pair_experiment", "mutation_only"}
        molecule = row["tested_molecule"]
        exact = (coding and valid and hashed in signatures[(unitig, molecule, "1")]
                 and hashed not in signatures[(unitig, molecule, "0")])
        result.append(evidence(pid, "IMEx mutation", row, gene_pair=row["status"] == "pair_experiment",
                               allele=exact, effect=row["effect"] if exact else ""))
    return result


def exp_or_none(value):
    return math.exp(value) if -745 < value < 709 else None


def matched_analysis(matched, positives, searchable, ambiguous):
    sets = defaultdict(list)
    for row in matched:
        sets[row["set_id"]].append(row)
    scores, genes, n_case, n_control, y_case, y_control, dropped = [], [], 0, 0, 0, 0, 0
    for members in sets.values():
        if any(row["pair_id"] not in searchable or row["pair_id"] in ambiguous for row in members):
            dropped += 1
            continue
        case = [row for row in members if row["arm"] == "case"]
        control = [row for row in members if row["arm"] == "control"]
        if len(case) != 1 or not control or len(case)+len(control) != len(members):
            raise ValueError("Invalid matched-set composition")
        observed = int(case[0]["pair_id"] in positives)
        control_hits = sum(r["pair_id"] in positives for r in control)
        n_case, n_control = n_case+1, n_control+len(control)
        y_case, y_control = y_case+observed, y_control+control_hits
        k = observed+control_hits
        if 0 < k < len(members):
            scores.append((observed, math.log(k/(len(members)-k))))
            genes.append({r[field] for r in members for field in ("gene_a", "gene_b")})
    output = dict(case_pairs=n_case, control_pairs=n_control, supported_cases=y_case,
                  supported_controls=y_control, case_fraction=y_case/n_case if n_case else None,
                  control_fraction=y_control/n_control if n_control else None,
                  incomplete_sets=dropped, informative_sets=len(scores), odds_ratio=None,
                  ci_low=None, ci_high=None, pass_enrichment=False, status="insufficient_information")
    if not scores or sum(y for y, _ in scores) in (0, len(scores)):
        return output

    def equation(beta):
        return sum(y - expit(offset + beta) for y, offset in scores)

    beta = float(brentq(equation, -60, 60))
    residuals = [float(y - expit(offset + beta)) for y, offset in scores]
    bread = sum(float(p*(1-p)) for _, offset in scores if (p := expit(offset + beta)) > 0)
    # Apply the shared-gene sandwich to matched-set score contributions.
    # Each pair of sets sharing one or more genes contributes exactly once.
    previous = defaultdict(set)
    meat = 0.0
    for i, members in enumerate(genes):
        connected = set().union(*(previous[gene] for gene in members))
        meat += residuals[i] * (residuals[i] + 2*sum(residuals[j] for j in connected))
        for gene in members:
            previous[gene].add(i)
    output["odds_ratio"] = exp_or_none(beta)
    if bread > 0 and meat > 0:
        se = math.sqrt(meat)/bread
        lo, hi = beta-1.959964*se, beta+1.959964*se
        output.update(ci_low=exp_or_none(lo), ci_high=exp_or_none(hi), pass_enrichment=bool(lo > 0),
                      status="estimated")
    else:
        output["status"] = "shared_gene_variance_unestimable"
    return output


def validate_intact(args, run, stage):
    pairs = prepared_pairs(run, include_unmatched=args.protein_only)
    lookup = as_pair_lookup(pairs)
    matched = list(table(run / "prepare/matched_sets.tsv", ("set_id", "arm", "pair_id")))
    groups = pair_groups(pairs, matched)
    matched_ids = groups["matched_cases"] | groups["matched_controls"]
    fields = ("gene", "accession", "provenance")
    taxids = set(args.taxids)
    mappings = list(uniprot_sequence_mappings(args.uniprot_proteome, run / "prepare/gene_protein_hashes.tsv", taxids))
    if args.accessions:
        mappings.extend(table(args.accessions, fields))
    id_gene, ids_by_gene = accession_index(mappings)
    write_table(stage / "accession_crosswalk.tsv", (*fields, "resolved"),
                ({field: row[field] for field in fields} | {"resolved": int(row["accession"].upper() in id_gene)}
                 for row in mappings))
    hits = mitab_hits(args.intact_mitab, id_gene, lookup, taxids)
    write_table(stage / "intact_hits.tsv", ACT_FIELDS, (hits[i] for i in sorted(hits)))
    eligible_hits = Counter(row["pair_id"] for row in hits.values() if row["eligible"])
    structures = pdb_hits(args.pdb_sifts, id_gene, lookup) if args.pdb_sifts else {}
    structure_counts = Counter(row["pair_id"] for row in structures.values())
    if args.pdb_sifts:
        write_table(stage / "pdb_hits.tsv", PDB_FIELDS, structures.values())
    searchable = {pid for pid, pair in pairs.items()
                  if all(ids_by_gene.get(pair[field]) for field in ("gene_a", "gene_b"))}
    sets = defaultdict(set)
    for row in matched:
        sets[row["set_id"]].add(row["pair_id"])
    coverage = [dict(pair_id=pid, gene_a=pair["gene_a"], gene_b=pair["gene_b"],
                     label_a=pair.get("label_a", ""), label_b=pair.get("label_b", ""),
                     accessions_a="|".join(sorted(ids_by_gene.get(pair["gene_a"], ()))),
                     accessions_b="|".join(sorted(ids_by_gene.get(pair["gene_b"], ()))),
                     both_accessions_resolved=int(pid in searchable),
                     eligible_intact_records=eligible_hits[pid], pdb_candidate_entries=structure_counts[pid])
                for pid, pair in sorted(pairs.items())]
    write_table(stage / "intact_pair_coverage.tsv", tuple(coverage[0]), coverage)
    preview = dict(total_pairs_screened=len(pairs), matched_pairs=len(matched_ids), matched_sets=len(sets),
                   both_accessions_resolved=len(searchable),
                   sets_with_all_accessions_resolved=sum(ids <= searchable for ids in sets.values()),
                   pairs_with_eligible_intact_records=len(eligible_hits), eligible_intact_records=sum(eligible_hits.values()),
                   pairs_with_pdb_candidates=len(structure_counts), pdb_candidate_entries=len(structures),
                   by_group={name: dict(pairs=len(ids), accessions_resolved=len(ids & searchable),
                                        accessions_unresolved=len(ids - searchable),
                                        pairs_with_eligible_intact_records=len(ids & eligible_hits.keys()),
                                        pairs_with_pdb_candidates=len(ids & structure_counts.keys()))
                             for name, ids in groups.items()})
    save_json(stage / "preview_summary.json", preview)
    if args.intact_review is None:
        write_table(stage / "intact_review_template.tsv", ("hit_id", "status", "notes"),
                    (dict(hit_id=hid, status="", notes="") for hid, row in sorted(hits.items()) if row["eligible"]))
    if args.pdb_sifts and args.pdb_review is None:
        write_table(stage / "pdb_review_template.tsv", PDB_REVIEW_FIELDS,
                    (dict(hit_id=hid) for hid in sorted(structures)))
    if args.preview or (eligible_hits and not args.intact_review) or (structures and not args.pdb_review):
        print(json.dumps(preview, indent=2))
        print(f"Database review files: {stage}")
        return False
    rows = confirmed_intact(hits, args.intact_review) if args.intact_review else []
    if args.pdb_review:
        rows.extend(confirmed_pdb(structures, args.pdb_review))
    rows += exact_mutation_evidence(args.intact_mutations, lookup, pairs, id_gene,
                                    run / "prepare/unitig_sequence_support.tsv.gz")
    if not args.protein_only:
        rows.extend(table(run / "evidence/regulatory_evidence.tsv", EVIDENCE_FIELDS))
    write_table(stage / "evidence_ledger.tsv", EVIDENCE_FIELDS, rows)
    hits_by_pair = defaultdict(list)
    for row in rows:
        hits_by_pair[row["pair_id"]].append(row)
    ambiguous = set()
    pair_rows = []
    for pid, pair in pairs.items():
        reviewed = hits_by_pair[pid]
        positive = any(int(row["gene_pair"]) for row in reviewed)
        if not positive and any(row["status"] == "uncertain" for row in reviewed):
            ambiguous.add(pid)
        status = "supported" if positive else "ambiguous" if pid in ambiguous else (
            "no_qualifying_evidence" if pid in searchable else "accession_coverage_incomplete")
        pair_rows.append(dict(pair_id=pid, status=status, accession_coverage=int(pid in searchable),
                              gene_pair=int(positive), exact_coding_allele=int(any(
                                  int(row["exact_coding_allele"]) for row in reviewed)),
                              exact_intergenic_site=int(any(int(row["exact_intergenic_site"]) for row in reviewed)),
                              publications="|".join(sorted({r["pmid"] for r in reviewed if int(r["gene_pair"])}))))
    fields = ("pair_id", "status", "accession_coverage", "gene_pair", "exact_coding_allele",
              "exact_intergenic_site", "publications")
    write_table(stage / "pair_evidence.tsv", fields, pair_rows)
    status_by_pair = {r["pair_id"]: r["status"] for r in pair_rows}
    statuses = ("supported", "no_qualifying_evidence", "accession_coverage_incomplete", "ambiguous")
    coverage_rows = []
    for name, ids in groups.items():
        counts = Counter(status_by_pair[pid] for pid in ids)
        coverage_rows.append(dict(group=name, pairs=len(ids), accessions_resolved=len(ids & searchable),
                                  **{status: counts[status] for status in statuses}))
    write_table(stage / "evidence_coverage.tsv", ("group", "pairs", "accessions_resolved", *statuses), coverage_rows)
    supported_by = {r["pair_id"]: set(filter(None, r["publications"].split("|"))) for r in pair_rows}
    result = matched_analysis(matched, {pid for pid, refs in supported_by.items() if refs}, searchable, ambiguous)
    counts = Counter(pmid for pid in matched_ids for pmid in supported_by[pid])
    top = sorted(counts.items(), key=lambda item: (-item[1], item[0]))[:1]
    sensitivity = []
    if top:
        pmid = top[0][0]
        estimate = matched_analysis(matched, {pid for pid, refs in supported_by.items() if refs - {pmid}},
                                    searchable, ambiguous)
        sensitivity.append(dict(excluded_pmid=pmid, **estimate))
    write_table(stage / "enrichment.tsv", tuple(result), (result,))
    write_table(stage / "leave_top_publication_out.tsv", ("excluded_pmid", *result), sensitivity)
    inputs = [args.intact_mitab]
    if not args.protein_only:
        inputs.append(run / "evidence/source_manifest.json")
    if args.pdb:
        inputs.append(run / "evidence_sources/pdb_source_manifest.json")
    inputs.extend(p for p in (args.intact_mutations, args.intact_review, args.accessions,
                              args.uniprot_proteome, args.pdb_sifts, args.pdb_review) if p)
    save_json(stage / "source_manifest.json", dict(intact_release=args.intact_release, taxids=args.taxids,
              protein_only=args.protein_only,
              sources=[dict(path=str(p), sha256=digest(p)) for p in inputs]))
    return True
