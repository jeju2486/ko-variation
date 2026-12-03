"""Compare external STRING gene-pair support within prepared KOVAR matched sets."""
from collections import Counter, defaultdict
from datetime import datetime, timezone
import gzip
import json
import tempfile
from pathlib import Path

from Bio import SeqIO

from ko_variation.discovery_store import digest
from .saureus_validation_evidence import matched_analysis, pair_groups, prepared_pairs, public_download
from .saureus_validation_pool import (gene_symbols, pair_key, panaroo_gene_symbols, protein_hash,
                                      save_json, table, write_table)


RELEASE = "12.5"
TAXID = "93061"
MIN_SCORE = 400
DOWNLOAD = "https://stringdb-downloads.org/download/"
FILES = {kind: f"{TAXID}.protein.{kind}.v{RELEASE}.{extension}.gz" for kind, extension in
         (("sequences", "fa"), ("aliases", "txt"), ("links.full", "txt"))}
CHANNELS = ("neighborhood", "neighborhood_transferred", "fusion", "cooccurence", "homology",
            "coexpression", "coexpression_transferred", "experiments", "experiments_transferred",
            "database", "database_transferred", "textmining", "textmining_transferred", "combined_score")
NATIVE = ("experiments", "database")
NAME_SOURCES = {"UniProt_GN_Name", "UniProt_GN_Synonyms", "UniProt_GN_OrderedLocusNames", "RefSeq_locus"}
MAPPING_FIELDS = ("gene", "gene_symbols", "string_protein", "mapping_method", "status")
PAIR_FIELDS = ("pair_id", "gene_a", "gene_b", "unitig_a", "unitig_b", "class_a", "class_b",
               "string_protein_a", "string_protein_b", "both_mapped", "native_support",
               "other_native_links_a", "other_native_links_b", *CHANNELS)


def string_sources(folder):
    folder.mkdir(parents=True, exist_ok=True)
    manifest = folder / "source_manifest.json"
    if manifest.is_file():
        recorded = json.loads(manifest.read_text(encoding="utf-8"))
        if recorded["release"] != RELEASE or recorded["taxid"] != TAXID:
            raise ValueError("The frozen STRING sources are for a different release or taxon")
        for name in FILES.values():
            path = folder / name
            if not path.is_file() or digest(path) != recorded["files"][name]["sha256"]:
                raise ValueError(f"Frozen STRING file changed or is missing: {path}")
        return manifest

    files = {}
    for kind, name in FILES.items():
        path = folder / name
        url = f"{DOWNLOAD}protein.{kind}.v{RELEASE}/{name}"
        origin = "existing_file"
        if not path.is_file():
            with tempfile.TemporaryDirectory(prefix=".download-string-", dir=folder) as temp:
                staged = Path(temp) / name
                try:
                    staged.write_bytes(public_download(url)[0])
                except OSError as error:
                    raise ValueError(f"Could not download STRING {name}: {error}. Place it in {folder} and retry.") from error
                verify_source(staged, kind)
                staged.replace(path)
                origin = "downloaded"
        else:
            verify_source(path, kind)
        files[name] = dict(url=url, origin=origin, sha256=digest(path))
    save_json(manifest, dict(release=RELEASE, taxid=TAXID, frozen_utc=datetime.now(timezone.utc).isoformat(),
                             files=files))
    return manifest


def verify_source(path, kind):
    try:
        with gzip.open(path, "rt", encoding="utf-8") as stream:
            header = stream.readline().strip()
            fields = header.split()
            if kind == "sequences":
                valid = header.startswith(f">{TAXID}.")
            elif kind == "aliases":
                valid = fields == ["#string_protein_id", "alias", "source"]
            else:
                valid = fields[:2] == ["protein1", "protein2"] and set(CHANNELS) <= set(fields)
            if not valid:
                raise ValueError(f"Unexpected STRING {kind} format: {path}")
            while stream.read(1024 * 1024):
                pass
    except EOFError as error:
        raise ValueError(f"Incomplete gzip file: {path}") from error


def protein_mappings(panaroo, hashes, fasta, aliases):
    by_hash, by_name = defaultdict(set), defaultdict(set)
    proteins = set()
    with gzip.open(fasta, "rt", encoding="utf-8") as stream:
        for record in SeqIO.parse(stream, "fasta"):
            if not record.id.startswith(TAXID + ".") or record.id in proteins or not record.seq:
                raise ValueError(f"Unexpected or repeated STRING protein ID: {record.id}")
            proteins.add(record.id)
            by_hash[protein_hash(str(record.seq))].add(record.id)
    if not proteins:
        raise ValueError(f"Empty STRING reference proteome: {fasta}")
    for row in table(aliases, ("#string_protein_id", "alias", "source")):
        protein = row["#string_protein_id"]
        if protein not in proteins:
            raise ValueError(f"STRING alias refers to a protein outside the frozen reference: {protein}")
        if NAME_SOURCES.intersection(row["source"].split()):
            for name in gene_symbols(row["alias"]):
                by_name[name].add(protein)

    symbols = panaroo_gene_symbols(panaroo)
    name_use = Counter(name for names in symbols.values() for name in names)
    exact = defaultdict(set)
    for row in table(hashes, ("gene", "protein_sha256")):
        exact[row["gene"]].update(by_hash.get(row["protein_sha256"], ()))
    mapping = {}
    for gene, names in symbols.items():
        named = {next(iter(by_name[name])) for name in names if name_use[name] == 1 and len(by_name.get(name, ())) == 1}
        matched = exact[gene]
        candidates = (matched & named) if matched and named else (matched or named)
        protein, method, status = "", "", "unresolved"
        if len(candidates) == 1:
            protein = next(iter(candidates))
            method = "exact_protein" if matched else "unique_annotated_name"
            status = "resolved"
        elif matched and named and not candidates:
            status = "name_sequence_conflict"
        elif candidates or any(name_use[name] > 1 or len(by_name.get(name, ())) > 1 for name in names):
            status = "ambiguous_mapping"
        mapping[gene] = dict(gene=gene, gene_symbols="|".join(sorted(names)), string_protein=protein,
                             mapping_method=method, status=status)
    mapped = Counter(row["string_protein"] for row in mapping.values() if row["string_protein"])
    for row in mapping.values():
        if mapped[row["string_protein"]] > 1:
            row.update(string_protein="", mapping_method="", status="reference_shared_by_clusters")
    return mapping, proteins


def string_scores(path, wanted, proteins):
    """Read pair scores and count native support neighbours without double-counting AB/BA."""
    scores, neighbors = {}, defaultdict(set)
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        fields = stream.readline().split()
        if fields[:2] != ["protein1", "protein2"] or not set(CHANNELS) <= set(fields):
            raise ValueError(f"Expected STRING full score columns in {path}")
        positions = {key: fields.index(key) for key in CHANNELS}
        for number, line in enumerate(stream, 2):
            values = line.split()
            if len(values) != len(fields) or any(p not in proteins for p in values[:2]):
                raise ValueError(f"Unexpected STRING score row at {path}:{number}")
            a, b = values[:2]
            pair = pair_key(a, b)
            if a != b and max(int(values[positions[key]]) for key in NATIVE) >= MIN_SCORE:
                neighbors[a].add(b)
                neighbors[b].add(a)
            if pair in wanted:
                channels = {key: int(values[pos]) for key, pos in positions.items()}
                if any(not 0 <= score <= 1000 for score in channels.values()):
                    raise ValueError(f"STRING score out of range at {path}:{number}")
                if scores.setdefault(pair, channels) != channels:
                    raise ValueError(f"Conflicting STRING rows for {a} and {b}")
    return scores, neighbors


def validate_string(run, stage, panaroo, source_manifest):
    files = {kind: source_manifest.parent / name for kind, name in FILES.items()}
    pairs = prepared_pairs(run, include_unmatched=True)
    mapping, proteins = protein_mappings(panaroo, run / "prepare/gene_protein_hashes.tsv", files["sequences"],
                                        files["aliases"])
    genes = {pair[f"gene_{side}"] for pair in pairs.values() for side in "ab"}
    write_table(stage / "identifier_crosswalk.tsv", MAPPING_FIELDS, (mapping[g] for g in sorted(genes)))
    endpoints = {pid: tuple(mapping[pair[f"gene_{side}"]]["string_protein"] for side in "ab")
                 for pid, pair in pairs.items()}
    searchable = {pid for pid, (a, b) in endpoints.items() if a and b and a != b}
    scores, neighbors = string_scores(files["links.full"], {pair_key(*endpoints[p]) for p in searchable}, proteins)
    zero_channels = dict.fromkeys(CHANNELS, 0)
    evidence = {pid: scores.get(pair_key(*endpoints[pid]), zero_channels) for pid in searchable}
    qualifying = {pid for pid, channels in evidence.items() if max(channels[k] for k in NATIVE) >= MIN_SCORE}
    output = []
    for pid, pair in sorted(pairs.items()):
        a, b = endpoints[pid]
        row = {field: pair.get(field, "") for field in PAIR_FIELDS[:7]}
        row.update(string_protein_a=a, string_protein_b=b, both_mapped=int(pid in searchable),
                   native_support=int(pid in qualifying) if pid in searchable else "",
                   other_native_links_a=len(neighbors[a] - {b}) if a else "",
                   other_native_links_b=len(neighbors[b] - {a}) if b else "")
        output.append(row | evidence.get(pid, {}))
    write_table(stage / "pair_coverage.tsv", PAIR_FIELDS, output)

    matched = list(table(run / "prepare/matched_sets.tsv", ("set_id", "arm", "pair_id")))
    result = matched_analysis(matched, qualifying, searchable, set())
    write_table(stage / "enrichment.tsv", tuple(result), (result,))
    strata = defaultdict(list)
    for row in matched:
        strata[row["set_id"]].append(row)
    comparable = [row for members in strata.values() if all(r["pair_id"] in searchable for r in members) for row in members]
    channels = {"native_experiments": ("experiments",), "native_curated": ("database",),
                "native_primary": NATIVE, "transferred": ("experiments_transferred", "database_transferred"),
                "combined_exploratory": ("combined_score",)}
    channel_rows = []
    for name, keys in channels.items():
        hits = Counter(r["arm"] for r in comparable if max(evidence[r["pair_id"]][k] for k in keys) >= MIN_SCORE)
        channel_rows.append(dict(channel=name, case_pairs=result["case_pairs"], control_pairs=result["control_pairs"],
                                 supported_cases=hits["case"], supported_controls=hits["control"]))
    write_table(stage / "channel_summary.tsv", tuple(channel_rows[0]), channel_rows)

    groups = {group: dict(pairs=len(ids), both_mapped=len(ids & searchable), native_supported=len(ids & qualifying))
              for group, ids in pair_groups(pairs, matched).items()}
    summary = dict(release=RELEASE, taxid=TAXID, score_threshold=MIN_SCORE, primary_channels=NATIVE,
                   evidence_level="gene_pair_functional_association",
                   mapping_methods=Counter(mapping[g]["mapping_method"] or "unmapped" for g in genes),
                   by_group=groups, matched_sets_total=len(strata), matched_sets_assessable=result["case_pairs"],
                   informative_sets=result["informative_sets"], enrichment_status=result["status"])
    save_json(stage / "coverage_summary.json", summary)
    print(json.dumps(summary, indent=2))
