"""Join frozen experimental evidence and estimate matched recovery."""
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
import math
import re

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


def panel(run):
    prepared = run / "prepare"
    with (prepared / "unitig_map.json").open(encoding="utf-8") as stream:
        loci = json.load(stream)
    pairs = unique(table(prepared / "cases.tsv", ("pair_id", "gene_a", "gene_b",
                                                "unitig_a", "unitig_b")), "pair_id")
    for row in table(prepared / "matched_sets.tsv", ("pair_id", "arm")):
        old = pairs.setdefault(row["pair_id"], row)
        if (old["gene_a"], old["gene_b"]) != (row["gene_a"], row["gene_b"]):
            raise ValueError(f"Conflicting gene assignment for {row['pair_id']}")
    return pairs, loci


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
    return {(r["gene_a"], r["gene_b"]): pid for pid, r in pairs.items()}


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


def uniprot(field):
    return set(re.findall(r"(?:^|\|)uniprotkb:([A-Z0-9]+(?:-\d+)?)(?=$|[|(\s])", field, flags=re.I))


def uniprot_sequence_mappings(path, gene_hashes, taxids):
    if path is None:
        return
    genes = defaultdict(set)
    for row in table(gene_hashes, ("gene", "protein_sha256")):
        genes[row["protein_sha256"]].add(row["gene"])
    for row in table(path, ("Entry", "Sequence", "Organism (ID)")):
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
    pairs, _ = panel(run)
    lookup = as_pair_lookup(pairs)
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
    if args.intact_review is None:
        write_table(stage / "intact_review_template.tsv", ("hit_id", "status", "notes"),
                    (dict(hit_id=hid, status="", notes="") for hid, row in sorted(hits.items()) if row["eligible"]))
        if any(row["eligible"] for row in hits.values()):
            print(f"Review eligible IntAct hits in {stage / 'intact_hits.tsv'} and rerun with --intact-review.")
            return False
    rows = confirmed_intact(hits, args.intact_review) if args.intact_review else []
    rows += exact_mutation_evidence(args.intact_mutations, lookup, pairs, id_gene,
                                    run / "prepare/unitig_sequence_support.tsv.gz")
    rows.extend(table(run / "evidence/regulatory_evidence.tsv", EVIDENCE_FIELDS))
    write_table(stage / "evidence_ledger.tsv", EVIDENCE_FIELDS, rows)
    hits_by_pair = defaultdict(list)
    for row in rows:
        hits_by_pair[row["pair_id"]].append(row)
    searchable, ambiguous = set(), set()
    pair_rows = []
    for pid, pair in pairs.items():
        reviewed = hits_by_pair[pid]
        positive = any(int(row["gene_pair"]) for row in reviewed)
        if all(ids_by_gene.get(pair[field]) for field in ("gene_a", "gene_b")):
            searchable.add(pid)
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
    matched = list(table(run / "prepare/matched_sets.tsv", ("set_id", "arm", "pair_id")))
    supported_by = {r["pair_id"]: set(filter(None, r["publications"].split("|"))) for r in pair_rows}
    result = matched_analysis(matched, {pid for pid, refs in supported_by.items() if refs}, searchable, ambiguous)
    matched_ids = {r["pair_id"] for r in matched}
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
    inputs = [args.intact_mitab, run / "evidence/source_manifest.json"]
    inputs.extend(p for p in (args.intact_mutations, args.intact_review, args.accessions,
                              args.uniprot_proteome) if p)
    save_json(stage / "source_manifest.json", dict(intact_release=args.intact_release, taxids=args.taxids,
              sources=[dict(path=str(p), sha256=digest(p)) for p in inputs]))
    return True
