"""Rank reviewed housekeeping candidates and export portable AlphaFold 3 jobs."""
from collections import defaultdict
import gzip
import hashlib
import re
import tarfile
from datetime import date

from ko_variation.discovery_store import digest
from .saureus_validation_pool import save_json, table, unique, write_table


SEARCH_FIELDS = ("pair_id", "date", "literature_status", "literature_query", "intact_status",
                 "intact_query", "pdb_status", "pdb_query", "ortholog_precedent", "notes")
RANK_FIELDS = ("rank", "pair_id", "gene_a", "gene_b", "label_a", "label_b", "unitig_a", "unitig_b",
               "class_a", "class_b", "p_value", "status", "isolate", "feature_a", "feature_b",
               "protein_sha256_a", "protein_sha256_b", "search_date", "ortholog_precedent")
JOB_FIELDS = ("job_name", "pair_id", "rank", "gene_a", "gene_b", "unitig_a", "unitig_b",
              "isolate", "feature_a", "feature_b", "protein_sha256_a", "protein_sha256_b",
              "model_seeds", "input_json")
HOUSEKEEPING_FIELDS = ("gene", "function", "compartment", "citation")


def verified_sequences(row):
    protein = row["protein"]
    return (re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+", protein) is not None
            and row["protein_sha256"] == hashlib.sha256(protein.encode()).hexdigest())


def reviewed_housekeeping(path):
    allowed = unique(table(path, HOUSEKEEPING_FIELDS), "gene")
    for gene, row in allowed.items():
        if row["function"] not in {"central_metabolism", "housekeeping_biosynthesis"} or not all(
                (row[x] or "").strip() for x in ("compartment", "citation")):
            raise ValueError(f"Unverified housekeeping entry for {gene}")
    return allowed


def rank_candidates(args, run, stage):
    allowed = reviewed_housekeeping(args.housekeeping)
    proteins = defaultdict(dict)
    for row in table(run / "prepare/same_isolate_proteins.tsv",
                     ("unitig", "isolate", "feature", "protein", "protein_sha256", "cds_sha256")):
        key = row["unitig"]
        if not verified_sequences(row) or row["isolate"] in proteins[key]:
            raise ValueError(f"Invalid or duplicated protein witness for unitig {key}/{row['isolate']}")
        proteins[key][row["isolate"]] = row
    known = {row["pair_id"] for row in table(run / "intact/evidence_ledger.tsv",
                ("pair_id", "source", "gene_pair")) if row["source"] in {"IntAct/IMEx", "IMEx mutation"}
                and row["gene_pair"] == "1"}
    review = unique(table(args.prior_search, SEARCH_FIELDS), "pair_id") if args.prior_search else {}
    rows, selected, to_review = [], [], []
    coding = {"gene_carriage", "coding_allele"}
    pairs = list(table(run / "prepare/cases.tsv", ("pair_id", "gene_a", "gene_b", "p_value")))
    approach = []
    for pair in pairs:
        a, b = pair["gene_a"], pair["gene_b"]
        if a not in allowed or b not in allowed or allowed[a]["compartment"] != allowed[b]["compartment"]:
            continue
        if {pair["class_a"], pair["class_b"]} <= coding:
            # Every row has one unambiguous witness chosen during preparation.
            approach.append(pair)
    approach.sort(key=lambda row: (float(row["p_value"]), row["pair_id"]))
    for rank, pair in enumerate(approach, 1):
        pid = pair["pair_id"]
        row = {field: pair.get(field, "") for field in RANK_FIELDS}
        row["rank"] = rank
        rows.append(row)
        left, right = (proteins[pair[f"unitig_{side}"]] for side in ("a", "b"))
        shared = sorted(s for s in left.keys() & right.keys() if left[s]["feature"] != right[s]["feature"])
        if pid in known:
            row["status"] = "known_interaction"
            continue
        if not shared:
            row["status"] = "no_same_isolate_proteins"
            continue
        # Select the most commonly observed joint protein state, then the
        # lexical isolate ID. The corresponding coding signature is verified.
        joint = defaultdict(list)
        for sample in shared:
            joint[(left[sample]["protein_sha256"], right[sample]["protein_sha256"])].append(sample)
        sample = min(joint.values(), key=lambda isolates: (-len(isolates), isolates[0]))[0]
        row.update(isolate=sample, feature_a=left[sample]["feature"], feature_b=right[sample]["feature"],
                   protein_sha256_a=left[sample]["protein_sha256"], protein_sha256_b=right[sample]["protein_sha256"])
        item = review.get(pid)
        if item:
            try:
                checked = date.fromisoformat(item["date"])
            except ValueError as error:
                raise ValueError(f"Search date must be ISO YYYY-MM-DD for {pid}") from error
            if checked > date.today():
                raise ValueError(f"Search date is in the future for {pid}")
            values = [item[f"{source}_status"] for source in ("literature", "intact", "pdb")]
            if (set(values) - {"no_report", "known_report", "uncertain"} or not item["notes"]
                    or any(not item[f"{source}_query"] for source in ("literature", "intact", "pdb"))
                    or item["ortholog_precedent"] not in {"yes", "no", "uncertain"}):
                raise ValueError(f"Incomplete search review for {pid}")
            row.update(search_date=item["date"], ortholog_precedent=item["ortholog_precedent"])
            if "known_report" in values:
                row["status"] = "known_interaction"
                continue
            if "uncertain" in values or item["ortholog_precedent"] == "uncertain":
                row["status"] = "uncertain_prior_report"
                continue
            row["status"] = "eligible_no_prior_report"
            selected.append(row)
        else:
            row["status"] = "prior_search_required"
            to_review.append(row)

    known_ranks = {r["pair_id"] for r in rows}
    if extra := review.keys() - known_ranks:
        raise ValueError(f"Search review includes a non-candidate pair: {min(extra)}")
    write_table(stage / "candidate_ranking.tsv", RANK_FIELDS, rows)
    template = ("pair_id", "gene_a", "gene_b", "label_a", "label_b", *SEARCH_FIELDS[1:])
    write_table(stage / "prior_search_template.tsv", template,
                ({k: row.get(k, "") if k not in SEARCH_FIELDS[1:] else "" for k in template}
                 for row in to_review))
    if not args.prior_search and to_review:
        print(f"Review prior interactions using {stage / 'prior_search_template.tsv'}; no shortlist is frozen yet.")
        return False
    if to_review and (len(selected) < args.limit or to_review[0]["rank"] < selected[args.limit-1]["rank"]):
        print("Review higher-ranked pairs before freezing the shortlist. See candidate_ranking.tsv.")
        return False
    write_table(stage / "shortlist.tsv", RANK_FIELDS, selected[:args.limit])
    save_json(stage / "source_manifest.json", dict(limit=args.limit,
              housekeeping_sha256=digest(args.housekeeping),
              prior_search_sha256=digest(args.prior_search) if args.prior_search else None,
              ranking="KOVAR certified p value then pair ID among approved, same-compartment housekeeping genes"))
    return True


def positive_seed_list(values):
    if len(values) < 2 or len(set(values)) != len(values) or any(not 1 <= s < 2**31 for s in values):
        raise ValueError("Use at least two distinct positive model seeds below 2^31")
    return values


def job_json(name, left, right, seeds):
    return dict(name=name, modelSeeds=seeds, dialect="alphafold3", version=1,
                sequences=[{"protein": {"id": chain, "sequence": sequence}}
                           for chain, sequence in (("A", left), ("B", right))])


def portable_tar(archive, source, root_name):
    temporary = archive.with_name(archive.name + ".partial")
    with temporary.open("wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as compressed:
        with tarfile.open(fileobj=compressed, mode="w|", format=tarfile.PAX_FORMAT) as tar:
            for path in sorted(source.rglob("*")):
                if not path.is_file():
                    continue
                name = root_name + "/" + path.relative_to(source).as_posix()
                entry = tarfile.TarInfo(name)
                entry.size = path.stat().st_size
                entry.mode = 0o644
                with path.open("rb") as stream:
                    tar.addfile(entry, stream)
    temporary.replace(archive)


def finalize_bundle(stage, root, run_id):
    sums = sorted(p for p in root.rglob("*") if p.is_file() and p.name != "SHA256SUMS")
    (root / "SHA256SUMS").write_text("".join(f"{digest(p)}  {p.relative_to(root).as_posix()}\n" for p in sums),
                                    encoding="ascii", newline="\n")
    filename = run_id + ".af3-input.tar.gz"
    archive = stage / filename
    portable_tar(archive, root, run_id)
    (stage / (filename + ".sha256")).write_text(f"{digest(archive)}  {filename}\n",
                                                encoding="ascii", newline="\n")
    return archive


def export_af3(args, run, stage):
    seeds = positive_seed_list(args.seeds)
    shortlist = list(table(run / "candidates/shortlist.tsv", RANK_FIELDS))
    if not shortlist:
        raise ValueError("The frozen shortlist is empty. No AlphaFold 3 input archive can be made.")
    keys = {(r[f"unitig_{side}"], r["isolate"]) for r in shortlist for side in ("a", "b")}
    proteins = {}
    for row in table(run / "prepare/same_isolate_proteins.tsv",
                     ("unitig", "isolate", "feature", "protein", "protein_sha256", "cds_sha256")):
        key = (row["unitig"], row["isolate"])
        if key in keys:
            if key in proteins or not verified_sequences(row):
                raise ValueError(f"Invalid or duplicated protein witness for {key}")
            proteins[key] = row
    if proteins.keys() != keys:
        raise ValueError("Missing a frozen same-isolate protein witness")
    root = stage / "bundle"
    (root / "inputs").mkdir(parents=True, exist_ok=True)
    jobs = []
    for row in shortlist:
        name = row["pair_id"]
        if not re.fullmatch(r"pair_[0-9a-f]{24}", name) or row["status"] != "eligible_no_prior_report":
            raise ValueError(f"Invalid shortlisted candidate {name}")
        selected = [proteins[(row[f"unitig_{side}"], row["isolate"])] for side in ("a", "b")]
        for side, protein in zip(("a", "b"), selected):
            for field in ("feature", "protein_sha256"):
                if protein[field] != row[f"{field}_{side}"]:
                    raise ValueError(f"Frozen {field} differs for {name}, chain {side}")
        relative = f"inputs/{name}.json"
        save_json(root / relative, job_json(name, *(r["protein"] for r in selected), seeds))
        jobs.append({key: row[key] for key in JOB_FIELDS if key in row} | dict(
            job_name=name, model_seeds=",".join(map(str, seeds)), input_json=relative))
    write_table(root / "af3_jobs.tsv", JOB_FIELDS, jobs)
    save_json(root / "manifest.json", dict(schema_version=1, run_id=run.name, job_count=len(jobs),
              dialect="alphafold3", input_version=1, model_seeds=seeds,
              shortlist_sha256=digest(run / "candidates/shortlist.tsv")))
    archive = finalize_bundle(stage, root, run.name)
    print(f"{len(jobs)} AlphaFold 3 input jobs: {archive}")
