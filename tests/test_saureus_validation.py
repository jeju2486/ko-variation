from hashlib import sha256
import csv
import gzip
import json
import os
from pathlib import Path
from types import SimpleNamespace
import sqlite3
import tarfile
from urllib.error import HTTPError
from urllib.parse import unquote

import numpy as np
import pytest

from benchmarks import saureus_validation as cli
from benchmarks import saureus_validation_pool as pool
from benchmarks import saureus_validation_evidence as annotation_evidence
from benchmarks import saureus_validation_mrsa252 as mrsa252
from benchmarks import saureus_validation_string as string_evidence
from benchmarks.saureus_validation_af3_map import SEARCH_FIELDS
from benchmarks.saureus_validation_evidence import MUTATION_FIELDS, exact_mutation_evidence, matched_analysis


def text(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def gzipped(path, content):
    with gzip.open(path, "wt") as stream:
        stream.write(content)
    return path


def tsv(path, fields, rows):
    pool.write_table(path, fields, rows)
    return path


def rows(path):
    return list(pool.table(path))


def fixture(root, *, carriage_control=False):
    results = root / "kovar_output/saureus/discovery/results"
    checkpoint = results / ".kovar_work"
    checkpoint.mkdir(parents=True)
    map_dir = root / "kovar_output/saureus/plots/functional_map"
    map_dir.mkdir(parents=True)
    upstream = root / "pangwes_saureus_output/saureus"
    panaroo = root / "panaroo_saureus_output/saureus"
    patterns = np.array([[1,1,1,1,1,1,0,0,0,0,0,0],
                         [1,1,1,0,0,0,1,1,1,0,0,0],
                         [1,0,1,0,1,0,1,0,1,0,1,0],
                         [0,1,0,1,0,1,0,1,0,1,0,1]], dtype=np.uint8)
    samples = [f"s{i:02}" for i in range(12)]
    genes = ["alpha", "beta", "delta", "gamma"]
    dna = ("GCA", "TTC", "AAG", "CGG")
    proteins = ("MA", "MF", "MK", "MR")
    np.packbits(patterns, axis=1, bitorder="little").tofile(checkpoint / "patterns.bin")
    np.save(checkpoint / "K.npy", np.eye(12))
    pool.save_json(checkpoint / "prepared.json", dict(n=12, samples=samples, loci=4, patterns=4,
                                                      packed_width=2, shared_covariance=True))
    fasta = text(results.parent / "prepared_inputs/saureus_k61.sample_ids.fasta",
                 "".join(f">{s}\n{''.join('C' if v else 'A' for v in patterns[:, i])}\n"
                         for i, s in enumerate(samples)))
    unitigs = text(upstream / "saureus_k61.unitigs", "".join(f"{i} {seq}\n" for i, seq in enumerate(dna)))
    with sqlite3.connect(checkpoint / "work.sqlite") as db:
        db.executescript("CREATE TABLE meta(key TEXT, value TEXT);"
                         "CREATE TABLE decisions(u INT,v INT,final INT);"
                         "CREATE TABLE unitigs(id INT,pattern INT,present INT);")
        db.executemany("INSERT INTO unitigs VALUES (?,?,?)", ((i, i, 6) for i in range(4)))
        db.execute("INSERT INTO meta VALUES (?,?)", ("distance_identity", json.dumps(
            dict(k=3, distal_bp=100, unitigs=pool.digest(unitigs)))))
        db.executemany("INSERT INTO decisions VALUES (?,?,?)",
                       ((i, j, 1 if (i,j) == (0,1) else -1) for i in range(4) for j in range(i+1, 4)))
    pool.save_json(results / "run_summary.json", dict(raw_p_threshold=0.01, final_min_cell_count=1,
                                                     samples=12, unique_patterns=4))
    pool.save_json(results / "run_identity.json", dict(inputs={"fasta": pool.digest(fasta)}))
    gzipped(results / "unitigs.tsv.gz", "unitig_id\tpattern_id\tpresent\tn_samples\n" +
            "".join(f"{i}\t{i}\t6\t12\n" for i in range(4)))
    gzipped(results / "associations.tsv.gz", "u\tv\tdistance_status\tmin_distance\tconnected_genomes\tp_upper\tp_exact\n"
            "0\t1\tDISTAL\t1200\t5\t0.001\t0.001\n")
    gzipped(map_dir / "gene_pair_support.tsv.gz", "u\tv\tu_gene\tv_gene\tgene_a\tgene_b\tp_upper\tmin_distance\n"
            "0\t1\talpha\tbeta\talpha\tbeta\t0.001\t1200\n")
    panaroo.mkdir(parents=True)
    with (panaroo / "gene_presence_absence_roary.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["Gene", *samples])
        for i, gene in enumerate(genes):
            carriage = carriage_control and gene == "delta"
            writer.writerow([gene, *(f"{sample}_{gene}" if not carriage or patterns[i, j] else ""
                                     for j, sample in enumerate(samples))])
    with (panaroo / "gene_data.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["gff_file", "clustering_id", "annotation_id", "prot_sequence", "dna_sequence"])
        for i, gene in enumerate(genes):
            for j, sample in enumerate(samples):
                if carriage_control and gene == "delta" and not patterns[i, j]:
                    continue
                protein, codon = (proteins[i], dna[i]) if patterns[i, j] else ("MG", "GGT")
                writer.writerow([sample, f"{sample}_{gene}", f"{sample}_{gene}", protein, "ATG"+codon+"TAA"])
    annotation = tsv(root / "locus_to_gene.tsv", ("locus", "gene", "annotation_evidence"),
                     (dict(locus=i, gene=gene, annotation_evidence=json.dumps(
                           [dict(annotation_class="coding", hit_start=4, hit_end=6, gene_start=1, gene_end=9)]))
                      for i, gene in enumerate(genes)))
    return annotation


def stage_args(command, root, run, *extras):
    return [command, "--root", str(root), "--run-dir", str(run), *extras]


def test_af3_protein_coverage_includes_edges_outside_review(tmp_path):
    annotation = fixture(tmp_path)
    map_dir = tmp_path / "kovar_output/saureus/plots/functional_map"
    text(map_dir / "map.html", '<script id="data" type="application/json">' + json.dumps({
        "nodes": [dict(gene=gene, annotation_names=gene) for gene in ("alpha", "beta", "delta")],
        "edges": [dict(gene_a="alpha", gene_b=partner, n_locus_pairs=1) for partner in ("beta", "delta")],
    }) + "</script>")
    gzipped(map_dir / "gene_pair_support.tsv.gz", "u\tv\tu_gene\tv_gene\tgene_a\tgene_b\n"
            "0\t1\talpha\tbeta\talpha\tbeta\n0\t2\talpha\tdelta\talpha\tdelta\n")
    approved = tsv(tmp_path / "housekeeping.tsv", ("gene", "function", "compartment", "citation"),
                   [dict(gene=g, function="central_metabolism", compartment="cytosol", citation="synthetic")
                    for g in ("alpha", "beta")])
    run = tmp_path / "structural-validation"
    options = ("--annotation", str(annotation), "--housekeeping", str(approved))
    assert cli.main(stage_args("audit-af3-coverage", tmp_path, run, *options)) == 0
    report = json.loads((run / "af3-coverage/coverage_summary.json").read_text())
    assert report["named_edges"] == 2
    assert report["unitigs"]["total"] == report["unitigs"]["with_verified_full_length_protein"] == 3
    assert report["map_gene_pair_coverage"]["eligible_edges"] == 2
    assert report["map_gene_pair_coverage"]["unique_inputs"] == 2
    assert report["reviewed_export_coverage"]["panel_edges"] == 1
    assert report["reviewed_export_coverage"]["unique_inputs"] == 1
    assert not list(run.rglob("*.af3-input.tar.gz"))

    out = run / "af3-map"
    assert cli.main(stage_args("prepare-af3-map", tmp_path, run)) == 0
    assert not (out / "protein_pairs.fasta").exists()
    assert not list(out.glob("inputs/*.json"))

    args = stage_args("prepare-af3-map", tmp_path, run, *options, "--gene-pair")
    assert cli.main(args) == 0
    jobs = rows(out / "af3_jobs.tsv")
    assert len(jobs) == report["reviewed_export_coverage"]["unique_inputs"]
    job = jobs[0]
    fasta = out / "protein_pairs.fasta"
    input_json = out / job["input_json"]
    data = json.loads(input_json.read_text())
    expected = ""
    for chain in data["sequences"]:
        protein = chain["protein"]
        chain_id = protein["id"]
        digest = job[f"protein_sha256_{chain_id.lower()}"]
        expected += f">{data['name']}|chain_{chain_id}|sha256={digest}\n{protein['sequence']}\n"
    assert fasta.read_text() == expected
    archive = out / f"{run.name}.af3-input.tar.gz"
    with tarfile.open(archive) as tar:
        assert tar.extractfile(f"{run.name}/{job['input_json']}").read() == input_json.read_bytes()
        assert f"{run.name}/{fasta.name}" not in tar.getnames()

    # A completed bundle from the old layout can gain standalone copies in place.
    complete = out / "complete.json"
    original = json.loads(complete.read_text())
    for path in (fasta, input_json):
        del original["outputs"][path.relative_to(out).as_posix()]
        path.unlink()
    text(complete, json.dumps(original))
    assert cli.main(args) == 0
    assert fasta.read_text() == expected
    assert json.loads(complete.read_text())["outputs"][archive.name] == original["outputs"][archive.name]


def test_gene_pair_af3_excludes_unverifiable_isolates(tmp_path):
    annotation = fixture(tmp_path)
    map_dir = tmp_path / "kovar_output/saureus/plots/functional_map"
    text(map_dir / "map.html", '<script id="data" type="application/json">' + json.dumps({
        "nodes": [dict(gene=gene, annotation_names=gene) for gene in ("alpha", "beta")],
        "edges": [dict(gene_a="alpha", gene_b="beta", n_locus_pairs=1)],
    }) + "</script>")
    panaroo = tmp_path / "panaroo_saureus_output/saureus"
    presence = panaroo / "gene_presence_absence_roary.csv"
    text(presence, presence.read_text().replace("alpha,s00_alpha,", "alpha,s00_alpha;s00_alpha_copy,"))
    gene_data = panaroo / "gene_data.csv"
    text(gene_data, gene_data.read_text().replace("s01,s01_alpha,s01_alpha,MA,ATGGCATAA",
                                                  "s01,s01_alpha,s01_alpha,MG,ATGGGTTAA"))
    approved = tsv(tmp_path / "housekeeping.tsv", ("gene", "function", "compartment", "citation"),
                   [dict(gene=g, function="central_metabolism", compartment="cytosol", citation="synthetic")
                    for g in ("alpha", "beta")])
    run = tmp_path / "structural-validation"
    args = stage_args("prepare-af3-map", tmp_path, run, "--annotation", str(annotation),
                      "--housekeeping", str(approved))
    out = run / "af3-map"
    assert cli.main(args) == 0
    assert rows(out / "edge_qc.tsv")[0]["status"] == "no_resolved_coding_allele_pair"

    assert cli.main([*args, "--gene-pair"]) == 0
    edge = rows(out / "edge_qc.tsv")[0]
    assert edge["status"] == "below_min_shared_isolates"
    assert edge["joint_isolates"] == edge["selected_isolates"] == "1"
    assert edge["unresolved_witnesses"] == edge["protein_witnesses_checked"] == "1"

    assert cli.main([*args, "--gene-pair", "--min-shared-isolates", "1"]) == 0
    job = rows(out / "edge_to_job.tsv")[0]
    assert job["selection_mode"] == "gene_pair"
    with tarfile.open(out / f"{run.name}.af3-input.tar.gz") as tar:
        manifest = json.load(tar.extractfile(f"{run.name}/manifest.json"))
        assert manifest["selection_mode"] == "gene_pair" and manifest["jobs"] == 1
        data = json.load(tar.extractfile(f"{run.name}/inputs/{job['job_name']}.json"))
        assert {chain["protein"]["sequence"] for chain in data["sequences"]} == {"MA", "MF"}


@pytest.mark.parametrize("has_manifest", [True, False])
def test_staged_validation_and_relocatable_af3_export(tmp_path, monkeypatch, has_manifest):
    project = tmp_path / "project"
    annotation = fixture(project, carriage_control=not has_manifest)
    if not has_manifest:
        checkpoint = project / "kovar_output/saureus/discovery/results/.kovar_work/work.sqlite"
        with sqlite3.connect(checkpoint) as db:
            db.execute("DELETE FROM meta WHERE key='distance_identity'")
        map_dir = project / "kovar_output/saureus/plots/functional_map"
        pool.save_json(map_dir / "selection_counts.json",
                       dict(distance_rule="min_distance > 100 bp and source DISTAL"))
    run = project / "benchmarks/biological_validation/example-001"
    elsewhere = tmp_path / "other"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    def recorded_distances(proposals, args, stage, unitigs, graph, provenance):
        assert set(provenance) == {(0, 1)}
        assert graph["k"] == (3 if has_manifest else 61)
        assert provenance[(0, 1)]["connected"] == 5
        return {key: (1200, 5) for key in set(proposals) | set(provenance)}

    monkeypatch.setattr(pool, "query_distances", recorded_distances)

    def invoke(command, *extras):
        assert cli.main(stage_args(command, project, run, *map(str, extras))) == 0

    invoke("preflight")
    invoke("templates")
    invoke("prepare", "--annotation", annotation, "--controls", 1, "--lineage-caliper", 5)
    summary = json.loads((run / "prepare/prepare_summary.json").read_text())
    origin = summary["graph_distance_verification"]["settings_sources"]
    assert origin["kmer_length"] == ("checkpoint" if has_manifest else "original unitig filename")
    assert summary["graph_distance_verification"]["replayed_pairs"] == 1
    cases = rows(run / "prepare/cases.tsv")
    assert len(cases) == 1
    assert cases[0]["class_a"] == cases[0]["class_b"] == "coding_allele"
    assert summary["case_selection"] == "allele_resolved_then_sampled"
    selected = rows(run / "prepare/matched_sets.tsv")
    assert len(selected) == 2 and selected[1]["score_source"] == "saved_decision"
    control = selected[1]
    assert set([control["gene_a"], control["gene_b"]]) != {"alpha", "beta"}
    assert all(row["class_a"] == row["class_b"] == "coding_allele" for row in selected)
    match_qc = rows(run / "prepare/matching_qc.tsv")[0]
    assert int(match_qc["allele_resolved"]) > 0
    if not has_manifest:
        assert int(match_qc["allele_resolved"]) < int(match_qc["proposed"])
        assert json.loads((run / "prepare/unitig_map.json").read_text())["2"]["unitig_class"] == "gene_carriage"
    assert "arm" not in rows(run / "prepare/pair_review.tsv")[0]

    before_audit = pool.digest(run / "prepare/complete.json")
    invoke("audit-typing")
    audit = json.loads((run / "prepare/typing_qc.json").read_text())
    assert audit["typed_among_tried_witnesses"] == audit["typed_among_all_saved_witnesses"] == 1
    assert audit["excluded_case_reasons"] == {}
    assert {row["reason"] for row in rows(run / "prepare/typing_qc.tsv")} == {"coding_allele"}
    assert pool.digest(run / "prepare/complete.json") == before_audit

    templates = run / "input_templates"
    accessions = dict(zip(("alpha", "beta", "delta", "gamma"), ("P00001", "P00002", "P00003", "P00004")))
    accessions_file = tsv(project / "accessions.tsv", ("gene", "accession", "provenance"),
                          (dict(gene=g, accession=a, provenance="synthetic") for g, a in accessions.items()))
    mitab = ["-"] * 42
    mitab[0] = "uniprotkb:" + accessions[control["gene_a"]]
    mitab[1] = "uniprotkb:" + accessions[control["gene_b"]]
    mitab[6], mitab[8], mitab[9], mitab[10], mitab[13], mitab[35] = (
        'psi-mi:"MI:0018"(two hybrid)', "pubmed:123", "taxid:1280", "taxid:1280", "intact:EBI-1", "false")
    spoke = mitab.copy()
    spoke[13], spoke[15] = "intact:EBI-2", "spoke expansion"
    mitab_path = text(project / "intact.tsv", "\t".join(mitab) + "\n" + "\t".join(spoke) + "\n")
    act = ["--intact-mitab", mitab_path, "--intact-release", "synthetic", "--accessions", accessions_file]
    uniprot = text(project / "species.tsv", "Entry\tSequence\tOrganism (ID)\n")
    monkeypatch.setattr(cli, "download_intact_sources",
                        lambda folder: (uniprot, mitab_path, dict(intact_release="synthetic", taxids=["1280"])))
    invoke("validate-intact", "--fetch", "--preview", "--accessions", accessions_file)
    assert not (run / "intact/complete.json").exists()
    assert not (run / "evidence").exists()
    coverage = rows(run / "intact/intact_pair_coverage.tsv")
    assert len(coverage) == 2 and all("arm" not in row and "set_id" not in row for row in coverage)
    preview = json.loads((run / "intact/preview_summary.json").read_text())
    assert preview["matched_pairs"] == 2 and preview["sets_with_all_accessions_resolved"] == 1
    query_urls = []

    def search_reply(url):
        query_urls.append(url)
        decoded = unquote(url)
        assert "SRC:MED" in decoded and "Staphylococcus+aureus" in decoded
        assert "pair_" not in decoded and "set_id" not in decoded
        item = {"source": "MED", "pmid": "456", "title": "Synthetic test paper", "pubYear": "2025"}
        return json.dumps(dict(hitCount=1, resultList={"result": [item]}, version="test")).encode(), {}

    monkeypatch.setattr(annotation_evidence, "public_download", search_reply)
    invoke("search-literature")
    wanted = {r["pair_id"] for r in selected}
    paper_rows = rows(run / "literature/candidate_papers.tsv")
    assert {r["pair_id"] for r in paper_rows} == wanted
    assert all("arm" not in row and "set_id" not in row and row["status"] == "" for row in paper_rows)
    search_summary = json.loads((run / "literature/search_summary.json").read_text())
    assert search_summary["sets_with_complete_searches"] == 1
    assert search_summary["distinct_candidate_papers"] == 1
    assert len(query_urls) == 2
    invoke("search-literature")
    assert len(query_urls) == 2

    invoke("score-evidence", "--regulatory-evidence", templates / "regulatory_evidence.tsv",
           "--regulatory-release", "frozen-collectf", "frozen-aureowiki")
    hits = rows(run / "intact/intact_hits.tsv")
    eligible = [hit for hit in hits if hit["eligible"] == "1"]
    assert len(hits) == 2 and len(eligible) == 1
    review = tsv(project / "intact_review.tsv", ("hit_id", "status", "notes"),
                 [dict(hit_id=eligible[0]["hit_id"], status="pair_experiment", notes="synthetic")])
    invoke("validate-intact", *act, "--intact-review", review)
    enrichment = rows(run / "intact/enrichment.tsv")[0]
    assert (enrichment["supported_cases"], enrichment["supported_controls"]) == ("0", "1")

    approved = tsv(project / "housekeeping.tsv", ("gene", "function", "compartment", "citation"),
                   [dict(gene=g, function="central_metabolism", compartment="cytosol", citation="synthetic")
                    for g in ("alpha", "beta")])
    invoke("rank-candidates", "--housekeeping", approved)
    search_id = rows(run / "candidates/prior_search_template.tsv")[0]["pair_id"]
    prior = tsv(project / "prior.tsv", SEARCH_FIELDS, [dict(
        pair_id=search_id, date="2020-01-01", literature_status="no_report", literature_query="a AND b",
        intact_status="no_report", intact_query="P00001 P00002", pdb_status="no_report", pdb_query="a; b",
        ortholog_precedent="no", notes="synthetic")])
    invoke("rank-candidates", "--housekeeping", approved, "--prior-search", prior)
    invoke("export-af3", "--seeds", 17, 53)
    archive = run / f"af3/{run.name}.af3-input.tar.gz"
    before = pool.digest(archive)
    assert archive.with_name(archive.name + ".sha256").read_text().startswith(before)
    with tarfile.open(archive) as tar:
        assert all(not Path(m.name).is_absolute() and m.isfile() for m in tar.getmembers())
        local = {m.name: tar.extractfile(m).read() for m in tar.getmembers()}
    assert len(local) == 4
    bundle = f"{run.name}/"
    for line in local[bundle + "SHA256SUMS"].decode().splitlines():
        expected, name = line.split("  ")
        assert expected == sha256(local[bundle + name]).hexdigest()
    document = json.loads(local[bundle + f"inputs/{search_id}.json"])
    assert document["dialect"] == "alphafold3" and document["modelSeeds"] == [17, 53]
    chains = [x["protein"] for x in document["sequences"]]
    assert chains == [{"id": "A", "sequence": "MA"}, {"id": "B", "sequence": "MF"}]
    invoke("export-af3", "--seeds", 17, 53)
    assert before == pool.digest(archive)


def test_protein_database_screen_includes_unmatched_cases_without_using_them_for_enrichment(tmp_path, monkeypatch):
    run = tmp_path / "database"
    prepare = run / "prepare"
    prepare.mkdir(parents=True)
    fields = ("pair_id", "gene_a", "gene_b", "unitig_a", "unitig_b")
    cases = [dict(zip(fields, pair)) for pair in (
        ("matched", "alpha", "beta", 0, 1), ("unmatched", "delta", "epsilon", 3, 4),
        ("unresolved", "eta", "theta", 5, 6))]
    control = dict(zip(fields, ("control", "alpha", "gamma", 0, 2)))
    case_path = tsv(prepare / "cases.tsv", fields, cases)
    matched_path = tsv(prepare / "matched_sets.tsv", ("set_id", "arm", *fields), (
        dict(set_id="matched", arm="case", **cases[0]), dict(set_id="matched", arm="control", **control)))
    loci = text(prepare / "unitig_map.json", "{}")
    pool.save_json(prepare / "prepare_summary.json", {"case_selection": "allele_resolved_then_sampled"})
    pool.save_json(prepare / "complete.json", dict(outputs={p.name: pool.digest(p)
                   for p in (case_path, matched_path, loci, prepare / "prepare_summary.json")}))
    genes = ("alpha", "beta", "gamma", "delta", "epsilon", "eta")
    accessions = tsv(tmp_path / "accessions.tsv", ("gene", "accession", "provenance"),
                     [dict(gene=gene, accession=f"P0000{i}", provenance="synthetic")
                      for i, gene in enumerate(genes, 1)])
    source = gzip.compress(b"# example release\nPDB\tCHAIN\tSP_PRIMARY\n1ABC\tA\tP00001\n1ABC\tB\tP00002\n"
                           b"2DEF\tA\tP00004\n2DEF\tB\tP00005\n3ABC\tA\tP00001\n3ABC\tA\tP00003\n")
    downloads = []

    def download(url):
        assert url == annotation_evidence.PDB_SIFTS_URL
        downloads.append(url)
        return source, {}

    monkeypatch.setattr(annotation_evidence, "public_download", download)
    mitab = text(tmp_path / "intact.tsv", "# intentionally empty\n")
    cmd = stage_args("validate-intact", tmp_path, run, "--protein-only", "--pdb", "--intact-mitab", str(mitab),
                     "--intact-release", "synthetic", "--accessions", str(accessions))
    assert cli.main([*cmd, "--preview"]) == 0
    stage = run / "intact"
    hits = rows(stage / "pdb_hits.tsv")
    assert {hit["pair_id"] for hit in hits} == {"matched", "unmatched"}
    assert all("arm" not in hit and "set_id" not in hit for hit in hits)
    preview = json.loads((stage / "preview_summary.json").read_text())
    assert preview["by_group"]["all_cases"]["pairs"] == 3
    assert preview["by_group"]["all_cases"]["accessions_unresolved"] == 1
    assert cli.main(cmd) == 0 and not (stage / "complete.json").exists()

    review = tsv(tmp_path / "pdb_review.tsv", annotation_evidence.PDB_REVIEW_FIELDS,
                 [dict(hit_id=hit["hit_id"], status="pair_experiment", assembly_id="1", chain_a="A",
                       chain_b="B", pmid="123", assay="X-ray diffraction", notes="synthetic interface")
                  for hit in hits])
    assert cli.main([*cmd, "--pdb-review", str(review)]) == 0
    assert len(downloads) == 1
    assert not (run / "evidence").exists()
    scored = {row["pair_id"]: row for row in rows(stage / "pair_evidence.tsv")}
    assert scored["unmatched"]["status"] == "supported"
    assert scored["unresolved"]["status"] == "accession_coverage_incomplete"
    assert scored["matched"]["exact_coding_allele"] == "0"
    enrichment = rows(stage / "enrichment.tsv")[0]
    assert (enrichment["case_pairs"], enrichment["supported_cases"], enrichment["supported_controls"]) == ("1", "1", "0")
    coverage = {row["group"]: row for row in rows(stage / "evidence_coverage.tsv")}
    assert coverage["all_cases"]["supported"] == "2" and coverage["matched_cases"]["supported"] == "1"
    final = json.loads((stage / "complete.json").read_text())
    assert final["outputs"]["pdb_hits.tsv"] == pool.digest(stage / "pdb_hits.tsv")


def test_mrsa252_gene_names_require_unique_locus_and_study_coverage(tmp_path, monkeypatch):
    run = tmp_path / "database"
    prepared = run / "prepare"
    prepared.mkdir(parents=True)
    panaroo = text(tmp_path / "gene_presence_absence_roary.csv", "Gene,Non-unique Gene name\n"
                   "alpha,ABCA\nbeta,betold\ngroup_1,group_1\ndelta,duplicate\nother,duplicate\n")
    fields = ("pair_id", "gene_a", "gene_b", "unitig_a", "unitig_b")
    case = dict(zip(fields, ("case", "alpha", "beta", 0, 1)))
    control = dict(zip(fields, ("control", "alpha", "group_1", 0, 2)))
    unmatched = dict(zip(fields, ("unmatched", "alpha", "delta", 0, 3)))
    cases = tsv(prepared / "cases.tsv", fields, (case, unmatched))
    matched = tsv(prepared / "matched_sets.tsv", ("set_id", "arm", *fields), (
        dict(set_id="case", arm="case", **case), dict(set_id="case", arm="control", **control)))
    loci = text(prepared / "unitig_map.json", "{}")
    hashes = text(prepared / "gene_protein_hashes.tsv", "gene\tprotein_sha256\ngroup_1\thash3\n")
    summary = prepared / "prepare_summary.json"
    pool.save_json(summary, dict(case_selection="allele_resolved_then_sampled",
                                sources=[dict(path=str(panaroo), sha256=pool.digest(panaroo))]))
    pool.save_json(prepared / "complete.json", dict(outputs={p.name: pool.digest(p)
                   for p in (cases, matched, loci, hashes, summary)}))
    sources = run / "evidence_sources/mrsa252"
    manifest = text(sources / "source_manifest.json", "{}")
    text(sources / "reference_loci.tsv", "locus_tag\tgene_symbols\tprotein_sha256\n"
         "NEW1\tabca\thash1\nNEW2\tbeta|betold\thash2\nNEW4\tduplicate\thash4\n")
    study = {f"YP_{i}.1": f"hash{i}" for i in range(1, 5)}
    monkeypatch.setattr(cli, "mrsa252_sources", lambda _: manifest)
    monkeypatch.setattr(mrsa252, "published_pairs", lambda _: (set(study), {"YP_1.1"}, {("YP_1.1", "YP_2.1")}))
    monkeypatch.setattr(mrsa252, "study_proteins", lambda *_: study)
    assert cli.main(stage_args("validate-mrsa252", tmp_path, run)) == 0
    stage = run / "mrsa252"
    mapping = {row["gene"]: row for row in rows(stage / "gene_name_crosswalk.tsv")}
    assert mapping["alpha"]["mapping_method"] == mapping["beta"]["mapping_method"] == "unique_gene_name"
    assert mapping["group_1"]["mapping_method"] == "exact_protein_fallback"
    assert mapping["delta"]["status"] == "ambiguous_name"
    pair_coverage = {row["pair_id"]: row for row in rows(stage / "pair_coverage.tsv")}
    assert pair_coverage["case"]["reported_co_complex"] == "1"
    assert pair_coverage["control"]["study_eligible"] == "1"
    assert pair_coverage["unmatched"]["study_eligible"] == "0"
    result = rows(stage / "enrichment.tsv")[0]
    assert (result["supported_cases"], result["supported_controls"], result["informative_sets"]) == ("1", "0", "1")


def test_string_uses_native_support_and_excludes_unmapped_matched_sets(tmp_path):
    run = tmp_path / "database"
    prepared = run / "prepare"
    prepared.mkdir(parents=True)
    panaroo = text(tmp_path / "gene_presence_absence_roary.csv", "Gene,Non-unique Gene name\n"
                   "alpha,alpha\nbeta,betold\ngamma,gamma\ndelta,delta\nmissing,shared\nother,shared\n")
    fields = ("pair_id", "gene_a", "gene_b", "unitig_a", "unitig_b", "class_a", "class_b")
    case = dict(zip(fields, ("case", "alpha", "beta", 0, 1, "coding_allele", "coding_allele")))
    control = dict(case, pair_id="control", gene_b="gamma", unitig_b=2)
    unmapped = dict(case, pair_id="unmapped", gene_b="missing", unitig_b=3)
    other = dict(case, pair_id="other-control", gene_b="delta", unitig_b=4)
    cases = tsv(prepared / "cases.tsv", fields, (case, unmapped))
    matched = tsv(prepared / "matched_sets.tsv", ("set_id", "arm", *fields), (
        dict(set_id="case", arm="case", **case), dict(set_id="case", arm="control", **control),
        dict(set_id="unmapped", arm="case", **unmapped), dict(set_id="unmapped", arm="control", **other)))
    hashes = text(prepared / "gene_protein_hashes.tsv",
                  f"gene\tprotein_sha256\nalpha\t{sha256(b'MA').hexdigest()}\n")
    summary = prepared / "prepare_summary.json"
    pool.save_json(summary, dict(case_selection="allele_resolved_then_sampled",
                                sources=[dict(path=str(panaroo), sha256=pool.digest(panaroo))]))
    pool.save_json(prepared / "complete.json", dict(outputs={p.name: pool.digest(p)
                   for p in (cases, matched, hashes, summary)}))

    sources = run / "evidence_sources/string"
    sources.mkdir(parents=True)
    files = {kind: sources / name for kind, name in string_evidence.FILES.items()}
    gzipped(files["sequences"], ">93061.p1\nMA\n>93061.p2\nMB\n>93061.p3\nMC\n>93061.p4\nMD\n>93061.p5\nME\n")
    gzipped(files["aliases"], "#string_protein_id\talias\tsource\n93061.p2\tBETOLD\tUniProt_GN_Synonyms\n"
            "93061.p3\tgamma\tUniProt_GN_Name\n93061.p4\tdelta\tUniProt_GN_Name\n"
            "93061.p5\tshared\tUniProt_GN_Name\n")
    channels = string_evidence.CHANNELS

    def score(a, b, **values):
        return " ".join((a, b, *(str(values.get(channel, 0)) for channel in channels))) + "\n"

    gzipped(files["links.full"], " ".join(("protein1", "protein2", *channels)) + "\n"
            + score("93061.p1", "93061.p2", database=500, combined_score=500)
            + score("93061.p2", "93061.p1", database=500, combined_score=500)
            + score("93061.p1", "93061.p3", experiments_transferred=700, combined_score=700)
            + score("93061.p1", "93061.p5", experiments=500, combined_score=500))

    command = stage_args("validate-string", tmp_path, run)
    assert cli.main(command) == 0
    stage = run / "string"
    mapping = {row["gene"]: row for row in rows(stage / "identifier_crosswalk.tsv")}
    assert mapping["alpha"]["mapping_method"] == "exact_protein"
    assert mapping["beta"]["mapping_method"] == "unique_annotated_name"
    assert mapping["missing"]["status"] == "ambiguous_mapping"
    coverage = {row["pair_id"]: row for row in rows(stage / "pair_coverage.tsv")}
    assert coverage["case"]["native_support"] == "1" and coverage["case"]["other_native_links_a"] == "1"
    assert coverage["control"]["native_support"] == "0" and coverage["control"]["experiments_transferred"] == "700"
    assert coverage["unmapped"]["native_support"] == "" and coverage["unmapped"]["database"] == ""
    result = rows(stage / "enrichment.tsv")[0]
    assert (result["supported_cases"], result["supported_controls"], result["incomplete_sets"]) == ("1", "0", "1")
    descriptive = {row["channel"]: row for row in rows(stage / "channel_summary.tsv")}
    assert descriptive["combined_exploratory"]["supported_controls"] == "1"
    assert cli.main(command) == 0


def test_synonymous_unitig_cannot_get_protein_specific_evidence(tmp_path):
    molecule_hash = sha256(b"MA").hexdigest()
    cds_hash = sha256(b"ATGGCATAA").hexdigest()
    variants = tsv(tmp_path / "mutations.tsv", MUTATION_FIELDS, [
        dict(record_id=molecule, pmid="100", mutated_accession="P0001", partner_accession="P0002",
             assay="synthetic", hgvs="reviewed", tested_molecule=molecule, tested_sequence_sha256=signature,
             status="mutation_only", effect="no_effect", notes="synthetic")
        for molecule, signature in (("protein", molecule_hash), ("cds", cds_hash))])
    sequence = text(tmp_path / "sequences.tsv",
                    "unitig\tunitig_present\tprotein_sha256\tcds_sha256\n"
                    f"123\t1\t{molecule_hash}\t{cds_hash}\n"
                    f"123\t0\t{molecule_hash}\t{sha256(b'ATGGCTTAA').hexdigest()}\n")
    found = exact_mutation_evidence(variants, {("a", "b"): "pair"}, {
        "pair": dict(gene_a="a", class_a="coding_allele", unitig_a="123")},
        {"P0001": "a", "P0002": "b"}, sequence)
    assert [r["exact_coding_allele"] for r in found] == [0, 1]
    assert [r["variant_effect"] for r in found] == ["", "no_effect"]


def test_matched_analysis_tracks_coverage_and_recovers_odds_ratio():
    records, positives = [], set()
    for i in range(12):
        for arm in ("case", "control"):
            identifier = f"{i}_{arm}"
            records.append(dict(set_id=i, arm=arm, gene_a=identifier, gene_b=f"{identifier}_b",
                                pair_id=identifier))
            if (i < 9) == (arm == "case"):
                positives.add(identifier)
    searchable = {r["pair_id"] for r in records}
    result = matched_analysis(records, positives, searchable, set())
    assert result["status"] == "estimated"
    assert np.isclose(result["odds_ratio"], 3)
    assert matched_analysis(records, positives, searchable, {"0_case"})["incomplete_sets"] == 1



def test_unqueried_control_is_scored_without_mutating_checkpoint(tmp_path):
    fixture(tmp_path)
    results = tmp_path / "kovar_output/saureus/discovery/results"
    work = results / ".kovar_work"
    np.save(work / "K_values.npy", np.ones(12))
    np.save(work / "K_vectors.npy", np.eye(12))
    db_path = work / "work.sqlite"
    with sqlite3.connect(db_path) as db:
        db.execute("DELETE FROM decisions WHERE u=0 AND v=1")
        db.execute("UPDATE decisions SET final=0 WHERE u=0 AND v=2")
        db.execute("UPDATE decisions SET final=-2 WHERE u=0 AND v=3")
    before = pool.digest(db_path)
    with sqlite3.connect(db_path.as_uri() + "?mode=ro", uri=True) as db:
        scorer = pool.ControlScores(pool.Patterns(work, results), db, results, 0.01)
        certified, method, p_value = scorer.certify(0, 1)
        assert certified and method == "OK" and 0.01 < p_value <= 1
        assert scorer.certify(0, 2)[1] == "OK"
        assert scorer.certify(0, 3) == (False, "saved_decision", "")
    assert pool.digest(db_path) == before


def test_legacy_distance_settings_handle_missing_or_contradictory_cutoffs(tmp_path):
    unitigs = text(tmp_path / "example_k61.unitigs", "0 AGC\n")
    args = SimpleNamespace(distal_bp=None, kmer_length=None)
    map_counts = tmp_path / "selection_counts.json"
    with sqlite3.connect(":memory:") as db:
        db.execute("CREATE TABLE meta(key TEXT, value TEXT)")
        with pytest.raises(ValueError, match="recorded --distal-bp"):
            pool.distance_settings(db, {}, map_counts, unitigs, args)
        pool.save_json(map_counts, dict(distance_rule="min_distance > 3000 bp and source DISTAL"))
        graph, cutoff, sources, scanner_cutoff, checksums = pool.distance_settings(db, {}, map_counts, unitigs, args)
        assert (graph["k"], cutoff, scanner_cutoff, checksums) == (61, 3000, None, False)
        cases = gzipped(tmp_path / "associations.tsv.gz",
                        "u\tv\tdistance_status\tmin_distance\tconnected_genomes\tp_upper\tp_exact\n"
                        "0\t1\tLOCAL\t5000\t10\t0.00001\t0.00001\n")
        support = gzipped(tmp_path / "gene_pair_support.tsv.gz",
                          "u\tv\tu_gene\tv_gene\tgene_a\tgene_b\tp_upper\tmin_distance\n")
        with pytest.raises(ValueError, match="Exported LOCAL distance"):
            pool.map_support(support, cases, cutoff, 0.01, scanner_cutoff=scanner_cutoff)
        args.distal_bp = 10000
        _, cutoff, _, scanner_cutoff, _ = pool.distance_settings(db, {}, map_counts, unitigs, args)
        assert (cutoff, scanner_cutoff) == (10000, 10000)


def test_graph_replay_rejects_distance_or_connected_count_mismatch(tmp_path, monkeypatch):
    graph_path = text(tmp_path / "graph.paths", str(text(tmp_path / "sample.graph", "test")) + "\n")
    unitigs = text(tmp_path / "example_k61.unitigs", "0 AGC\n1 AAC\n")
    args = SimpleNamespace(root=tmp_path, graph_paths=graph_path, edges=None,
                           unitig_distance="mock", threads=1, distance_memory_mb=50)
    monkeypatch.setattr(pool.shutil, "which", lambda name: "mock")
    def external(command, **kwargs):
        if command[1] == "--help":
            return SimpleNamespace(stdout="", stderr="")
        prefix = Path(command[command.index("--output-stem") + 1])
        text(prefix.with_suffix(".ud"), "0 1 0 0 0 5 0 1400 0\n")
        return None
    monkeypatch.setattr(pool.subprocess, "run", external)
    saved = {(0, 1): dict(distance=1200, connected=5)}
    with pytest.raises(ValueError, match="Graph replay disagrees with discovery"):
        pool.query_distances([], args, tmp_path / "mismatch", unitigs, {"k": 61}, saved)
    saved[(0, 1)]["distance"] = 1400
    assert pool.query_distances([], args, tmp_path / "match", unitigs, {"k": 61}, saved) == {(0, 1): (1400, 5)}

def test_prepare_recovers_from_corrupt_control_decision_pages(tmp_path, monkeypatch):
    annotation = fixture(tmp_path)
    results = tmp_path / "kovar_output/saureus/discovery/results"
    work = results / ".kovar_work"
    np.save(work / "K_values.npy", np.ones(12))
    np.save(work / "K_vectors.npy", np.eye(12))
    prepared = work / "prepared.json"
    payload = json.loads(prepared.read_text())
    payload["products"] = {name: pool.digest(work / name)
                           for name in ("patterns.bin", "K.npy", "K_values.npy", "K_vectors.npy")}
    pool.save_json(prepared, payload)
    db_path = work / "work.sqlite"
    with sqlite3.connect(db_path) as db:
        page_size = db.execute("PRAGMA page_size").fetchone()[0]
        page, = db.execute("SELECT rootpage FROM sqlite_master WHERE name='decisions'").fetchone()
    db.close()
    with db_path.open("r+b") as stream:
        stream.seek((page - 1) * page_size)
        stream.write(b"\x00")  # Damage only the fixture's decisions B-tree.
    before = pool.digest(db_path)
    with sqlite3.connect(db_path.as_uri() + "?mode=ro", uri=True) as db:
        assert db.execute("SELECT count(*) FROM unitigs").fetchone()[0] == 4
        with pytest.raises(sqlite3.DatabaseError, match="malformed"):
            db.execute("SELECT final FROM decisions WHERE u=0 AND v=2").fetchall()
    db.close()

    def recorded_distances(proposals, args, stage, unitigs, graph, replay):
        return {key: (1200, 5) for key in set(proposals) | set(replay)}

    monkeypatch.setattr(pool, "query_distances", recorded_distances)
    run = tmp_path / "validation"
    assert cli.main(stage_args("prepare", tmp_path, run, "--annotation", str(annotation),
                               "--controls", "1", "--lineage-caliper", "5")) == 0
    summary = json.loads((run / "prepare/prepare_summary.json").read_text())
    assert summary["control_scoring"]["mode"] == "exact_scores_after_sqlite_corruption"
    assert "decisions" in summary["control_scoring"]["diagnostic"]
    controls = [row for row in rows(run / "prepare/matched_sets.tsv") if row["arm"] == "control"]
    assert len(controls) == 1 and controls[0]["score_source"] == "exact_score"
    assert float(controls[0]["p_value"]) > summary["p_threshold"]
    assert pool.digest(db_path) == before


def test_identical_mapper_query_preserves_annotation_cache_signature(tmp_path):
    query = tmp_path / "pairs_to_map.tsv"
    fields = ("u", "v")
    pool.write_table(query, fields, [dict(u=1, v=2)])
    os.utime(query, (1000000000, 1000000000))
    before = query.stat().st_mtime_ns
    pool.write_table(query, fields, [dict(u=1, v=2)], preserve_identical=True)
    assert query.stat().st_mtime_ns == before
    pool.write_table(query, fields, [dict(u=1, v=3)], preserve_identical=True)
    assert rows(query) == [dict(u="1", v="3")]
    assert query.stat().st_mtime_ns != before


def test_typing_audit_distinguishes_missing_data_from_observed_disagreement():
    pattern = SimpleNamespace(samples=["a", "b", "c", "d", "e", "f"],
                              present=lambda locus: [True, False, True, False, True, True])
    members = {"g": {name: {name} for name in "abcd"} | {"f": {"copy1", "copy2"}}}
    proteins = {("a", "a"): ("ATGGCATAA", "MA", "a"), ("b", "b"): ("ATGGCATAA", "MA", "b"),
                ("c", "c"): ("ATGAAATAA", "MK", "c")}
    coding = dict(annotation_class="coding", gene_start=1, gene_end=9, hit_start=4, hit_end=6)
    entry = dict(gene="g", unitig_class="unresolved", hits=[coding])
    counts = pool.typing_detail(0, entry, pattern, {0: "GCA"}, members, proteins, {})
    assert (counts["present_without_cluster"], counts["present_without_exact_cds"],
            counts["exact_cds_without_unitig"], counts["missing_cds"], counts["multicopy"]) == (1, 1, 1, 1, 1)
    assert counts["unitig_present_missing_or_multicopy"] == 1
    assert "unitig_present_outside_cluster" in counts["reason"]
    assert "matching_cds_without_unitig" in counts["reason"]
    assert "missing_cds_records" in counts["reason"]


def test_strict_witness_selection_checks_past_unresolved_and_carriage_witnesses():
    shared = dict(u_gene="a", v_gene="b")
    support = {("a", "b"): {(i, i+10): shared for i in range(5)}}
    loci = {i: dict(gene="a", unitig_class="coding_allele") for i in range(5)}
    loci.update({i+10: dict(gene="b", unitig_class=kind) for i, kind in enumerate(
        ("unresolved", "gene_carriage", "intergenic", "gene_carriage", "coding_allele"))})
    assert pool.select_allele_cases(support, loci, 0)[0] == {("a", "b"): (4, 14)}
    typed, exclusions = pool.select_allele_cases(support, loci, 4)
    assert not typed and exclusions["case_without_resolved_witness"] == 1


def test_pilot_replacement_reuses_path_and_refuses_stale_evidence(tmp_path, monkeypatch):
    annotation = fixture(tmp_path)
    run = tmp_path / "pilot"

    def recorded_distances(proposals, args, stage, unitigs, graph, replay):
        return {key: (1200, 5) for key in set(proposals) | set(replay)}

    monkeypatch.setattr(pool, "query_distances", recorded_distances)
    base = stage_args("prepare", tmp_path, run, "--annotation", str(annotation),
                      "--controls", "1", "--lineage-caliper", "5")
    assert cli.main(base) == 0
    marker = run / "prepare/complete.json"
    previous = marker.read_bytes()
    audit = text(run / "prepare/typing_qc.tsv", "old diagnostic")
    with pytest.raises(SystemExit):
        cli.main(base + ["--draws-per-endpoint", "10"])
    assert cli.main(base + ["--replace-pilot", "--draws-per-endpoint", "10"]) == 0
    current = marker.read_bytes()
    assert previous != current and not audit.exists()
    assert "replace_pilot" not in json.loads(current)["arguments"]
    text(run / "evidence/regulatory_evidence.tsv", "existing evidence")
    with pytest.raises(SystemExit):
        cli.main(base + ["--replace-pilot", "--draws-per-endpoint", "20"])
    assert marker.read_bytes() == current
    assert (run / "evidence/regulatory_evidence.tsv").is_file()


def test_case_annotation_reuses_cache_covering_old_panel(tmp_path, monkeypatch):
    root = tmp_path
    stage = root / "prepare"
    folder = stage / "annotation"
    from kovar_research.checkpoint import save_cache, stage_identity
    source = text(stage / "pairs_to_map.tsv", "u\tv\n0\t1\n2\t3\n")
    fasta, unitigs, panaroo = [text(root / name, "input") for name in ("samples.fa", "unitigs", "panaroo.csv")]
    bakta = root / "bakta"
    bakta.mkdir()
    items = {"locus_to_gene.tsv": "locus\tgene\tannotation_evidence\n",
             "annotation_status.tsv": "locus\tstatus\n0\tRESOLVED\n1\tRESOLVED\n2\tUNMAPPED\n3\tAMBIGUOUS\n",
             "gene_catalog.tsv": "gene\tlabel\n", "annotation_summary.json": "{}",
             "contig_boundary_hits.tsv": "locus\n"}
    outputs = [text(folder / name, contents) for name, contents in items.items()]
    mapper = Path(pool.annotation_inputs.__file__).resolve()
    args = SimpleNamespace(annotation=None, nearby_bp=500, pyseer_python="python")
    identity = stage_identity("annotation", [source, fasta, unitigs, panaroo, mapper,
                              mapper.with_name("locus_annotation.py"), mapper.with_name("pyseer_draft.py")],
                              dict(nearby_bp=args.nearby_bp, pyseer_python=args.pyseer_python), [bakta])
    save_cache(folder / "annotation.cache.json", identity, outputs)

    def refuse_remapping(*args):
        raise AssertionError("Existing mapping should be reused")

    monkeypatch.setattr(pool.annotation_inputs, "main", refuse_remapping)
    mapping, coverage = pool.run_mapper(args, stage, {0, 3}, fasta, unitigs, panaroo, bakta)
    assert mapping == folder / "locus_to_gene.tsv"
    assert coverage == {0, 1, 2, 3}

    def map_new(argv):
        selected = Path(argv[argv.index("--selected") + 1])
        output = Path(argv[argv.index("--out") + 1])
        assert rows(selected) == [dict(u="4", v="4"), dict(u="5", v="5")]
        text(output / "locus_to_gene.tsv", items["locus_to_gene.tsv"])
        return 0

    monkeypatch.setattr(pool.annotation_inputs, "main", map_new)
    extra, coverage = pool.run_mapper(args, stage, {4, 5}, fasta, unitigs, panaroo, bakta, controls=True)
    assert extra == stage / "annotation_controls/locus_to_gene.tsv"
    assert coverage == {4, 5}
    assert source.read_text() == "u\tv\n0\t1\n2\t3\n"


def test_public_evidence_snapshot_uses_strain_taxids_and_reuses_downloads(tmp_path, monkeypatch):
    requests = []
    header = "Entry\tSequence\tOrganism (ID)\n"
    reference_row = "\t".join(["-"] * 42) + "\n"

    def download(url):
        requests.append(url)
        if "/stream?" in url:
            raise HTTPError(url, 429, "stream rate limited", {}, None)
        if "/search?" in url:
            meta = {"X-UniProt-Release": "test-release", "X-Total-Results": "2",
                    "Link": '<https://rest.uniprot.org/uniprotkb/next>; rel="next"'}
            return (header + "P00001\tMA\t93062\n").encode(), meta
        if url.endswith("/next"):
            return (header + "P00002\tMF\t12345\n").encode(), {
                "X-UniProt-Release": "test-release", "X-Total-Results": "2"}
        clause = unquote(url)
        assert all(f"taxid{side}:{i}" in clause for side in "AB" for i in (1280, 93062, 12345))
        if "format=count" in clause:
            return b"1\n", {}
        assert "format=tab27" in clause
        return reference_row.encode(), {}

    monkeypatch.setattr(annotation_evidence, "public_download", download)
    proteins, interactions, metadata = annotation_evidence.download_intact_sources(tmp_path)
    assert metadata["taxids"] == ["1280", "12345", "93062"]
    assert metadata["uniprot_rows"] == 2 and metadata["intact_rows"] == 1
    assert len(rows(proteins)) == 2
    with gzip.open(interactions, "rt") as stream:
        assert stream.read() == reference_row
    before = list(requests)
    assert annotation_evidence.download_intact_sources(tmp_path)[2] == metadata
    assert requests == before


def test_evidence_panel_uses_only_matched_pairs(tmp_path):
    stage = tmp_path / "prepare"
    stage.mkdir()
    pool.save_json(stage / "unitig_map.json", {})
    text(stage / "cases.tsv", "pair_id\nextra-unmatched-case\n")
    tsv(stage / "matched_sets.tsv", ("pair_id", "gene_a", "gene_b", "unitig_a", "unitig_b", "set_id", "arm"),
        [dict(pair_id="matched", gene_a="a", gene_b="b", unitig_a=1, unitig_b=2, set_id="set", arm="case")])
    pairs, _ = annotation_evidence.panel(tmp_path)
    assert set(pairs) == {"matched"}


def test_literature_terms_use_distinct_public_aliases():
    terms = annotation_evidence.literature_terms(["group_20; abcB; abcB~~~ABCb", "P00004", "abc A"])
    assert terms == ["abc A", "abcB", "P00004"]
    assert not annotation_evidence.literature_query(["common"], ["COMMON"])
    query = annotation_evidence.literature_query(["common", "abcB"], ["COMMON", "defC"])
    assert '"abcB"' in query and '"defC"' in query and "common" not in query.casefold()
