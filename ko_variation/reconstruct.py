"""Build a reusable Panaroo-anchored locus dataset without a tree or statistical filters."""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import csv
import gzip
from importlib.metadata import version
from pathlib import Path
import tempfile
import time

import numpy as np

from . import locus_calls as lc
from . import neighbourhood as nh
from . import locus_index
from .dataset import (EVIDENCE, OCCURRENCE, REVISIONS, SCHEMA, dataset, fingerprints, incidental,
                      output_dir, read_json, version_option)
from .discovery_execution import bounded_map
from .discovery_store import atomic_json, digest, records, write_gzip


# d47c1f3 (0.9.6), LF and CRLF. Its placement records and sample order are
# unchanged. Never relax the fingerprints of other modules or any input.
PREVIOUS_RECONSTRUCT = (
    "320ba4a156ee692d75235c3b0354432ee50e14a6689871a4c0a2caabd8458344",
    "2401d27fc727ad766c183f3621ed82b118817a312df5efc0a9c5a223d8056852",
)


def reviewed_conflicts(path, samples):
    """Require every sample and every conflicting ID, including repeated IDs across samples."""
    reviewed = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader((line for line in stream if not line.startswith("#")), delimiter="\t")
        required = {"sample", "hit_but_A", "example_unitig_ids_0based"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("Expected a placement audit TSV with sample, hit_but_A and example_unitig_ids_0based")
        for row in reader:
            sample = row["sample"]
            raw = row["example_unitig_ids_0based"]
            ids = [] if raw == "-" else [int(x) for x in raw.split(",")]
            if sample in reviewed or len(set(ids)) != len(ids) or len(ids) != int(row["hit_but_A"]):
                raise ValueError(f"Duplicate sample or incomplete conflict list for {sample}")
            reviewed[sample] = sorted(ids)
    if set(reviewed) != set(samples):
        raise ValueError("Placement audit does not cover the same samples as the FASTA")
    return reviewed


def sources(path, samples):
    if path.is_file():
        found = lc.manifest(path, set(samples))
    else:
        found = {}
        expected = set(samples)
        for file in sorted(path.rglob("*")):
            if not file.is_file():
                continue
            name = file.stem if file.suffix.lower() == ".gz" else file.name
            stem, _, ext = name.rpartition(".")
            if ext.lower() not in ("fna", "fa", "fasta") or stem not in expected:
                continue
            if stem in found:
                raise ValueError(f"Multiple assemblies for {stem}. Supply an explicit assembly TSV.")
            found[stem] = (file.resolve(), False, frozenset())
    if set(found) != set(samples):
        raise ValueError(f"Assembly sample mismatch: {sorted(set(found)^set(samples))[:5]}")
    return found


def locate(args, samples, inputs, scratch, cache, sequences, matcher):
    """Persist one sample per checkpoint. Never assume the input contigs are ordered."""
    sizes = np.array(list(map(len, sequences)), dtype=np.int64)
    palindrome = np.array([seq == lc.reverse_complement(seq) for seq in sequences])
    longest = int(sizes.max())
    pending = [i for i in range(len(samples)) if not (cache / f"{i}.json").exists()]
    if not pending:
        return
    gene_counts = nh.prepare_genes(args.panaroo, samples, scratch)

    def one(i):
        sample = samples[i]
        path, _, circles = inputs[sample]
        genome = lc.assemblies(path)
        if not circles.issubset(genome):
            raise ValueError(f"Unknown circular contig in {sample}")
        anchors = nh.anchor_positions(scratch / f"genes-{i}", genome, circles)
        spans = []
        if args.local_absence:
            for cid, dna in enumerate(genome.values()):
                genes = anchors.get(cid, ())
                for left, right in zip(genes, genes[1:]):
                    # Require uninterrupted sequence between two nonoverlapping unique CDS.
                    if (left[1] <= right[0] and right[1] <= len(dna) and
                            not set(dna[left[0]:right[1]]).difference("ACGT")):
                        spans.append([left[2], right[2], cid, left[0], right[1]])
        hits = np.fromiter(lc.occurrences(matcher, genome, circles, longest), dtype=lc.HIT)
        codes, contexts, edges = nh.label_hits(hits, sizes, genome, circles, anchors, palindrome)
        rows = np.zeros(len(hits), dtype=OCCURRENCE)
        for k in ("contig", "start", "reverse"):
            rows[k] = hits[k]
        rows["unitig"], rows["sample"], rows["context"] = hits["uid"], i, codes
        rows["locus"] = -1
        rows = rows[np.argsort(rows["unitig"], kind="stable")]
        product = cache / f"{i}.npy"
        np.save(product, rows)
        atomic_json(cache / f"{i}.json", dict(
            checksum=digest(product), contexts=contexts, spans=spans,
            contigs=[(k, len(v), k in circles) for k, v in genome.items()],
            edges=[(k, v) for k, v in edges.items()], genes=gene_counts[sample],
            anchors=sum(map(len, anchors.values())), hits=len(rows)))
        return sample

    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        for n, sample in enumerate(bounded_map(pool, one, pending, args.threads, ordered=False), 1):
            if n % 10 == 0 or n == len(pending):
                print(f"[reconstruct] located {n}/{len(pending)} remaining samples ({sample})", flush=True)


def gather(cache, out, samples, original, inputs, reviewed=None):
    coverage = {}
    conflicts = {}
    contexts, edges, families = {nh.EMPTY: 0}, Counter(), set()
    contigs, files, offsets, translations, diagnostics = [], [], [], [], []
    for i, sample in enumerate(samples):
        meta = read_json(cache / f"{i}.json")
        for left, right, cid, lo, hi in meta["spans"]:
            coverage.setdefault(tuple(sorted((left, right))), {})[i] = (len(contigs)+1+cid, lo, hi)
        path = cache / f"{i}.npy"
        if digest(path) != meta["checksum"]:
            raise ValueError(f"Corrupt placement checkpoint for {sample}")
        rows = np.load(path, mmap_mode="r")
        unitigs = rows["unitig"]
        if len(rows) and (unitigs.min() < 0 or unitigs.max() >= original.shape[1]
                          or np.any(rows["sample"] != i)):
            raise ValueError(f"Invalid placement IDs for {sample}")
        extra = np.unique(unitigs[~original[i, unitigs]]).tolist()
        if reviewed is None and extra:
            raise ValueError(f"An assembly hit contradicts a FASTA absence in {sample}. "
                             "Review the placement audit before resuming with --reviewed-conflicts.")
        if reviewed is not None and extra != reviewed[sample]:
            raise ValueError(f"Placement conflicts differ from the reviewed audit for {sample}")
        for uid in extra:
            conflicts.setdefault(uid, []).append(i)
        files.append(rows)
        offsets.append(len(contigs)+1)
        for name, size, circular in meta["contigs"]:
            contigs.append((len(contigs)+1, sample, name, size, int(circular)))
        translation = []
        for centre, left, right in meta["contexts"]:
            key = centre, tuple(left), tuple(right)
            translation.append(contexts.setdefault(key, len(contexts)))
            families.update(x for x in (centre, *left, *right) if x)
        translations.append(np.array(translation, dtype=np.int32))
        edges.update({tuple(k): v for k, v in meta["edges"]})
        diagnostics.append((i, sample, int(inputs[sample][1]), int(inputs[sample][0] is None),
                            meta["genes"], meta["anchors"], meta["hits"]))
    if not families:
        raise ValueError("No unique Panaroo CDS placements. Check sample IDs and assembly versions.")
    write_gzip(out / "placement_conflicts.tsv.gz", ["sample", "unitig"],
               ((samples[i], uid) for uid, indices in sorted(conflicts.items()) for i in indices))
    if conflicts:
        print(f"[reconstruct] masking {sum(map(len, conflicts.values()))} reviewed sample-unitig "
              f"conflicts across {len(conflicts)} unitigs", flush=True)
    write_gzip(out / "samples.tsv.gz",
               ["id", "sample", "complete", "unchecked", "gene_records", "unique_anchors", "hits"], diagnostics)
    write_gzip(out / "contigs.tsv.gz", ["id", "sample", "name", "length", "circular"], contigs)
    write_gzip(out / "contexts.tsv.gz", ["id", "family", "left_nearest_first", "right_nearest_first"],
               ((i, c, ",".join(l), ",".join(r)) for (c, l, r), i in contexts.items()))
    np.save(out / "circles.npy", np.array([0]+[c[3] if c[4] else 0 for c in contigs], dtype=np.int64))
    return files, offsets, translations, list(contexts), nh.family_order(edges, families), coverage, conflicts


def blocks(files, offsets, translations, width):
    """Merge per-sample sorted occurrence streams a bounded range of unitigs at a time."""
    cursors = [0]*len(files)
    step = max(1, 500000 // len(files))
    for first in range(0, width, step):
        end = min(width, first+step)
        chunks = []
        for i, rows in enumerate(files):
            start = cursors[i]
            if start == len(rows):
                continue
            # Only search the nearby sorted slice, avoiding strided copies of entire samples.
            stop = min(len(rows), start+2*step)
            while stop < len(rows) and rows[stop-1]["unitig"] < end:
                stop = min(len(rows), stop+2*step)
            cursor = start + np.searchsorted(rows["unitig"][start:stop], end)
            cursors[i] = cursor
            if cursor > start:
                chunk = rows[start:cursor].copy()
                chunk["contig"] += offsets[i]
                chunk["context"] = translations[i][chunk["context"]]
                chunks.append(chunk)
        rows = np.concatenate(chunks) if chunks else np.empty(0, dtype=OCCURRENCE)
        rows = rows[np.argsort(rows["unitig"], kind="stable")]
        cuts = np.searchsorted(rows["unitig"], np.arange(first, end+1))
        yield first, rows, cuts


def assign(rows, classify, positive, complete, base):
    """Call a slot absent only from an input absence or a fully resolved complete genome."""
    ids, inverse, support = np.unique(rows["context"], return_inverse=True, return_counts=True)
    prototypes, assignments = classify(tuple(ids.tolist()), tuple(support.tolist()))
    n = len(prototypes)
    calls = np.zeros((n, len(positive)), dtype=np.int8)
    calls[:, positive] = -1
    represented = np.zeros(len(positive), dtype=bool)
    if len(rows):
        slot, evidence = assignments[inverse.reshape(-1)].T
        sample = rows["sample"]
        represented[sample] = True
        valid = slot >= 0
        key = (slot+1)*len(positive) + sample
        valid &= np.bincount(key)[key] == 1
        absent = represented & complete
        absent[sample[~valid]] = False
        calls[:, absent] = 0
        calls[slot[valid], sample[valid]] = 1
        rows["locus"][valid] = base+slot[valid]
        rows["evidence"][valid] = evidence[valid]
    # An original positive with no observed placement has no measurable coordinate.
    inferred = positive & ~represented & (n == 1 and prototypes[0] != nh.EMPTY)
    calls[0, inferred] = 1
    return calls, prototypes, inferred


def local_absences(calls, prototypes, rows, length, coverage):
    """Conservative optional zeros for uniquely flanked intergenic slots in drafts."""
    changed = 0
    keys = [tuple(sorted((left[0], right[0]))) if not gene and left and right else None
            for gene, left, right in prototypes]
    for slot, key in enumerate(keys):
        if key is None or keys.count(key) != 1:
            continue
        for sample, (cid, lo, hi) in coverage.get(key, {}).items():
            if calls[slot, sample] != -1:
                continue
            seen = rows[rows["sample"] == sample]
            if not len(seen) or (seen["evidence"] != 1).any():
                continue
            here = seen["start"][seen["contig"] == cid]
            if not ((here < hi) & (here+length > lo)).any():
                calls[slot, sample] = 0
                changed += 1
    return changed


def pattern_totals(patterns, incomplete):
    count = len(patterns)
    return dict(variable_patterns=count, incomplete_patterns=incomplete,
                possible_pairs=count*(count-1)//2,
                pairs_with_missing_calls=incomplete*(2*count-incomplete-1)//2)


def baseline(original):
    patterns = set()
    for i in range(0, original.shape[1], 4096):
        block = original[:, i:i+4096].T
        variable = block.any(axis=1) & ~block.all(axis=1)
        patterns.update(row.tobytes() for row in np.packbits(block[variable], axis=1))
    return pattern_totals(patterns, 0)


def emit(out, samples, inputs, original, sequences, gathered):
    files, offsets, translations, contexts, ranks, coverage, conflicts = gathered
    complete = np.array([inputs[s][1] for s in samples])
    counts = Counter()
    evidence = np.zeros(len(EVIDENCE), dtype=np.int64)
    order, sizes = [], []
    na_per_sample = np.zeros(len(samples), dtype=np.int64)
    patterns = set()
    incomplete = 0

    @lru_cache(maxsize=8192)
    def classify(ids, support):
        prototypes, labels = nh.classify({contexts[i]: n for i, n in zip(ids, support)})
        return prototypes, np.asarray([labels.get(contexts[i], (-1, 0)) for i in ids])

    with (out / "occurrences.bin").open("wb") as catalogue, \
         (out / "presence.bin").open("wb") as present, (out / "missing.bin").open("wb") as missing, \
         gzip.open(out / "presence_absence.tsv.gz", "wt", compresslevel=1, newline="", encoding="utf8") as table, \
         gzip.open(out / "loci.tsv.gz", "wt", newline="", encoding="utf8") as locus_table:
        table.write("locus\t"+"\t".join(samples)+"\n")
        writer = csv.writer(locus_table, delimiter="\t", lineterminator="\n")
        writer.writerow(["locus", "unitig", "copy", "family", "left", "right", "present", "absent", "missing"])
        labels = np.array(["0", "1", "NA"], dtype=object)
        for start, rows, cuts in blocks(files, offsets, translations, len(sequences)):
            batch = []
            for j, (lo, hi) in enumerate(zip(cuts, cuts[1:])):
                u = start+j
                hits = rows[lo:hi]
                masked = conflicts.get(u)
                if masked:
                    # Conflicting copies cannot seed prototypes or supply coordinates.
                    trusted = original[hits["sample"], u]
                    active = hits[trusted]
                else:
                    active = hits
                calls, prototypes, inferred = assign(active, classify, original[:, u], complete, len(order))
                if coverage and len(prototypes) > 1:
                    counts["locally_absent"] += local_absences(
                        calls, prototypes, active, len(sequences[u]), coverage)
                if masked:
                    hits[trusted] = active
                    calls[:, masked] = -1
                counts["unplaced_consensus_calls"] += int(inferred.sum())
                counts["split_unitigs"] += int(len(prototypes) > 1)
                counts["unanchored_unitigs"] += int(prototypes[0] == nh.EMPTY)
                for slot, ((family, left, right), row) in enumerate(zip(prototypes, calls)):
                    locus = len(order)
                    rank = ranks.get(family, min((ranks[f] for f in left[:1]+right[:1]), default=len(ranks)))
                    order.append(rank)
                    sizes.append(len(sequences[u]))
                    n0, n1 = int((row == 0).sum()), int((row == 1).sum())
                    writer.writerow((locus, u, slot+1, family, ",".join(left), ",".join(right),
                                     n1, n0, len(row)-n0-n1))
                    table.write(str(locus)+"\t"+"\t".join(labels[row])+"\n")
                batch.append(calls)
            matrix = np.concatenate(batch)
            na_per_sample += (matrix < 0).sum(axis=0)
            p = np.packbits(matrix == 1, axis=1)
            m = np.packbits(matrix < 0, axis=1)
            present.write(p.tobytes())
            missing.write(m.tobytes())
            for idx in np.flatnonzero((matrix == 0).any(axis=1) & (matrix == 1).any(axis=1)):
                key = p[idx].tobytes()+m[idx].tobytes()
                if key not in patterns:
                    incomplete += int(m[idx].any())
                    patterns.add(key)
            evidence += np.bincount(rows["evidence"], minlength=len(EVIDENCE))
            rows.tofile(catalogue)
    np.save(out / "lengths.npy", np.asarray(sizes, dtype=np.int64))
    write_gzip(out / "genomic_order.tsv.gz", ["rank", "locus", "family_rank"],
               ((i, locus, order[locus]) for i, locus in enumerate(np.argsort(order, kind="stable"))))
    write_gzip(out / "missingness.tsv.gz", ["sample", "missing"], zip(samples, na_per_sample))
    return dict(counts, loci=len(order), unitigs=len(sequences), samples=len(samples),
                placement_conflicts=sum(map(len, conflicts.values())), conflicting_unitigs=len(conflicts),
                conflicting_samples=len({i for indices in conflicts.values() for i in indices}),
                reconstructed_unfiltered=pattern_totals(patterns, incomplete),
                missing_calls=int(na_per_sample.sum()), occurrences=int(evidence.sum()),
                evidence={k: int(n) for k, n in zip(EVIDENCE, evidence)})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    version_option(parser)
    parser.add_argument("--out", required=True, type=Path)
    inputs = ("fasta", "unitigs", "panaroo", "assemblies")
    for key in inputs:
        parser.add_argument("--"+key, type=Path)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--local-absence", action="store_true",
                        help="Infer draft intergenic zeros only between intact, unique flanks")
    parser.add_argument("--resume", action="store_true",
                        help="Reuse placements, or verify a completed dataset with --out alone")
    parser.add_argument("--reviewed-conflicts", type=Path, metavar="TSV",
                        help="Resume from complete placements only. Mask exactly the reviewed audit conflicts.")
    args = parser.parse_args(argv)
    if args.reviewed_conflicts and not args.resume:
        parser.error("--reviewed-conflicts requires --resume")
    if args.threads < 1:
        parser.error("Use a positive thread count")
    out = args.out.resolve()
    supplied = [getattr(args, key) is not None for key in inputs]
    if args.resume and not any(supplied) and not (args.reviewed_conflicts or args.local_absence):
        if not (out / "manifest.json").is_file():
            parser.error("Incomplete reconstruction. Supply the original inputs to resume.")
        dataset(out)
        print(f"[reconstruct] verified completed dataset {out}")
        return 0
    if not all(supplied):
        parser.error("Supply --fasta, --unitigs, --panaroo and --assemblies together")
    started = time.monotonic()
    samples = [name for name, _ in records(args.fasta)]
    if not samples or len(samples) != len(set(samples)):
        raise ValueError("Expected unique, nonempty sample IDs")
    inputs = sources(args.assemblies, samples)
    identity = dict(schema=SCHEMA, revision=REVISIONS["reconstruction"], local_absence=args.local_absence,
                    fasta=digest(args.fasta), unitigs=digest(args.unitigs),
                    panaroo={k: digest(args.panaroo / k) for k in ("gene_data.csv", "gene_presence_absence.csv")},
                    assemblies={s: [digest(p) if p else None, complete, sorted(circles)]
                                for s, (p, complete, circles) in inputs.items()},
                    code=fingerprints("dataset", "reconstruct", "neighbourhood", "locus_calls", "discovery_store", "locus_index"),
                    matcher=version("pyahocorasick"), numpy=np.__version__)
    identity_path = out / "reconstruction_identity.json"
    reviewed = None
    expected = identity
    if args.reviewed_conflicts:
        reviewed = reviewed_conflicts(args.reviewed_conflicts, samples)
        if not identity_path.is_file():
            raise ValueError("No reconstruction identity for placement-only resume")
        previous = read_json(identity_path)["code"]["reconstruct"]
        if previous in PREVIOUS_RECONSTRUCT:
            expected = dict(identity, code=dict(identity["code"], reconstruct=previous))
    with output_dir(out, "reconstruction", expected, args.resume):
        if (out / "manifest.json").exists():
            dataset(out)
            print(f"[reconstruct] verified completed dataset {out}")
            return 0
        cache = out / ".placements"
        if reviewed is not None:
            for i, sample in enumerate(samples):
                if not all((cache / f"{i}.{ext}").is_file() for ext in ("json", "npy")):
                    raise ValueError(f"Missing placement checkpoint for {sample}. Assembly search disabled.")
            print(f"[reconstruct] reusing {len(samples)}/{len(samples)} placement checkpoints "
                  "(assembly search disabled)", flush=True)
        cache.mkdir(exist_ok=True)
        sequences, matcher = lc.matcher(args.unitigs)
        with tempfile.TemporaryDirectory(dir=out) as temp:
            scratch = Path(temp)
            original = np.empty((len(samples), len(sequences)), dtype=bool)
            for i, (s, row) in enumerate(records(args.fasta)):
                if len(row) != len(sequences):
                    raise ValueError(f"{s}: original FASTA width disagrees with unitig catalogue")
                original[i] = np.frombuffer(row, dtype="u1") == ord("C")
            print(f"[reconstruct] {len(samples)} samples, {len(sequences):,} original unitigs", flush=True)
            if reviewed is None:
                locate(args, samples, inputs, scratch, cache, sequences, matcher)
            del matcher
            # A stopped run must remain auditable without running the search again.
            write_gzip(out / "unitigs.tsv.gz", ["unitig", "sequence"], enumerate(sequences))
            np.save(out / "original.npy", np.packbits(original, axis=1))
            print("[reconstruct] verifying placement checkpoints", flush=True)
            gathered = gather(cache, out, samples, original, inputs, reviewed)
            if expected is not identity:
                # Upgrade only after all checks pass, while holding the output lock.
                atomic_json(identity_path, identity)
            original_counts = baseline(original)
            print("[reconstruct] resolving population neighbourhoods", flush=True)
            summary = emit(out, samples, inputs, original, sequences, gathered)
            del gathered
        print("[reconstruct] indexing placements and similar patterns", flush=True)
        summary["index"] = locus_index.build(out, (summary["loci"], len(samples)))
        summary["original_unfiltered"] = original_counts
        summary["seconds_this_invocation"] = time.monotonic()-started
        products = [p for p in out.iterdir() if p.is_file() and not p.name.startswith(".")
                    and p.name not in ("manifest.json", "reconstruction_summary.json") and not incidental(p)]
        summary["data_bytes"] = sum(p.stat().st_size for p in products)
        atomic_json(out / "reconstruction_summary.json", summary)
        products.append(out / "reconstruction_summary.json")
        atomic_json(out / "manifest.json", dict(schema=SCHEMA, samples=samples, loci=summary["loci"],
                    occurrence_dtype=OCCURRENCE.descr, evidence=EVIDENCE,
                    products={p.name: digest(p) for p in products}))
        # A completed dataset is self-contained. Release only our own per-sample scratch.
        for i in range(len(samples)):
            for ext in ("npy", "json"):
                (cache / f"{i}.{ext}").unlink()
        print(f"[reconstruct] {summary['loci']:,} loci, {summary['missing_calls']:,} missing calls in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
