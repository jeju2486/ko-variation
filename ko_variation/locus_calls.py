"""Rebuild locus calls from exact assembly occurrences and the original A/C calls."""
from __future__ import annotations

from collections import defaultdict
import csv
import gzip

import numpy as np

from .discovery_store import records, write_gzip


MISSING = -1
UNKNOWN = -1
UNCHECKED = -2
HIT = np.dtype([("uid", "<i4"), ("contig", "<i4"), ("start", "<i8"), ("reverse", "?")])
PLACEMENT = np.dtype([("calls", "i1"), ("contig", "<i4"), ("start", "<i8"), ("reverse", "?")])
DNA = frozenset("ACGT")
RC = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence):
    return sequence.translate(RC)[::-1]


def manifest(path):
    """Require a deliberate choice between an assembly and an unchecked sample."""
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        if not {"sample", "assembly"}.issubset(rows.fieldnames or ()):
            raise ValueError("Manifest requires sample and assembly columns")
        for row in rows:
            name, file = row["sample"], row["assembly"]
            complete = row.get("complete", "0")
            circles = frozenset(filter(None, (row.get("circular") or "").split(",")))
            if not name or name in result or not file or complete not in ("0", "1"):
                raise ValueError(f"Invalid or duplicate manifest row {rows.line_num}")
            if file == "-" and (complete == "1" or circles):
                raise ValueError(f"Unchecked sample {name} cannot declare completeness or circles")
            result[name] = (None if file == "-" else (path.parent / file).resolve(),
                            complete == "1", circles)
    return result


def assemblies(path):
    if path is None:
        return {}
    opener = gzip.open if path.suffix == ".gz" else open
    result = {}
    with opener(path, "rt", encoding="utf-8") as source:
        for line in source:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                ident = line[1:].split()
                if not ident or ident[0] in result:
                    raise ValueError(f"Missing or duplicate contig ID in {path}")
                chunks = result[ident[0]] = []
            else:
                if not result or not set(line.upper()) <= set("ACGTRYSWKMBDHVN"):
                    raise ValueError(f"Malformed assembly FASTA in {path}")
                chunks.append(line.upper())
    if not result or not all(result.values()):
        raise ValueError(f"Empty assembly or contig in {path}")
    return {name: "".join(parts) for name, parts in result.items()}


def matcher(path):
    import ahocorasick

    machine = ahocorasick.Automaton()
    sequences = []
    with path.open(encoding="ascii") as source:
        for line in source:
            if not line.strip():
                continue
            fields = line.upper().split()
            uid = len(sequences)
            if len(fields) != 2 or int(fields[0]) != uid or not set(fields[1]) <= DNA:
                raise ValueError("Expected consecutive zero-based unitig IDs and ACGT sequences")
            seq = fields[1]
            if seq in machine:
                raise ValueError(f"Duplicate or reverse-complement sequence ID {uid}")
            sequences.append(seq)
            machine.add_word(seq, (uid, len(seq), False))
            rc = reverse_complement(seq)
            if rc != seq:
                machine.add_word(rc, (uid, len(seq), True))
    if not sequences:
        raise ValueError("Empty unitig catalogue")
    machine.make_automaton()
    return sequences, machine


def occurrences(machine, contigs, circles, longest):
    for cid, (name, dna) in enumerate(contigs.items()):
        text = dna + dna[:longest-1] if name in circles else dna
        for end, (uid, size, reverse) in machine.iter(text):
            start = end + 1 - size
            if start < len(dna) and size <= len(dna):
                yield uid, cid, start, reverse


def context(hit, contigs, circular, size, limit):
    """Both arms run outwards in unitig orientation. Stop at gaps and uncertain bases."""
    cid, start = int(hit["contig"]), int(hit["start"])
    dna = contigs[cid]
    end = start + size
    if circular[cid]:
        limit = min(limit, (len(dna) - size) // 2)
        left = dna[(start-limit) % len(dna):] + dna[:start] if start < limit else dna[start-limit:start]
        end %= len(dna)
        right = dna[end:end+limit] + dna[:max(0, end+limit-len(dna))]
    else:
        left, right = dna[max(0, start-limit):start], dna[end:end+limit]
    if hit["reverse"]:
        left, right = reverse_complement(right), reverse_complement(left)
    def clean(arm):
        return arm[:next((i for i, base in enumerate(arm) if base not in DNA), len(arm))]
    return clean(left[::-1]), clean(right)


def distinguish(arms, templates):
    """Independent unique evidence on both sides, never resolve ties by order."""
    chosen = []
    for side, arm in enumerate(arms):
        possible = list(range(len(templates)))
        for depth, base in enumerate(arm):
            # A truncated rival is uncertainty, not a mismatch.
            possible = [i for i in possible if len(templates[i][side]) <= depth
                        or templates[i][side][depth] == base]
            if len(possible) == 1:
                hit = possible[0]
                if len(templates[hit][side]) > depth:
                    chosen.append(hit)
                    break
            if not possible:
                return None
    return chosen[0] if len(chosen) == 2 and chosen[0] == chosen[1] else None


def resolve(hits, templates, contigs, circular, seq, limit, complete):
    """Never arbitrarily order multiple occurrences with the same evidence."""
    proposals = defaultdict(list)
    for hit in hits:
        arms = context(hit, contigs, circular, len(seq), limit)
        index = distinguish(arms, templates)
        if seq == reverse_complement(seq):
            flipped = (arms[1].translate(RC), arms[0].translate(RC))
            other = distinguish(flipped, templates)
            if other is not None:
                index = other if index is None or index == other else None
        proposals[index].append(hit)
    resolved = {i: values[0] for i, values in proposals.items()
                if i is not None and len(values) == 1}
    absent = complete and len(hits) > 0 and len(resolved) == len(hits)
    return resolved, absent


def build(args, samples, sources, work):
    """Two passes over one sample at a time. Store compact hit records on disk."""
    sequences, machine = matcher(args.unitigs)
    longest = max(map(len, sequences))
    width = len(sequences)
    copies = np.ones(width, dtype=np.int64)
    templates = {}
    template_sample = {}
    contig_table = []
    circles = [0]  # 0 = linear or unplaced
    offsets = []
    for i, (sample, sequence) in enumerate(records(args.fasta)):
        if sample != samples[i] or len(sequence) != width:
            raise ValueError("FASTA columns or sample order disagree with unitig catalogue")
        path, _, circular = sources[sample]
        genome = assemblies(path)
        if not circular.issubset(genome):
            raise ValueError(f"Unknown circular contig in {sample}")
        offsets.append(len(circles))
        for name, dna in genome.items():
            contig_table.append((len(circles), sample, name, len(dna), int(name in circular)))
            circles.append(len(dna) if name in circular else 0)
        hits = np.fromiter(occurrences(machine, genome, circular, longest), dtype=HIT)
        present = np.frombuffer(sequence, dtype="u1") == ord("C")
        if not present[hits["uid"]].all():
            raise ValueError(f"{sample} has a sequence match contradicting an A call")
        counts = np.bincount(hits["uid"], minlength=width)
        repeated = hits[counts[hits["uid"]] > 1]
        if len(repeated):
            repeated.sort(order=["uid", "contig", "start"])
            dna = list(genome.values())
            ring = [name in circular for name in genome]
            for uid in np.flatnonzero(counts > copies):
                lo, hi = np.searchsorted(repeated["uid"], [uid, uid+1])
                templates[uid] = [context(hit, dna, ring, len(sequences[uid]), args.flank_bp)
                                  for hit in repeated[lo:hi]]
                template_sample[uid] = sample
                copies[uid] = counts[uid]
        np.save(work / f"hits-{i}.npy", hits)
        if (i + 1) % 50 == 0:
            print(f"[loci] located sequences in {i+1}/{len(samples)} inputs", flush=True)
    del machine
    write_gzip(args.out / "contigs.tsv.gz", ["id", "sample", "name", "length", "circular"],
               contig_table)
    starts = copies.cumsum() - copies
    size = int(copies.sum())
    np.save(work / "circles.npy", np.array(circles, dtype=np.int64))
    np.save(work / "lengths.npy", np.repeat([len(s) for s in sequences], copies))
    # Write contiguous sample rows first. Strided column writes to a large
    # feature-major mapping would repeatedly dirty almost every page.
    scratch = work / "placements.tmp"
    staged = np.memmap(scratch, dtype=PLACEMENT, mode="w+", shape=(len(samples), size))
    for i, (sample, sequence) in enumerate(records(args.fasta)):
        path, complete, circular = sources[sample]
        present = np.frombuffer(sequence, dtype="u1") == ord("C")
        row = np.repeat(present, copies).astype("i1")
        coords = np.full(size, UNKNOWN if path else UNCHECKED, dtype="i4")
        positions = np.zeros(size, dtype="i8")
        reverse = np.zeros(size, dtype=bool)
        hits = np.load(work / f"hits-{i}.npy")
        unique = hits[copies[hits["uid"]] == 1]
        loc = starts[unique["uid"]]
        coords[loc] = unique["contig"] + offsets[i]
        positions[loc] = unique["start"]
        reverse[loc] = unique["reverse"]
        if templates:
            ambiguous = hits[copies[hits["uid"]] > 1]
            ambiguous.sort(order=["uid", "contig", "start"])
            genome = assemblies(path) if len(ambiguous) else {}
            dna = list(genome.values())
            ring = [name in circular for name in genome]
            for uid in np.flatnonzero((copies > 1) & present):
                first = starts[uid]
                lo, hi = np.searchsorted(ambiguous["uid"], [uid, uid+1])
                resolved, absent = resolve(ambiguous[lo:hi], templates[uid], dna, ring,
                                           sequences[uid], args.flank_bp, complete)
                row[first:first+copies[uid]] = 0 if absent else MISSING
                for j, hit in resolved.items():
                    row[first+j] = 1
                    coords[first+j] = int(hit["contig"]) + offsets[i]
                    positions[first+j] = hit["start"]
                    reverse[first+j] = hit["reverse"]
        staged["calls"][i], staged["contig"][i] = row, coords
        staged["start"][i], staged["reverse"][i] = positions, reverse
        # Intermediate hits are specific to this new preparation, never a discovery checkpoint.
        (work / f"hits-{i}.npy").unlink()
    matrices = {field: np.lib.format.open_memmap(work / (field+".npy"), "w+", dtype=PLACEMENT[field],
                                              shape=(size, len(samples))) for field in PLACEMENT.names}
    block_size = max(1, (32 << 20) // (len(samples) * PLACEMENT.itemsize))
    for first in range(0, size, block_size):
        block = np.array(staged[:, first:first+block_size].T, order="C", copy=True)
        for field, arr in matrices.items():
            arr[first:first+len(block)] = block[field]
    del staged
    scratch.unlink()
    for arr in matrices.values():
        arr.flush()
    write_gzip(args.out / "loci.tsv.gz",
               ["locus", "unitig", "copy", "template_sample", "sequence"],
               ((int(starts[u])+j, u, j+1, template_sample.get(u), seq)
                for u, seq in enumerate(sequences) for j in range(copies[u])))
    labels = np.array(["0", "1", "NA"], dtype=object)
    write_gzip(args.out / "calls.tsv.gz", ["locus", *samples],
               ((j, *labels[row]) for j, row in enumerate(matrices["calls"])))
    return dict(unitigs=width, loci=size, duplicated_unitigs=len(templates))
