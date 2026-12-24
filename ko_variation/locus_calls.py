"""Read assembly manifests and locate exact unitig sequences on either strand."""
from __future__ import annotations

import csv
import gzip

import numpy as np

UNCHECKED = -2
HIT = np.dtype([("uid", "<i4"), ("contig", "<i4"), ("start", "<i8"), ("reverse", "?")])
DNA = frozenset("ACGT")
RC = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence):
    return sequence.translate(RC)[::-1]


def manifest(path, samples=None):
    """Require a deliberate choice between an assembly and an unchecked sample."""
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        rows.fieldnames = [h.strip() for h in rows.fieldnames or ()]
        if (not {"sample", "assembly"}.issubset(rows.fieldnames) or
                any(rows.fieldnames.count(h) > 1 for h in ("sample", "assembly", "complete", "circular"))):
            raise ValueError("Manifest requires unique headings including sample and assembly")
        for row in rows:
            name = (row["sample"] or "").strip()
            if samples is not None and name and name not in samples:
                continue
            file = (row["assembly"] or "").strip()
            complete = (row.get("complete") or "").strip().lower() or "0"
            complete = {"true":"1", "false":"0", "yes":"1", "no":"0"}.get(complete, complete)
            circles = frozenset(c.strip() for c in (row.get("circular") or "").split(",") if c.strip())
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
    opener = gzip.open if path.suffix.lower() == ".gz" else open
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
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as source:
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
