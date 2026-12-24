"""Population-level locus correspondence from Panaroo families and assembly hits."""
from collections import Counter, defaultdict
import csv

import numpy as np

from .locus_calls import DNA, reverse_complement, occurrences


def prepare_genes(folder, samples, work):
    """Join Panaroo annotation IDs within each sample. Spool CDS DNA once."""
    index = {s: i for i, s in enumerate(samples)}
    families = defaultdict(dict)
    with (folder / "gene_presence_absence.csv").open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle)
        header = [h.strip() for h in next(rows, [])]
        headings = Counter(header)
        if not header or header[0] != "Gene" or any(headings[s] > 1 for s in samples):
            raise ValueError("Invalid Panaroo Gene column or duplicate sample headings")
        absent = set(samples).difference(header)
        if absent:
            raise ValueError(f"Unmatched Panaroo samples: {sorted(absent)[:5]}")
        cols = [(i, families[s]) for i, s in enumerate(header) if s in index]
        for row in rows:
            if not row or not any(row):
                continue
            if len(row) != len(header) or not row[0]:
                raise ValueError(f"Invalid Panaroo family row {rows.line_num}")
            for i, lookup in cols:
                for aid in row[i].split(";"):
                    aid = aid.strip()
                    if aid and lookup.setdefault(aid, row[0]) != row[0]:
                        raise ValueError(f"Ambiguous annotation ID {aid} in {header[i]}")

    # Keep a small number of writers open even on machines with low file limits.
    writers = {}
    counts = Counter()
    try:
        with (folder / "gene_data.csv").open(encoding="utf-8-sig", newline="") as handle:
            rows = csv.reader(handle)
            header = [h.strip() for h in next(rows, [])]
            fields = [k for k in ("annotation_id", "clustering_id") if k in header]
            if not fields or not {"gff_file", "dna_sequence"}.issubset(header):
                raise ValueError("Panaroo gene_data.csv requires gff_file, dna_sequence and an annotation or clustering ID")
            columns = [header.index(k) for k in ("gff_file", "dna_sequence", *fields)]
            required = max(columns)
            for row in rows:
                if not row:
                    continue
                sample = row[columns[0]].strip() if len(row) > columns[0] else ""
                if sample not in index:
                    continue
                if len(row) <= required:
                    raise ValueError(f"Incomplete Panaroo gene data row {rows.line_num}")
                dna = row[columns[1]].strip()
                ids = [row[i].strip() for i in columns[2:] if row[i].strip()]
                lookup = families[sample]
                name = next((lookup[aid] for aid in ids if aid in lookup), None)
                if not name:
                    # Panaroo adds QC suffixes in the non-Roary table.
                    name = next((lookup[aid+s] for aid in ids for s in ("_len", "_pseudo", "_len_pseudo", "_stop")
                                 if aid+s in lookup), None)
                if not name or not dna or not set(dna.upper()) <= DNA:
                    continue
                if sample not in writers:
                    if len(writers) == 32:
                        writers.pop(next(iter(writers))).close()
                    writers[sample] = (work / f"genes-{index[sample]}").open("a", encoding="utf8")
                writers[sample].write(f"{name}\t{dna.upper()}\n")
                counts[sample] += 1
    finally:
        for w in writers.values():
            w.close()
    if not counts:
        raise ValueError("No Panaroo gene_data.csv entries match the requested sample and family IDs")
    return counts


def anchor_positions(path, genome, circles):
    """Use only families with one CDS and one exact, unambiguous physical placement."""
    import ahocorasick
    if not path.exists() or not genome:
        return {}
    genes = defaultdict(list)
    with path.open(encoding="utf8") as source:
        for line in source:
            family, dna = line.rstrip().split("\t")
            genes[family].append(dna)
    by_dna = defaultdict(list)
    for name, sequences in genes.items():
        if len(sequences) == 1:
            seq = sequences[0]
            by_dna[min(seq, reverse_complement(seq))].append(name)
    machine = ahocorasick.Automaton()
    names = []
    longest = 0
    for seq, family in by_dna.items():
        if len(family) != 1:
            continue
        longest = max(longest, len(seq))
        for strand in {seq, reverse_complement(seq)}:
            machine.add_word(strand, (len(names), len(seq), False))
        names.append((family[0], len(seq)))
    if not names:
        return {}
    machine.make_automaton()
    placements = {}
    for uid, cid, start, _ in occurrences(machine, genome, circles, longest):
        placements[uid] = None if uid in placements else (cid, start)
    anchors = defaultdict(list)
    for uid, hit in placements.items():
        if hit is not None:
            cid, start = hit
            name, length = names[uid]
            anchors[cid].append((start, start+length, name))
    return {cid: sorted(records) for cid, records in anchors.items()}


# Nearest first on each side. Empty arms indicate missing evidence.
EMPTY = ("", (), ())
SPAN = 3
EXTENSION = 8


def neighbourhoods(genes, length, circular):
    """Partition the contig at gene boundaries into constant-context intervals."""
    events = defaultdict(list)
    for start, end, family in genes:
        events[start].append((family, 1))
        events[min(length, end)].append((family, -1))
        if end > length:
            events[0].append((family, 1))
            events[end-length].append((family, -1))
    events.setdefault(0, [])
    boundaries = np.array([g[0] for g in genes])
    order = [g[2] for g in genes]
    indices = {name: i for i, name in enumerate(order)}
    active = set()
    starts, contexts = [], []
    for point in sorted(events):
        if point == length:
            continue
        for name, delta in events[point]:
            if delta > 0:
                active.add(name)
            else:
                active.discard(name)
        if len(active) > 1:
            context = EMPTY
        else:
            centre = next(iter(active), "")
            right = idx = indices[centre] if centre else int(np.searchsorted(boundaries, point, side="right"))
            right += bool(centre)

            def arm(start, step):
                for depth in range(min(EXTENSION, len(order)-bool(centre))):
                    i = start+step*depth
                    if not circular and not 0 <= i < len(order):
                        break
                    yield order[i % len(order)]
            context = (centre, tuple(arm(idx-1, -1)), tuple(arm(right, 1)))
        starts.append(point)
        contexts.append(context)
    return starts, contexts


def label_hits(hits, sizes, genome, circles, anchors, palindrome):
    """Encode many hits in the same interval with one shared context ID."""
    codes = np.zeros(len(hits), dtype=np.int32)
    dictionary = {EMPTY: 0}
    adjacencies = Counter()
    bounds = np.searchsorted(hits["contig"], np.arange(len(genome)+1))
    for cid, (name, dna) in enumerate(genome.items()):
        genes = anchors.get(cid, [])
        if not genes:
            continue
        chain = [g[2] for g in genes]
        if name in circles and len(chain) > 2:
            chain.append(chain[0])
        adjacencies.update({tuple(sorted(edge)) for edge in zip(chain, chain[1:])})
        region = slice(bounds[cid], bounds[cid+1])
        group = hits[region]
        if not len(group):
            continue
        points, contexts = neighbourhoods(genes, len(dna), name in circles)
        table = []
        for key in contexts:
            flipped = (key[0], key[2], key[1])
            table.append([dictionary.setdefault(k, len(dictionary)) for k in (key, flipped, min(key, flipped))])
        uid = group["uid"]
        centre = (group["start"] + (sizes[uid]-1)//2 + (group["reverse"] & (sizes[uid]%2 == 0))) % len(dna)
        orient = np.where(palindrome[uid], 2, group["reverse"].astype(int))
        codes[region] = np.asarray(table)[np.searchsorted(points, centre, side="right")-1, orient]
    return codes, list(dictionary), adjacencies


def compatible(a, b):
    """Permit an insertion between shared anchors. Contradictory arms veto a match."""
    if a[0] and b[0] and a[0] != b[0]:
        return False
    support = bool(a[0] and a[0] == b[0])
    for left, right in zip(a[1:], b[1:]):
        if left and right:
            if left[0] not in right[:SPAN] and right[0] not in left[:SPAN]:
                return False
            support = True
    return support


def extension_agrees(key, candidate):
    """Compare additional shared anchors when the immediate flanks tie."""
    for a, b in zip(key[1:], candidate[1:]):
        while a and b and a[0] == b[0]:
            a, b = a[1:], b[1:]
        if a and b and a[0] not in b[:SPAN] and b[0] not in a[:SPAN]:
            return False
    return True


def separated_arms(a, b):
    """Extend tied inner flanks to their first disagreement, allowing a short insertion."""
    if not a or not b or a[0] != b[0]:
        return False
    while a and b and a[0] == b[0]:
        a, b = a[1:], b[1:]
    return bool(a and b and not set(a[:SPAN-1]).intersection(b[:SPAN-1]))


def classify(counts):
    """Return ordered locus prototypes and (slot, evidence) for each observed context.

    Two-sided evidence seeds loci. Require agreement with every member of
    a group to avoid joining incompatible neighbourhoods via a bridge.
    """
    ordered = sorted((k for k in counts if k != EMPTY), key=lambda k: (-counts[k], k))
    seeds = [k for k in ordered if k[1] and k[2]]
    if not seeds:
        # Partial observations on opposite contig ends cannot alone show that
        # two different locations exist. A shared coding family can link them.
        if (any(k[1] for k in ordered) and any(k[2] for k in ordered)
                and not (len({k[0] for k in ordered}) == 1 and all(k[0] for k in ordered))):
            return [EMPTY], {}
        seeds = ordered
    groups = []
    for key in seeds:
        matches = [g for g in groups if all(compatible(key, v) for v in g)]
        # Split otherwise identical immediate neighbourhoods only if the
        # longer flanks give independent conflicting evidence on both sides.
        matches = [g for g in matches if not any(
            all(separated_arms(a, b)
                for a, b in zip(key[1:], v[1:])) for v in g)]
        if not matches:
            groups.append([key])
        elif len(matches) == 1:
            matches[0].append(key)
    groups.sort(key=lambda g: min(g))
    labels = {}
    for key in ordered:
        matches = [i for i, group in enumerate(groups) if all(compatible(key, v) for v in group)]
        if len(matches) > 1:
            matches = [i for i in matches if all(extension_agrees(key, v) for v in groups[i])]
        if len(matches) == 1:
            labels[key] = (matches[0], 1 if key[1] and key[2] else 2)
    if len(groups) == 1:
        labels[EMPTY] = (0, 3)
    return [g[0] for g in groups] or [EMPTY], labels


def family_order(edges, families):
    """Display only. Greedily link path ends by decreasing population support."""
    paths = {f: [f] for f in families}
    ends = dict(paths)
    for (x, y), _ in sorted(edges.items(), key=lambda e: (-e[1], e[0])):
        a, b = ends.get(x), ends.get(y)
        if not a or not b or a is b:
            continue
        if a[-1] != x:
            a.reverse()
        if b[0] != y:
            b.reverse()
        ends.pop(x)
        ends.pop(y)
        a.extend(b)
        ends[a[0]] = ends[a[-1]] = a
    chains = {min(tuple(p), tuple(reversed(p))) for p in ends.values()}
    return {f: i for i, f in enumerate(f for path in sorted(chains) for f in path)}
