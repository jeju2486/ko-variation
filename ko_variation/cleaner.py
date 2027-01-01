"""DBG cleaner 1 input contract. Bit i always refers to graph.samples[i]."""
from collections import defaultdict, namedtuple
import csv

from .dataset import digest, read_json

FILES = ("graph.json", "carriage.tsv", "alleles.tsv", "allele_callable.tsv",
         "intervals.tsv", "uncertainty.tsv")
MARKER_FILES = ("markers.tsv", "marker_callable.tsv", "hits.tsv")
Feature = namedtuple("Feature", "locus kind name")
Pattern = namedtuple("Pattern", "variant mask bits")


def graph_folder(folder):
    """Accept a runner directory or its graph child. Tool 1 manifests take priority."""
    if (folder/"manifest.json").is_file():
        return None
    for path in (folder, folder/"graph"):
        if (path/"graph.json").is_file():
            return path.absolute()
    return None


def mapped(graph):
    return bool(graph.get("markers") or graph.get("unitigs") or graph.get("matcher"))


def inputs(folder, graph):
    # 0.1.2 emits header-only tables without mapping. Preserve their original
    # digests on resume, but also accept an explicitly marker-free export.
    names = FILES + tuple(f for f in MARKER_FILES if mapped(graph) or (folder/f).exists())
    return {name: digest(folder/name) for name in names}


def matrix(folder, name, samples, expected):
    rows = {}
    with (folder / (name + ".tsv")).open(encoding="utf8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if next(reader, None) != ["id", *samples]:
            raise ValueError(f"{name}: expected graph sample order")
        for row in reader:
            if (len(row) != len(samples)+1 or row[0] in rows or
                    not set(row[1:]) <= {"0", "1"}):
                raise ValueError(f"{name}: malformed or duplicate row")
            rows[row[0]] = int("".join(row[:0:-1]), 2)
    if rows.keys() != expected.keys():
        raise ValueError(f"{name}: IDs disagree with graph")
    return rows


def retained(bits, mask, maf):
    minor = min(bits.bit_count(), (mask ^ bits).bit_count())
    return minor > 0 and minor / mask.bit_count() >= maf


def load(folder, maf, graph=None, *, analysis=None):
    g = read_json(folder/"graph.json") if graph is None else graph
    samples = g["samples"]
    if (g["schema"] != "dbg-cleaner-1" or len(samples) < 4 or
            len(set(samples)) != len(samples) or not all(samples)):
        raise ValueError("Expected dbg-cleaner-1 and at least four distinct samples")
    loci, alleles, markers = g["loci"], g["alleles"], g.get("markers", {})
    carriage = matrix(folder, "carriage", samples, loci)
    callable_a = matrix(folder, "allele_callable", samples, loci)
    full = (1 << len(samples))-1
    callable_c = None
    if "species_map" in g:
        callable_c = matrix(folder.parent/"carriage", "carriage_callable", samples, loci)

    def optional_matrix(name):
        if mapped(g) or (folder/(name+".tsv")).exists():
            return matrix(folder, name, samples, markers)
        return {}

    groups = defaultdict(list)

    def add(locus, kind, name, bits, mask):
        if locus not in loci or (kind != "carriage" and (bits | mask) & ~carriage[locus]):
            raise ValueError(f"{name}: inconsistent parent carriage")
        bits &= mask
        if retained(bits, mask, maf):
            groups[Pattern(kind != "carriage", mask, bits)].append(Feature(locus, kind, name))

    index = {s: i for i, s in enumerate(samples)}
    for locus, info in loci.items():
        copies = info["copies"]
        if not copies.keys() <= index.keys() or carriage[locus] != sum(1 << index[s] for s in copies):
            raise ValueError(f"{locus}: inconsistent copies")
        excluded = set(info["masked_carriers"])
        resolved = sum(1 << index[s] for s, n in copies.items() if n == 1 and s not in excluded)
        if callable_a[locus] != resolved:
            raise ValueError(f"{locus}: inconsistent allele mask")
        mask = full
        if callable_c is not None:
            mask = callable_c[locus]
            covered = info.get("region_covered", "")
            # An unresolved copy can further restrict a covered zero. A detected
            # copy stays positive even when its allele cannot be resolved.
            if (len(covered) != len(samples) or set(covered) - {"0", "1"} or
                    mask & ~int(covered[::-1], 2) or carriage[locus] & ~mask):
                raise ValueError(f"{locus}: inconsistent regional carriage mask")
        add(locus, "carriage", locus, carriage[locus], mask)

    seen = defaultdict(int)
    allele_calls = matrix(folder, "alleles", samples, alleles)
    for name, bits in allele_calls.items():
        locus = alleles[name]["locus"]
        if locus not in loci or seen[locus] & bits & callable_a[locus]:
            raise ValueError(f"{name}: invalid or conflicting allele")
        seen[locus] |= bits
        if analysis is None:
            add(locus, "allele", name, bits, callable_a[locus])
    if any(mask & ~seen[locus] for locus, mask in callable_a.items()):
        raise ValueError("Missing allele in callable sample")
    if analysis is not None:
        analysis.add_variants(g, callable_a, allele_calls, maf, add)
    else:
        callable_m = optional_matrix("marker_callable")
        for name, bits in optional_matrix("markers").items():
            marker = markers[name]
            locus = marker["locus"]
            if (locus not in loci or callable_m[name] & ~callable_a[locus] or
                    any(a not in alleles or alleles[a]["locus"] != locus for a in marker["alleles"])):
                raise ValueError(f"{name}: invalid marker parent or mask")
            add(locus, "marker", name, bits, callable_m[name])

    spans = defaultdict(list)
    path_calls = dict.fromkeys(alleles, 0)
    for path in g["paths"]:
        i = index[path["sample"]]
        for occurrence in path["occurrences"]:
            locus = occurrence.get("locus")
            if not locus:
                continue
            start, end = occurrence["start"], occurrence["end"]
            size = path["length"]
            limit = start+size-1 if path["circular"] else size
            if (locus not in loci or path["sample"] not in loci[locus]["copies"] or
                    not 1 <= start <= size or not start <= end <= limit):
                raise ValueError("Invalid locus placement")
            allele = occurrence["allele"]
            if allele:
                if allele not in alleles or alleles[allele]["locus"] != locus:
                    raise ValueError("Invalid allele placement")
                path_calls[allele] |= 1 << i
            spans[locus, i].append((path["contig"], start, end,
                                    path["length"] if path["circular"] else None))
    if path_calls != allele_calls:
        raise ValueError("Allele calls disagree with graph paths")
    for locus, info in loci.items():
        for s, count in info["copies"].items():
            if len(spans[locus, index[s]]) != count:
                raise ValueError(f"{locus}: inconsistent path copy count")
    order = sorted(groups, key=lambda p: (p.variant, min(groups[p])))
    return samples, [(p, sorted(groups[p])) for p in order], dict(spans)


def distance(spans, a, b, positive, cutoff):
    """Minimum CDS gap, reporting incomplete placement evidence explicitly."""
    best = None
    observed = total = 0
    while positive:
        bit = positive & -positive
        positive ^= bit
        i = bit.bit_length()-1
        total += 1
        known = False
        for contig, start, end, circle in spans.get((a, i), ()):
            for other, left, right, _ in spans.get((b, i), ()):
                if other != contig:
                    continue
                known = True
                gap = max(0, left-end-1, start-right-1)
                if circle:
                    # DBG cleaner uses virtual ends beyond the origin for wrapped CDSs.
                    gap = max(0, min(gap, circle-max(end, right)+min(start, left)-1))
                best = gap if best is None else min(best, gap)
        observed += known
    status = "unresolved"
    if best is not None:
        if best <= cutoff:
            status = "proximal"
        elif observed == total:
            status = "distal"
    return best, observed, total, status
