"""Display coordinates on a single named assembly. Never used for distance tests."""
from collections import Counter, defaultdict
from dataclasses import dataclass

from .dataset import read_json


@dataclass(frozen=True)
class Position:
    # Local positions are 1-based. 'offset' is the zero-based contig start on the plot.
    contig: str
    offset: int
    bp: int
    start: int
    end: int
    inferred: bool = False
    left: str = ""
    right: str = ""

    @property
    def coordinate(self):
        return self.offset + self.bp - 1


def _choose(graph, requested):
    if requested is not None:
        if requested not in graph["samples"]:
            raise ValueError(f"Unknown reference sample {requested!r}. Use a sample ID from graph.json.")
        return requested
    coverage = Counter(s for locus in graph["loci"].values()
                       for s, copies in locus["copies"].items() if copies == 1)
    fragments = Counter(path["sample"] for path in graph["paths"])
    return min(graph["samples"], key=lambda s: (-coverage[s], fragments[s], s))


def _intervals(graph, reference, missing, reference_genes):
    """Match a missing locus to one observed, oriented reference junction.

    DBG cleaner records all anchor traversals, including those with empty
    interiors. Count each isolate just once per junction and facing end.
    """
    junctions = (graph.get("anchoring") or {}).get("junctions", [])
    if not junctions or not missing:
        return
    bits = {s: 1 << i for i, s in enumerate(graph["samples"])}
    votes, totals = defaultdict(int), defaultdict(int)
    sites, observed = defaultdict(set), defaultdict(list)
    targets = {g["id"]: g["locus"] for path in graph["paths"] for g in path["occurrences"]
               if g["locus"] in missing}
    for traversal in junctions:
        a, b = site = tuple(tuple(end) for end in traversal["ends"])
        bit = bits[traversal["sample"]]
        votes[site] |= bit
        totals[a] |= bit
        totals[b] |= bit
        if traversal["sample"] == reference:
            observed[site].append((traversal["left"], traversal["right"]))
        for occurrence in traversal["interior"]:
            if occurrence in targets:
                sites[targets[occurrence]].add(site)
    for key, candidates in sites.items():
        if len(candidates) != 1:
            yield key, None
            continue
        site, = candidates
        n = votes[site].bit_count()
        if n < 2 or any(2*n <= totals[end].bit_count() for end in site):
            continue
        if len(observed[site]) != 1:
            continue
        left, right = observed[site][0]
        if left in reference_genes and right in reference_genes:
            yield key, (reference_genes[left], reference_genes[right])


def reference_map(folder, requested):
    graph = read_json(folder/"graph.json")
    reference = _choose(graph, requested)
    families = {key: info["family"] for key, info in graph["loci"].items()}
    paths = sorted((p for p in graph["paths"] if p["sample"] == reference),
                   key=lambda p: (-p["length"], p["contig"]))
    contigs, positions, genes = {}, {}, {}
    offset = 0
    ambiguous = {key for key, info in graph["loci"].items() if info["copies"].get(reference, 0) > 1}
    for path in paths:
        name, length = path["contig"], path["length"]
        if not length:
            continue
        contigs[name] = dict(offset=offset, length=length, circular=path["circular"])
        for gene in path["occurrences"]:
            key = gene["locus"]
            if not key or key in ambiguous:
                continue
            start, end = gene["start"], gene["end"]
            positions[key] = Position(name, offset, (start+end)//2, start, end)
            genes[gene["id"]] = key
        offset += length
    if not positions:
        raise ValueError(f"No unique locus coordinates for {reference!r}. Choose another --reference.")

    # Only original, uniquely mapped endpoints may anchor an approximation.
    missing = families.keys() - positions.keys() - ambiguous
    for key, anchors in _intervals(graph, reference, missing, genes):
        if anchors is None:
            ambiguous.add(key)
            continue
        left, right = anchors
        a, b = positions[left], positions[right]
        if a.contig != b.contig or a.bp == b.bp:
            continue
        contig = contigs[a.contig]
        if a.bp > b.bp and not contig["circular"]:
            continue
        length = contig["length"]
        span = (b.bp-a.bp) % length
        midpoint = (a.bp-1+span//2) % length + 1
        positions[key] = Position(a.contig, a.offset, midpoint, a.bp, b.bp, True, left, right)
    return reference, contigs, families, positions, ambiguous
