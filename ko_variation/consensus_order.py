"""Display order only, matching DBG cleaner 0.4 segments and backbone.

Adapted from dbg_cleaner/anchors.py and layout.py, (c) 2026 jeju2486,
under the MIT license in LICENSE. Only the supported slots are needed.
"""
from collections import defaultdict

from .dataset import read_json


def _segments(path):
    """Break at an unknown family or tied start, including across a circular seam."""
    if path["unplaced"]:
        return
    genes = path["occurrences"]
    cuts = [i for i, g in enumerate(genes) if not g["family"] or "tied_start" in g["flags"]]
    if path["circular"] and cuts:
        start = cuts[0]
        genes = genes[start:] + genes[:start]
        cuts = [i-start for i in cuts]
    start = 0
    for stop in cuts + [len(genes)]:
        if stop > start:
            yield genes[start:stop], path["circular"] and not cuts
        start = stop+1


def _intervals(graph, anchors):
    bits = {s: 1 << i for i, s in enumerate(graph["samples"])}
    for path in graph["paths"]:
        for genes, circular in _segments(path):
            idx = [i for i, g in enumerate(genes) if g["family"] in anchors]
            if len(idx) < 2:
                continue
            if circular:
                idx.append(idx[0]+len(genes))
            for i, j in zip(idx, idx[1:]):
                a, b = genes[i], genes[j % len(genes)]
                left = (a["locus"], 3 if a["strand"] == "+" else 5)
                right = (b["locus"], 5 if b["strand"] == "+" else 3)
                route = []
                for k in range(i+1, j):
                    g = genes[k % len(genes)]
                    sign = 1 if g["strand"] == "+" else -1
                    route.append((g["locus"], sign if left < right else -sign))
                if left > right:
                    route.reverse()
                yield tuple(sorted((left, right))), tuple(route), bits[path["sample"]]


def consensus(folder):
    """Return segments, family names and ambiguous loci. Never guess missing positions."""
    graph = read_json(folder/"graph.json")
    families = {key: v["family"] for key, v in graph["loci"].items()}
    anchors = set(graph.get("anchoring", {}).get("retained", []))
    if not anchors or not graph.get("paths"):
        return [], families, set()
    votes, totals, routes = (defaultdict(int) for _ in range(3))
    contexts = defaultdict(set)
    for site, route, bit in _intervals(graph, anchors):
        votes[site] |= bit
        routes[site, route] |= bit
        for end in site:
            totals[end] |= bit
        for key, _ in route:
            if key:
                contexts[key].add(site)

    # Require a strict majority of distinct isolates at both facing ends.
    links = {}
    for (a, b), bits in votes.items():
        count = bits.bit_count()
        if count >= 2 and 2*count > max(totals[a].bit_count(), totals[b].bit_count()):
            links[a], links[b] = b, a
    ends = sorted((k, side) for k, f in families.items() if f in anchors for side in (3, 5))
    chains, seen = [], set()
    for key, entry in [end for end in ends if end not in links] + ends:
        chain = []
        while key not in seen:
            seen.add(key)
            chain.append((key, entry))
            other = links.get((key, 8-entry))
            if not other:
                break
            key, entry = other
        if len(chain) > 1:
            chains.append(chain)

    # Most-supported routes first, with the same tie break and seam as the preview.
    segments, slots = [], {}
    for chain in sorted(chains, key=lambda x: (-len(x), x)):
        arc = []
        for key, entry in chain:
            arc.append({key: None})
            end = (key, 8-entry)
            if end in links:
                slots[tuple(sorted((end, links[end])))] = key, arc[-1]
        segments.append(arc)
    ambiguous = {key for key, sites in contexts.items() if len(sites) > 1}
    for (site, route), _ in sorted(routes.items(), key=lambda x: (-x[1].bit_count(), str(x[0]))):
        if site in slots:
            start, slot = slots[site]
            if site[0][0] != start:
                route = reversed(route)
            for key, _ in route:
                if key and key not in ambiguous:
                    slot[key] = None
    return [[key for slot in arc for key in slot] for arc in segments], families, ambiguous
