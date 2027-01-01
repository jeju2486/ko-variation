"""Display coordinates on a single named assembly. Never used for distance tests."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import json

from .dataset import digest, read_json


@dataclass(frozen=True)
class Position:
    # Local positions are 1-based. 'offset' is the zero-based contig start on the plot.
    contig: str
    offset: int
    bp: int
    start: int | None
    end: int | None
    method: str = "reference"
    left: str = ""
    right: str = ""
    anchor: str = ""
    strand: str = ""
    centre: float | None = None

    @property
    def inferred(self):
        return self.method in ("between", "near", "midpoint", "region")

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


def _projection(data):
    """Preserve DBG cleaner's circular centres, including non-midpoint estimates."""
    ref = data["reference"]
    panel = ref.get("panel", False)
    name, size, mapped = ref["name"], ref["length"], ref["positions"]
    families = {key: info["family"] for key, info in data["loci"].items()}
    ambiguous = set(ref["ambiguous"])
    if (not isinstance(name, str) or not name or not isinstance(size, int) or size <= 0
            or (mapped.keys() | ambiguous) - families.keys() or ambiguous.intersection(mapped)):
        raise ValueError("Invalid DBG cleaner reference or locus set")
    for row in mapped.values():
        if not 0 <= row["centre"] < size:
            raise ValueError("Reference centre outside chromosome")

    def flank(key):
        if key not in mapped or mapped[key]["method"] != "exact":
            raise ValueError(f"Missing exact reference anchor {key}")
        return int(mapped[key]["centre"])+1

    positions = {}
    for key, row in mapped.items():
        method, centre = row["method"], row["centre"]
        bp = int(centre)+1
        if panel and method not in ("panel", "region"):
            raise ValueError(f"Invalid panel position method {method!r}")
        if method == "exact" or (panel and method == "panel"):
            start, end = row["start"], row["end"]
            if not (1 <= start <= size and 1 <= end <= size and row["strand"] in ("+", "-")):
                raise ValueError(f"Invalid reference span for {key}")
            p = Position(name, 0, bp, start, end, method, strand=row["strand"], centre=centre)
        elif panel and method == "region":
            start, end = row["start"], row["end"]
            if not (1 <= start <= size and 1 <= end <= size):
                raise ValueError(f"Invalid panel interval for {key}")
            p = Position(name, 0, bp, start, end, method, centre=centre)
        elif method == "between":
            left, right = row["left"], row["right"]
            p = Position(name, 0, bp, flank(left), flank(right), method, left, right, centre=centre)
        elif method == "near":
            anchor = row["anchor"]
            if bp != flank(anchor):
                raise ValueError(f"One-sided placement disagrees with anchor for {key}")
            p = Position(name, 0, bp, None, None, method, anchor=anchor, centre=centre)
        else:
            raise ValueError(f"Unknown DBG cleaner placement method {method!r}")
        positions[key] = p
    # A panel axis is a single contig of unspecified topology.
    contigs = {name: dict(offset=0, length=size, circular=None if panel else True)}
    if panel:
        contigs[name]["panel"] = True
    return name, contigs, families, positions, ambiguous


def reference_map(folder, requested, preview, dataset):
    """Read only the embedded JSON. Never load scripts or run the preview."""
    path = preview or folder.parent/"overview.html"
    if requested is None and (preview is not None or path.is_file()):
        marker = "const graph="
        with path.open(encoding="utf8") as stream:
            line = next((s for s in stream if s.startswith(marker+"{")), None)
        data = json.JSONDecoder().raw_decode(line, len(marker))[0] if line else {}
        del line
        if data.get("reference") is not None:
            if data.get("schema") != "dbg-cleaner-1":
                raise ValueError(f"Unsupported DBG cleaner preview schema in {path}")
            sha = digest(path)
            receipt = path.parent/".dbg-cleaner.json"
            stages = read_json(receipt)["stages"] if receipt.is_file() else {}
            recorded = stages.get("preview", {}).get("files", {}).get(path.name)
            if recorded:
                if recorded != sha or stages["graph"]["files"]["graph/graph.json"] != dataset:
                    raise ValueError(f"Reference preview or graph disagrees with receipt in {path.parent}")
            else:
                # Standalone previews have no receipt. Check the full sample and locus sets.
                graph = read_json(folder/"graph.json")
                expected = {k: (v["family"], len(v["copies"])) for k, v in graph["loci"].items()}
                observed = {k: (v["family"], v["count"]) for k, v in data["loci"].items()}
                if graph["samples"] != data["samples"] or expected != observed:
                    raise ValueError(f"Reference preview does not match graph in {folder}")
            return _projection(data), sha
        if preview is not None:
            raise ValueError(f"No DBG cleaner reference projection in {path}")
        del data
    return _sample_map(folder, requested), None


def _sample_map(folder, requested):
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
            positions[key] = Position(name, offset, ((start+end)//2-1)%length+1, start, (end-1)%length+1)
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
        positions[key] = Position(a.contig, a.offset, midpoint, a.bp, b.bp, "midpoint", left, right)
    return reference, contigs, families, positions, ambiguous
