"""Offline Option C view. Work exclusively from graph and saved fitted labels."""
from collections import Counter
import csv
import gzip
from importlib.resources import files
import json
import math
from typing import NamedTuple

from .cleaner import graph_folder
from .consensus_order import consensus
from .discovery_store import write_gzip


KINDS = ("carriage", "snp", "profile")
KIND_PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
LAYERS = ("Gene × gene", "SNP × SNP", "Profile × profile",
          "Gene × SNP", "Gene × profile", "SNP × profile")
PALETTE = ("#185ca1", "#f2f5f7", "#bf382b")


class Pair(NamedTuple):
    predictor: int
    response: int
    beta: float
    gap: int
    n: int
    test: str
    component: str
    layer: int
    measured: int


class ProfileMap:
    def __init__(self, args, features):
        self.out, self.limit, self.features = args.out, args.detail_limit, features
        arcs, self.families, ambiguous = consensus(graph_folder(args.input))
        self.order = [key for arc in arcs for key in arc]
        self.segments = {key: i for i, arc in enumerate(arcs, 1) for key in arc}
        self.ranks = {key: i for i, key in enumerate(self.order)}
        if len(self.ranks) != len(self.order):
            raise ValueError("Duplicate locus in DBG cleaner consensus order")
        self.rank = [self.ranks.get(f["locus"], -1) for f in features]
        self.ambiguous = ambiguous
        self.peaks, self.counts = {}, Counter()
        self.details, self.off_axis = [], []
        self.unplaced = self.failed_off_axis = 0

    def pair(self, item, beta):
        u, v = item["predictor_locus"], item["response_locus"]
        a, b = sorted(KINDS.index(self.features[i]["kind"]) for i in (u, v))
        layer = KIND_PAIRS.index((a, b))
        return Pair(u, v, beta, int(item["min_gap_bp"]), item["observations"],
                    item["test_id"], item["component"], layer, int(item["measured"]))

    def placed(self, items):
        """Keep unpositioned associations accessible, even if HTML details are limited."""
        with gzip.open(self.out/"unplaced.tsv.gz", "wt", encoding="utf8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            fields = ("family", "locus", "kind", "feature")
            writer.writerow([side+"_"+f for side in ("predictor", "response") for f in fields]
                            + ["beta", "minimum_gap_bp", "n", "test_id", "component", "placed_samples"])
            for item in items:
                ids = item["predictor_locus"], item["response_locus"]
                if all(self.rank[i] >= 0 for i in ids):
                    yield item
                    continue
                if item["beta_status"] != "OK":
                    self.failed_off_axis += 1
                    continue
                pair = self.pair(item, float(item["beta"]))
                if not math.isfinite(pair.beta):
                    raise ValueError("Nonfinite effect reported as OK")
                writer.writerow([self.features[i][f] for i in ids for f in fields]
                                + [*pair[2:7], pair.measured])
                self.unplaced += 1
                if self.unplaced <= self.limit:
                    self.off_axis.append(pair)

    def add(self, item, cell, beta):
        pair = self.pair(item, beta)
        key = (pair.layer, *cell, beta < 0)
        self.counts[key] += 1
        peak = self.peaks.get(key)
        if peak is None or abs(beta) > abs(peak.beta) or (beta == peak.beta and pair[:2] < peak[:2]):
            self.peaks[key] = pair
        if self.details is not None:
            if len(self.details) < self.limit:
                self.details.append(pair)
            else:
                self.details = None

    def write(self, meta):
        order = [[key, self.families[key], self.segments[key]] for key in self.order]
        write_gzip(self.out/"locus_order.tsv.gz", ["rank", "locus", "family", "segment", "status"],
                   ((self.ranks.get(key), key, self.families[key], self.segments.get(key),
                     "placed" if key in self.ranks else "ambiguous" if key in self.ambiguous else "unplaced")
                    for key in self.order + sorted(self.families.keys()-self.ranks.keys())))
        full = self.details is not None
        pairs = self.details if full else list(self.peaks.values())
        wanted = {i for group in (pairs, self.off_axis) for pair in group for i in pair[:2]}
        # One feature record per referenced ID, even for very long profiles.
        features = {i: dict(self.features[i], rank=self.rank[i]) for i in wanted}
        if not self.limit:
            for f in features.values():
                f.pop("source_alleles", None)
                f.pop("sites", None)
        cuts = [i for i in range(1, len(order)) if order[i][2] != order[i-1][2]]
        meta.update(profiles=True, consensus_order=True, placed_loci=len(order),
                    unplaced_loci=len(self.families)-len(order), unplaced=self.unplaced,
                    failed_unplaced=self.failed_off_axis, details=full, layers=LAYERS,
                    scale=4, palette=PALETTE, segments=cuts)
        data = dict(meta=meta, order=order, features=features, pairs=pairs,
                    weights=None if full else list(self.counts.values()), off=self.off_axis)
        template = files("ko_variation").joinpath("templates/profile_matrix.html").read_text(encoding="utf8")
        before, after = template.split("/*PROFILE_DATA*/")
        with (self.out/"matrix.html").open("w", encoding="utf8") as stream:
            stream.write(before)
            for part in json.JSONEncoder(separators=(",", ":"), allow_nan=False).iterencode(data):
                stream.write(part.replace("<", r"\u003c"))
            stream.write(after)
        paper(self.out/"paper.svg", meta, self.peaks)


def _colour(level):
    start, end = PALETTE[1], PALETTE[0 if level < 0 else 2]
    def channel(i):
        a, b = int(start[i:i+2], 16), int(end[i:i+2], 16)
        return round(a+(b-a)*abs(level)/100)
    return "#" + "".join(f"{channel(i):02x}" for i in (1, 3, 5))


def paper(path, meta, peaks):
    """A double-column SVG with editable text and one signed scale for all panels."""
    w, h = meta["width"], meta["height"]
    rows, cols = meta["rows"], meta["columns"]
    size = 138
    with path.open("w", encoding="utf8") as stream:
        def emit(line):
            stream.write(line+"\n")

        def text(x, y, value, size=8, anchor="start", weight=400):
            emit(f'<text x="{x:g}" y="{y:g}" font-size="{size}" text-anchor="{anchor}" '
                 f'font-weight="{weight}">{value}</text>')

        def axis(span, vertical):
            if not meta["placed_loci"]:
                return
            n = span[1]-span[0]
            for i in sorted({round(j*(n-1)/4) for j in range(5)}):
                pos = size*(i+.5)/n
                if vertical:
                    text(-4, pos+2.4, span[0]+i+1, 7, "end")
                else:
                    text(pos, size+10, span[0]+i+1, 7, "middle")
            for cut in meta["segments"]:
                if span[0] < cut < span[1]:
                    pos = size*(cut-span[0])/n
                    d = f"M0 {pos:g}h{size}" if vertical else f"M{pos:g} 0v{size}"
                    emit(f'<path d="{d}" stroke="#9eacb8" stroke-width=".4" stroke-dasharray="2 2"/>')

        emit('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="148mm" '
             'viewBox="0 0 540 444" font-family="Arial, sans-serif" fill="#193344">')
        emit('<title>Distal associations by feature type and consensus locus order</title>')
        emit('<rect width="540" height="444" fill="white"/>')
        panels = [{} for _ in LAYERS]
        for (layer, i, j, negative), pair in peaks.items():
            level = min(100, max(1, round(100*abs(pair.beta)/meta["scale"])))
            panels[layer].setdefault(-level if negative else level, []).append((i, j))
        for index, name in enumerate(LAYERS):
            emit(f'<g transform="translate({44+167*(index%3)} {22+175*(index//3)})">')
            text(-2, -7, chr(65+index), 11, weight=700)
            text(12, -7, name, 9, weight=700)
            emit(f'<rect width="{size}" height="{size}" fill="{PALETTE[1]}"/>')
            if rows == cols:
                emit(f'<path d="M0 0L{size} {size}" stroke="#cdd6dd" stroke-width=".8"/>')
            axis(rows, True)
            axis(cols, False)
            emit(f'<g transform="scale({size/w:.10g} {size/h:.10g})">')
            for level, cells in panels[index].items():
                emit(f'<path fill="{_colour(level)}" d="')
                for i, j in cells:
                    dual = (index, i, j, level >= 0) in peaks
                    shape = ("v1h1z" if level < 0 else "h1v1z") if dual else "h1v1h-1z"
                    stream.write(f"M{j} {i}{shape}")
                emit('"/>')
            emit('</g></g>')
        emit('<g transform="translate(11 178) rotate(-90)">')
        text(0, 0, "Relative locus order", 9, "middle", 700)
        emit('</g>')
        text(280, 362, "Relative locus order", 9, "middle", 700)
        emit(f'<defs><linearGradient id="beta"><stop stop-color="{PALETTE[0]}"/>'
             f'<stop offset=".5" stop-color="{PALETTE[1]}"/><stop offset="1" '
             f'stop-color="{PALETTE[2]}"/></linearGradient></defs>')
        text(34, 382, "Signed coefficient (β)", weight=700)
        emit('<rect x="34" y="388" width="140" height="7" fill="url(#beta)"/>')
        for i, tick in enumerate(("≤−4", "−2", "0", "+2", "≥+4")):
            text(34+35*i, 405, tick, 7, "middle")
        if rows == cols:
            text(201, 382, "Upper triangle    Positive β")
            text(201, 395, "Lower triangle    Negative β")
        else:
            text(201, 382, "Regional view")
            text(201, 395, "Red  +β     Blue  −β")
        text(201, 408, "Dashed lines       Segment breaks")
        text(367, 382, "Largest |β| per sign and cell", weight=700)
        text(367, 395, f'Minimum gap &gt; {int(meta["distal_bp"]):,} bp')
        text(367, 408, f'{meta["unplaced"]:,} unplaced labels excluded')
        note = "Ranks follow DBG cleaner consensus order. Blank cells have no displayed estimate."
        if not meta["placed_loci"]:
            note = "No supported consensus positions. See unplaced.tsv.gz for fitted pairs."
        text(34, 430, note, 7.5)
        emit('</svg>')
