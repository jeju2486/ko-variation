"""Offline Option C view. Work exclusively from graph and saved fitted labels."""
from collections import Counter
import csv
import gzip
from importlib.resources import files
import json
import math
from typing import NamedTuple
from xml.sax.saxutils import escape

from .cleaner import graph_folder
from .reference_map import reference_map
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
    def __init__(self, args, features, dataset):
        self.out, self.limit, self.features = args.out, args.detail_limit, features
        mapping, self.preview_sha = reference_map(
            graph_folder(args.input), args.reference, args.reference_preview, dataset)
        self.reference, self.contigs, self.families, self.positions, self.ambiguous = mapping
        self.source = "DBG cleaner" if self.preview_sha else "graph sample"
        self.methods = Counter(p.method for p in self.positions.values())
        self.length = sum(c["length"] for c in self.contigs.values())
        self.order = sorted(self.positions, key=lambda k: (self.positions[k].coordinate, k))
        self.ranks = {key: i for i, key in enumerate(self.order)}
        self.coordinates = [self.positions[f["locus"]].coordinate if f["locus"] in self.positions
                            else -1 for f in features]
        self.peaks, self.counts = {}, Counter()
        self.details, self.off_axis = [], []
        self.unplaced = self.failed_off_axis = 0
        print(f"[visualise] {self.source} · {self.reference} · {self.length:,} bp · "
              + " · ".join(f"{n:,} {k}" for k, n in sorted(self.methods.items()))
              + f" · {len(self.families)-len(self.order):,} off map")

    def span(self, ranks):
        """Map a rank selection to a bp window, keeping loci tied at either edge."""
        lo, hi = ranks
        start = self.positions[self.order[lo]].coordinate if lo else 0
        end = self.positions[self.order[hi-1]].coordinate+1 if hi < len(self.order) else self.length
        return start, end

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
                if all(self.coordinates[i] >= 0 for i in ids):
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

    def order_rows(self):
        for i, key in enumerate(self.order):
            p = self.positions[key]
            yield (i, key, self.families[key], "inferred" if p.inferred else "reference",
                   self.reference, p.contig, p.bp, p.coordinate+1, p.start, p.end, p.left, p.right,
                   p.method, p.anchor, p.strand, p.centre)
        for key in sorted(self.families.keys()-self.ranks.keys()):
            status = "ambiguous" if key in self.ambiguous else "unplaced"
            yield (None, key, self.families[key], status, self.reference, *([None]*11))

    def write(self, meta):
        order = [dict(locus=k, family=self.families[k], inferred=self.positions[k].inferred,
                      **vars(self.positions[k])) for k in self.order]
        write_gzip(self.out/"locus_order.tsv.gz",
                   ["rank", "locus", "family", "status", "reference", "contig", "contig_bp",
                    "display_bp", "start_bp", "end_bp", "left_locus", "right_locus",
                    "method", "anchor_locus", "strand", "reference_centre_0based"], self.order_rows())
        full = self.details is not None
        pairs = self.details if full else list(self.peaks.values())
        wanted = {i for group in (pairs, self.off_axis) for pair in group for i in pair[:2]}
        # One feature record per referenced ID, even for very long profiles.
        features = {i: dict(self.features[i], rank=self.ranks.get(self.features[i]["locus"], -1),
                            coordinate=self.coordinates[i]) for i in wanted}
        if not self.limit:
            for f in features.values():
                f.pop("source_alleles", None)
                f.pop("sites", None)
        cuts = [c["offset"] for c in self.contigs.values() if c["offset"]]
        meta.update(profiles=True, reference=self.reference, contigs=self.contigs,
                    coordinate_source=self.source, preview_sha256=self.preview_sha, methods=self.methods,
                    length_bp=self.length, coordinate_unit="bp", placed_loci=len(order),
                    inferred_loci=sum(p.inferred for p in self.positions.values()),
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
        paper(self.out/"paper.svg", meta, self.peaks, features, order)


def _colour(level):
    start, end = PALETTE[1], PALETTE[0 if level < 0 else 2]
    def channel(i):
        a, b = int(start[i:i+2], 16), int(end[i:i+2], 16)
        return round(a+(b-a)*abs(level)/100)
    return "#" + "".join(f"{channel(i):02x}" for i in (1, 3, 5))


def paper(path, meta, peaks, features, order):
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

        def axis(span, vertical, inferred):
            n = span[1]-span[0]
            digits = min(6, max(2, math.ceil(math.log10(4e6/n))))
            steps = min(n, 2 if digits > 3 else 4)
            for i in range(steps+1):
                pos = size*i/steps
                tick = f"{(span[0]+n*i/steps)/1e6:.{digits}f}"
                if vertical:
                    text(-3, pos+2.4, tick, 6 if digits > 3 else 7, "end")
                else:
                    text(pos, size+10, tick, 6 if digits > 3 else 7, "middle")
            cuts = [t for t in meta["segments"] if span[0] < t < span[1]]
            length = size if len(cuts) <= 12 else 6
            for cut in cuts:
                pos = size*(cut-span[0])/n
                d = f"M0 {pos:g}h{length}" if vertical else f"M{pos:g} {size}v-{length}"
                emit(f'<path d="{d}" stroke="#9eacb8" stroke-width=".4" stroke-dasharray="2 2"/>')
            for bp, method in sorted(inferred):
                pos = size*(bp+.5-span[0])/n
                x, y = (size+2.7, pos) if vertical else (pos, -2.7)
                if method == "near":
                    emit(f'<path d="M{x:g} {y-2:g}l2 3.5h-4z"/>')
                else:
                    emit(f'<circle cx="{x:g}" cy="{y:g}" r="1.5" fill="white" '
                         'stroke="#193344" stroke-width=".7"/>')

        emit('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="148mm" '
             'viewBox="0 0 540 444" font-family="Arial, sans-serif" fill="#193344">')
        emit('<title>Distal associations by feature type and reference position</title>')
        emit('<rect width="540" height="444" fill="white"/>')
        panels = [{} for _ in LAYERS]
        marks = [(set(), set()) for _ in LAYERS]
        for (layer, i, j, negative), pair in peaks.items():
            level = min(100, max(1, round(100*abs(pair.beta)/meta["scale"])))
            panels[layer].setdefault(-level if negative else level, []).append((i, j))
            endpoints = sorted((features[u] for u in pair[:2]), key=lambda f: f["rank"], reverse=negative)
            for ticks, f in zip(marks[layer], endpoints):
                placement = order[f["rank"]]
                if placement["inferred"]:
                    ticks.add((f["coordinate"], placement["method"]))
        for index, name in enumerate(LAYERS):
            emit(f'<g transform="translate({44+167*(index%3)} {22+175*(index//3)})">')
            text(-2, -7, chr(65+index), 11, weight=700)
            text(12, -7, name, 9, weight=700)
            emit(f'<rect width="{size}" height="{size}" fill="{PALETTE[1]}"/>')
            if rows == cols:
                emit(f'<path d="M0 0L{size} {size}" stroke="#cdd6dd" stroke-width=".8"/>')
            axis(rows, True, marks[index][0])
            axis(cols, False, marks[index][1])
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
        text(0, 0, "Reference position (Mb)", 9, "middle", 700)
        emit('</g>')
        text(280, 362, "Reference position (Mb)", 9, "middle", 700)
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
        if meta["segments"]:
            text(201, 408, "Dashed lines       Contig breaks")
        text(367, 382, "Largest |β| per sign and cell", weight=700)
        text(367, 395, f'Minimum gap &gt; {int(meta["distal_bp"]):,} bp')
        text(367, 408, f'{meta["unplaced"]:,} unplaced labels excluded')
        reference = escape(str(meta["reference"]))
        if meta["preview_sha256"]:
            counts = meta["methods"]
            detail = (f'{meta["length_bp"]:,} bp   ·   {counts["exact"]:,} exact   ·   '
                      f'{counts["between"]:,} between anchors   ·   {counts["near"]:,} one-sided')
            legend = "Peak positions on top and right   ○ Between two anchors     ▲ At one anchor     Exact matches have no margin mark."
        else:
            detail = f'{len(meta["contigs"]):,} contig(s) in descending length order'
            legend = "Open circles on top and right mark inferred interval midpoints. Blank cells have no displayed estimate."
        text(34, 423, f'{meta["coordinate_source"]}   ·   {reference}   ·   {detail}', 7.5)
        text(34, 435, legend, 7.5)
        emit('</svg>')
