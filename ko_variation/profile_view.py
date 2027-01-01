"""Offline Option C view. Keep saved score evidence separate from distal refits."""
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
PANELS = ("Gene × gene", "Gene × variant", "Variant × variant")
PROFILE_PANELS = ("Gene × gene", "Gene × profile", "Profile × profile")
PALETTE = ("#135699", "#ffffff", "#bc261f")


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
    def __init__(self, args, features, dataset, include_snps):
        self.out, self.limit, self.features = args.out, args.detail_limit, features
        self.results = args.results
        self.include_snps = include_snps
        if not include_snps and any(f["kind"] not in ("carriage", "profile") for f in features):
            raise ValueError("Expected only carriage and allele profiles in this feature table")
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

    def layer(self, u, v):
        a, b = sorted(KINDS.index(self.features[i]["kind"]) for i in (u, v))
        return KIND_PAIRS.index((a, b)) if self.include_snps else int(a != 0) + int(b != 0)

    def pair(self, item, beta):
        u, v = item["predictor_locus"], item["response_locus"]
        return Pair(u, v, beta, int(item["min_gap_bp"]), item["observations"],
                    item["test_id"], item["component"], self.layer(u, v), int(item["measured"]))

    def evidence(self, meta):
        """Export every significant label, retaining class-specific peaks for large maps."""
        ids = {(f["locus"], f["kind"], f["feature"]): i for i, f in enumerate(self.features)}
        rows, cols = meta["rows"], meta["columns"]
        details, off, peaks, weights = [], [], {}, Counter()
        totals = {k: Counter() for k in ("distal", "partial", "proximal", "unknown")}

        def location(i):
            locus = self.features[i]["locus"]
            p = self.positions.get(locus)
            if p is None:
                return None, "ambiguous" if locus in self.ambiguous else "unplaced"
            return p.coordinate+1, p.method

        path = self.out/"evidence.tsv.gz"
        with gzip.open(self.results/"conditional.tsv.gz", "rt", encoding="utf8", newline="") as src, \
                gzip.open(path, "wt", encoding="utf8", newline="") as dest:
            reader = csv.DictReader(src, delimiter="\t")
            writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
            writer.writerow([*reader.fieldnames, "evidence", "placement_fraction", "predictor_display_bp",
                             "predictor_method", "response_display_bp", "response_method", "map_status"])
            for row in reader:
                if row["status"] != "OK":
                    continue
                u, v = (ids[row[s+"_locus"], row[s+"_kind"], row[s]] for s in ("predictor", "response"))
                gap = int(row["minimum_gap_bp"]) if row["minimum_gap_bp"] else None
                placed, positive = int(row["placed_samples"]), int(row["positive_samples"])
                kind = row["distance"]
                if kind == "unresolved":
                    kind = "partial" if placed else "unknown"
                if not 0 <= placed <= positive or not positive or (gap is None) != (placed == 0):
                    raise ValueError("Inconsistent placement counts for "+row["test_id"])
                p = float(row["p_score"])
                if not 0 <= p <= 1:
                    raise ValueError("Invalid score probability")
                neg = float(row["beta_score"]) < 0
                strength = math.copysign(-math.log10(p) if p else 324, -1 if neg else 1)
                fit = float(row["beta"]) if row["effect_status"] == "OK" else None
                layer = self.layer(u, v)
                pair = (u, v, strength, gap, int(row["n"]), row["test_id"], row["component"],
                        layer, placed, positive, kind, p, fit)
                y, x = sorted((self.coordinates[u], self.coordinates[v]), reverse=neg)
                if min(y, x) < 0:
                    status = "unplaced"
                    if len(off) < self.limit:
                        off.append(pair)
                elif rows[0] <= y < rows[1] and cols[0] <= x < cols[1]:
                    status = "mapped"
                    i = (y-rows[0])*meta["height"]//(rows[1]-rows[0])
                    j = (x-cols[0])*meta["width"]//(cols[1]-cols[0])
                    key = kind, layer, i, j, neg
                    weights[key] += 1
                    if key not in peaks or p < peaks[key][11]:
                        peaks[key] = pair
                    if details is not None:
                        if len(details) < self.limit:
                            details.append(pair)
                        else:
                            details = None
                else:
                    status = "outside_region"
                totals[kind][status] += 1
                writer.writerow([*row.values(), kind, placed/positive, *location(u), *location(v), status])
        meta.update(evidence=totals, evidence_file=path.name)
        print("[visualise] Significant labels · " + " · ".join(
            f"{sum(counts.values()):,} {kind}" for kind, counts in totals.items()))
        return dict(pairs=details if details is not None else list(peaks.values()), off=off,
                    weights=None if details is not None else list(weights.values()))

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
        scores = self.evidence(meta)
        wanted = {i for group in (pairs, self.off_axis, scores["pairs"], scores["off"])
                  for pair in group for i in pair[:2]}
        # One feature record per referenced ID, even for very long profiles.
        features = {i: dict(self.features[i], rank=self.ranks.get(self.features[i]["locus"], -1),
                            coordinate=self.coordinates[i]) for i in wanted}
        if not self.limit:
            for f in features.values():
                f.pop("source_alleles", None)
                f.pop("sites", None)
        cuts = [c["offset"] for c in self.contigs.values() if c["offset"]]
        meta.update(profiles=True, reference=self.reference, contigs=self.contigs,
                    panel_axis=any(c.get("panel") for c in self.contigs.values()),
                    coordinate_source=self.source, preview_sha256=self.preview_sha, methods=self.methods,
                    length_bp=self.length, coordinate_unit="bp", placed_loci=len(order),
                    inferred_loci=sum(p.inferred for p in self.positions.values()),
                    unplaced_loci=len(self.families)-len(order), unplaced=self.unplaced,
                    failed_unplaced=self.failed_off_axis, details=full, include_snps=self.include_snps,
                    layers=LAYERS if self.include_snps else PROFILE_PANELS,
                    scale=4, palette=PALETTE, segments=cuts,
                    paper_files=["paper.svg", "paper_caption.txt"])
        if self.include_snps:
            meta["paper_files"].append("paper_layers.svg")
        data = dict(meta=meta, order=order, features=features, pairs=pairs, scores=scores,
                    weights=None if full else list(self.counts.values()), off=self.off_axis)
        template = files("ko_variation").joinpath("templates/profile_matrix.html").read_text(encoding="utf8")
        before, after = template.split("/*PROFILE_DATA*/")
        with (self.out/"matrix.html").open("w", encoding="utf8") as stream:
            stream.write(before)
            for part in json.JSONEncoder(separators=(",", ":"), allow_nan=False).iterencode(data):
                stream.write(part.replace("<", r"\u003c"))
            stream.write(after)
        if not self.include_snps:
            paper(self.out/"paper.svg", meta, self.peaks, features, order, PROFILE_PANELS)
            caption(self.out/"paper_caption.txt", meta, self.peaks)
            return
        # A max over per-layer peaks is also the max over all their original labels.
        merged = {}
        for (layer, i, j, negative), pair in self.peaks.items():
            panel = sum(kind != 0 for kind in KIND_PAIRS[layer])
            key = (panel, i, j, negative)
            old = merged.get(key)
            if old is None or abs(pair.beta) > abs(old.beta) or (pair.beta == old.beta and pair[:2] < old[:2]):
                merged[key] = pair
        paper(self.out/"paper.svg", meta, merged, features, order, PANELS)
        paper(self.out/"paper_layers.svg", meta, self.peaks, features, order, LAYERS)
        caption(self.out/"paper_caption.txt", meta, merged)


def _colour(level):
    start, end = PALETTE[1], PALETTE[0 if level < 0 else 2]
    def channel(i):
        a, b = int(start[i:i+2], 16), int(end[i:i+2], 16)
        return round(a+(b-a)*abs(level)/100)
    return "#" + "".join(f"{channel(i):02x}" for i in (1, 3, 5))


def caption(path, meta, peaks):
    """Keep methods and cohort-specific denominators outside the figure."""
    counts = meta["methods"]
    if meta["panel_axis"]:
        placement = (f'DBG cleaner placed {counts["panel"]:,} landmarks on the PPanGGOLiN panel contig '
                     f'and {counts["region"]:,} loci at regional midpoints. Loci can share an interval. '
                     'A midpoint estimates location and does not measure the gap between genes.')
    elif meta["preview_sha256"]:
        placement = (f'DBG cleaner placed {counts["exact"]:,} loci by exact match, '
                     f'{counts["between"]:,} between two anchors and {counts["near"]:,} at one anchor.')
    else:
        placement = (f'{counts["reference"]:,} loci use observed CDS centres and '
                     f'{counts["midpoint"]:,} use inferred interval midpoints. '
                     'Contigs follow decreasing length.')
    if meta.get("regional"):
        placement += " Carriage tests exclude isolates with unknown regional carriage at either tested endpoint."
    threshold = ""
    if meta.get("threshold") is not None and meta.get("bonferroni_tests"):
        threshold = (f' The Bonferroni threshold was {meta["threshold"]:.6g} across '
                     f'{meta["bonferroni_tests"]:,} cross-locus label pairs.')
    if meta["include_snps"]:
        comparisons = (
            'A compares gene carriage, B compares carriage with within-gene variants, and C compares '
            'variants at different loci. Variants include SNP patterns and allele profiles defined '
            'by retained sites. Variant comparisons use isolates callable at the relevant loci. '
            'The supplementary panels separate the six feature combinations.')
    else:
        comparisons = (
            'A compares gene carriage at two loci, B compares carriage with an allele profile, '
            'and C compares allele profiles at different loci. Each profile represents an observed '
            'combination of retained SNP states. Profile comparisons require complete calls at '
            'each profiled locus. Individual SNPs were excluded from association testing.')
    path.write_text(
        f'Distal associations mapped to {meta["reference"]} ({meta["length_bp"]:,} bp). '
        f'{comparisons}\n\n'
        'Colour shows the signed phylogeny-adjusted log-odds coefficient, saturated at ±4. '
        'Positive pairs place the earlier coordinate on the vertical axis and negative pairs '
        'place it on the horizontal axis. The axes do not indicate model direction. '
        f'Each panel retains the largest absolute coefficient per sign in each cell of a '
        f'{meta["height"]} × {meta["width"]} grid. Points use the selected locus positions. '
        'Opposite signs in the same cell use semicircles. Marks can overlap. '
        'In regional figures, an outline marks a pair with at least one estimated position. '
        f'The main figure represents {meta["fits"]:,} fitted labels with {len(peaks):,} peaks '
        f'from {len({p.test for p in peaks.values()}):,} distinct peak tests. '
        'Several labels or panels may represent the same test. Blank space indicates no displayed estimate.'
        f'{threshold}\n\n'
        f'{placement} {meta["unplaced_loci"]:,} loci have no unique position. '
        f'{meta["unplaced"]:,} fitted labels with unplaced endpoints are listed separately. '
        f'Failed refits include {meta["failed"]:,} mapped in this window and '
        f'{meta["failed_unplaced"]:,} unplaced. The minimum observed gap between parent coding '
        f'sequences across co-positive samples must exceed {meta["distal_bp"]:,} bp. '
        'The reference positions are for display only.\n', encoding="utf8")


def paper(path, meta, peaks, features, order, titles):
    """Render at 180 mm with fixed 0.76 mm dots, independent of the bin count."""
    rows, cols = meta["rows"], meta["columns"]
    # Leave room for the additional decimal places in close-up windows.
    def precision(span):
        return min(6, max(1, math.ceil(math.log10(6e6/(span[1]-span[0])))))

    extra = 4 * max(0, precision(rows)-3)
    size, stride = 144-extra, 173
    bottom = 25 + size + (len(titles)//3-1)*182
    height = bottom + 71
    regional = any(tuple(a) != (0, meta["length_bp"]) for a in (rows, cols))
    panels = [[] for _ in titles]
    for key, pair in peaks.items():
        panels[key[0]].append((key, pair))

    with path.open("w", encoding="utf8") as stream:
        def emit(line):
            stream.write(line+"\n")

        def text(x, y, value, size=8, anchor="start", weight=400):
            emit(f'<text x="{x:g}" y="{y:g}" font-size="{size}" text-anchor="{anchor}" '
                 f'font-weight="{weight}">{escape(str(value))}</text>')

        def position(bp, span):
            return size*(bp-span[0])/(span[1]-span[0])

        def axis(span, vertical):
            n = span[1]-span[0]
            digits = precision(span)
            target = n/(3 if digits > 3 and not vertical else 6)
            unit = 10**max(0, math.floor(math.log10(target)))
            step = next(k*unit for k in (1, 2, 5, 10) if k*unit >= target)
            for bp in range(-(-span[0]//step)*step, span[1]+1, step):
                pos = position(bp, span)
                tick = f"{bp/1e6:.{digits}f}"
                if vertical:
                    text(-5, pos+2.4, tick, 7 if digits <= 3 else 6, "end")
                    d = f"M0 {pos:g}h-3"
                else:
                    text(pos, size+12, tick, 7 if digits <= 3 else 6, "middle")
                    d = f"M{pos:g} {size}v3"
                emit(f'<path d="{d}" stroke="black" stroke-width=".6"/>')
            cuts = [t for t in meta["segments"] if span[0] < t < span[1]]
            length = size if len(cuts) <= 12 else 6
            for cut in cuts:
                pos = position(cut, span)
                d = f"M0 {pos:g}h{length}" if vertical else f"M{pos:g} {size}v-{length}"
                emit(f'<path d="{d}" stroke="#999" stroke-width=".4" stroke-dasharray="2 2"/>')

        emit(f'<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="{height/3:g}mm" '
             f'viewBox="0 0 540 {height}" font-family="Arial, sans-serif" fill="#111">')
        emit('<title>Distal associations by reference position</title>')
        emit(f'<rect width="540" height="{height}" fill="white"/>')
        for index, title in enumerate(titles):
            emit(f'<g transform="translate({38+extra+stride*(index%3)} {25+182*(index//3)})">')
            text(-1, -10, chr(65+index), 11, weight=700)
            text(13, -10, title, 9.5, weight=700)
            emit(f'<rect width="{size}" height="{size}" fill="white" stroke="#aaa" stroke-width=".45"/>')
            if rows == cols:
                emit(f'<path d="M0 0L{size} {size}" stroke="#bbb" stroke-width=".55"/>')
            axis(rows, True)
            axis(cols, False)
            # Draw strong peaks last. Batch equal colours into compact vector paths.
            paths = {}
            for (_, i, j, neg), pair in panels[index]:
                level = min(100, max(1, round(100*abs(pair.beta)/meta["scale"])))
                a, b = sorted((features[u] for u in pair[:2]), key=lambda f: f["coordinate"], reverse=neg)
                x = position(b["coordinate"]+.5, cols)
                y = position(a["coordinate"]+.5, rows)
                uncertain = regional and any(order[t["rank"]]["inferred"] for t in (a, b))
                if (index, i, j, not neg) in peaks:
                    d = f'M{x-.806:.3f} {y-.806:.3f}a1.14 1.14 0 0 {int(not neg)} 1.612 1.612Z'
                else:
                    d = f'M{x-1.14:.3f} {y:.3f}a1.14 1.14 0 1 1 2.28 0a1.14 1.14 0 1 1 -2.28 0Z'
                paths.setdefault((level, neg, uncertain), []).append(d)
            for (level, neg, uncertain), shapes in sorted(paths.items()):
                outline = ' stroke="black" stroke-width=".4"' if uncertain else ''
                emit(f'<path fill="{_colour(-level if neg else level)}"{outline} d="{"".join(shapes)}"/>')
            emit('</g>')

        emit(f'<g transform="translate(9 {(bottom+25)/2:g}) rotate(-90)">')
        text(0, 0, "Reference position (Mb)", 8.5, "middle")
        emit('</g>')
        text(282, bottom+27, "Reference position (Mb)", 8.5, "middle")
        emit(f'<defs><linearGradient id="beta"><stop stop-color="{PALETTE[0]}"/>'
             f'<stop offset=".5" stop-color="{PALETTE[1]}"/><stop offset="1" '
             f'stop-color="{PALETTE[2]}"/></linearGradient></defs>')
        y = bottom+45
        text(38, y+3, "β", 10, weight=700)
        emit(f'<rect x="52" y="{y-3}" width="128" height="6" fill="url(#beta)"/>')
        for i, tick in enumerate(("≤−4", "−2", "0", "+2", "≥+4")):
            text(52+32*i, y+13, tick, 7, "middle")
        if rows == cols:
            text(211, y+1, "Upper triangle   +β", 8)
            text(211, y+13, "Lower triangle   −β", 8)
        else:
            text(211, y+1, "Red   +β     Blue   −β", 8)
        if regional:
            text(310, y+13, "Outline   Estimated position", 7.5)
        if meta["segments"]:
            text(526, y+13, "Dashes   Contig break", 7.5, "end")
        reference = meta["reference"]
        text(526, y+1, reference if len(reference) <= 32 else reference[:31]+"…", 8, "end", 700)
        emit('</svg>')
