"""Placement evidence and a bounded-size display of individual signed effects."""
from __future__ import annotations

from collections import Counter
from itertools import chain, product
import time

import numpy as np

from .discovery_execution import batches, bounded_map
from .discovery_store import write_gzip
from .locus_calls import UNCHECKED
from .locus_models import complete_hits, effect


def evidence(calls, chrom, start, lengths, circles, u, v, cutoff):
    """Vectorized shortest uncovered gap between half-open intervals, by isolate."""
    a, b = chrom[u], chrom[v]
    x, y = calls[u], calls[v]
    present = (x == 1) & (y == 1)
    possible = (x != 0) & (y != 0)
    unchecked = possible & ((a == UNCHECKED) | (b == UNCHECKED))
    checked = present & (a == b) & (a > 0)
    unknown = possible & ~unchecked & ~checked
    # Unroll the second interval after the first. For circles compare both
    # complementary gaps, including intervals crossing the origin.
    i, j = start[u], start[v]
    p, q = np.minimum(i, j), np.maximum(i, j)
    first, last = lengths[u, None], lengths[v, None]
    e = p + np.where(i <= j, first, last)
    f = q + np.where(i <= j, last, first)
    gap = q-e
    ring = circles[np.maximum(a, 0)]
    gap = np.where(ring > 0, np.minimum(gap, ring+p-f), gap)
    gap = np.maximum(0, gap)
    minimum = np.where(checked, gap, np.iinfo(np.int64).max).min(axis=1)
    rows = zip(present.sum(1), checked.sum(1), unknown.sum(1), unchecked.sum(1),
               ((x < 0) | (y < 0)).sum(1), minimum)
    for both, known, missing, skipped, na, distance in rows:
        if not known:
            status, distance = "UNRESOLVED", None
        elif distance <= cutoff:
            status = "LOCAL"
        elif missing or skipped:
            status = "PROVISIONALLY_DISTAL"
        else:
            status = "DISTAL"
        yield status, distance, both, known, missing, skipped, na


class Matrix:
    """One mirrored panel per evidence class. Bins are only for the overview."""
    def __init__(self, out, chrom, pos, sample_column, retained):
        placed = chrom[:, sample_column] > 0
        order = np.lexsort((np.arange(len(chrom)), pos[:, sample_column],
                            np.maximum(0, chrom[:, sample_column]), ~placed))
        order = order[retained[order]]
        self.rank = np.empty(len(chrom), dtype=np.int64)
        self.rank[order] = np.arange(len(order))
        self.n = len(order)
        self.placed = int(placed[order].sum())
        self.width = min(1200, max(1, self.n))
        self.total = np.zeros((2, self.width, self.width))
        self.count = np.zeros_like(self.total, dtype=np.int64)
        write_gzip(out / "matrix_order.tsv.gz", ["rank", "locus", "contig", "start"],
                   ((i, u, chrom[u, sample_column] if placed[u] else None,
                     pos[u, sample_column] if placed[u] else None) for i, u in enumerate(order)))

    def add(self, u, v, value, provisional):
        a, b = sorted((self.rank[u] * self.width // self.n, self.rank[v] * self.width // self.n))
        key = (int(provisional), a, b)
        self.total[key] += value
        self.count[key] += 1

    def draw(self, out, sample):
        from PIL import Image
        from io import BytesIO
        from html import escape
        import base64

        values = self.total / np.maximum(1, self.count)
        scale = float(np.max(np.abs(values))) or 1.
        panels = []
        for plane, title in enumerate(("Distal", "Provisionally distal")):
            data = values[plane]
            base = np.array([247, 246, 240])
            tint = np.where(data[:, :, None] < 0, [35, 91, 150], [175, 55, 28])
            rgb = base + np.abs(data[:, :, None]) / scale * (tint - base)
            rgb[self.count[plane] == 0] = [226, 231, 234]
            # Mirror each unordered observation, including those within one bin.
            rgb = np.where(np.tri(self.width, k=-1, dtype=bool)[:, :, None],
                           rgb.transpose(1, 0, 2), rgb)
            buf = BytesIO()
            Image.fromarray(rgb.astype(np.uint8)).save(buf, format="PNG")
            src = base64.b64encode(buf.getvalue()).decode()
            div = ""
            if 0 < self.placed < self.n:
                div = f'<span style="width:{100*self.placed/self.n}%;aspect-ratio:1"></span>'
            panels.append(f'<section><h2>{title} · {int(self.count[plane].sum()):,} fits</h2>'
                          f'<div><img alt="{title}" src="data:image/png;base64,{src}">{div}</div></section>')
        html = f"""<!doctype html><meta charset="utf-8"><title>KOVAR | Signed effects</title>
<style>
body{{font:16px system-ui;color:#203342;background:#fafaf7;margin:4vw;max-width:1800px}}
main{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(380px,100%),1fr));gap:3vw}}
h2{{font-size:18px}} img{{display:block;width:100%;image-rendering:pixelated}}
div{{position:relative}} span{{position:absolute;inset:0;border:1px dashed #132d45}}
i{{display:inline-block;background:linear-gradient(to right,#235b96,#f7f6f0,#af371c);
width:220px;height:14px}} p{{line-height:1.55;max-width:90ch}}
</style><h1>Signed covariation effects</h1>
<p>Both axes follow {escape(sample)} from top left. {self.placed:,} of {self.n:,} retained loci
have positions in this sample. Unplaced loci follow in ID order, outside the dashed square
when both groups occur. Order has no role in distance decisions.</p>
<strong>Mean signed β</strong> &nbsp; −{scale:.3g} <i></i> +{scale:.3g} &nbsp; Grey indicates no successful fit.
<main>{''.join(panels)}</main>
<p>Each panel mirrors unordered pairs. The centre of the scale is zero. The display uses
{self.width:,} bins per axis. Opposite signs can cancel within a bin. See matrix_order.tsv.gz
and associations.tsv.gz for individual pairs, coordinates by rank and fit status.</p>"""
        (out / "matrix.html").write_text(html, encoding="utf-8")


def expanded(work, db, patterns):
    members = [[] for _ in range(int(patterns.max())+1)]
    for locus in np.flatnonzero(patterns >= 0):
        members[patterns[locus]].append(int(locus))
    partial = db.execute("SELECT u,v,p,p,p FROM partial_hits ORDER BY v,u")
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='bounded_hits'").fetchone():
        hits = db.execute("SELECT u,v,p,lo,hi FROM bounded_hits ORDER BY v,u")
    else:
        hits = chain(complete_hits(work), partial)
    for a, b, p, low, high in hits:
        for x, y in product(members[a], members[b]):
            yield x, y, a, b, p, low, high


def export(db, pool, args, work, samples):
    def load(name):
        return np.load(work / (name+".npy"), mmap_mode="r")
    calls, chrom, positions, lengths, circles, patterns = map(
        load, ("calls", "contig", "start", "lengths", "circles", "patterns"))
    display = args.display_sample or samples[0]
    matrix = Matrix(args.out, chrom, positions, samples.index(display), patterns >= 0)
    counts, fits = Counter(), Counter()
    timing = Counter()
    def rows():
        last = time.monotonic()
        for chunk in batches(expanded(work, db, patterns), 512):
            began = time.monotonic()
            u, v = np.array([pair[:2] for pair in chunk]).T
            info = list(evidence(calls, chrom, positions, lengths, circles, u, v, args.distal_bp))
            after_distance = time.monotonic()
            timing["distance"] += after_distance - began
            qualified = dict.fromkeys(pair[2:4] for pair, item in zip(chunk, info)
                                      if item[0] in ("DISTAL", "PROVISIONALLY_DISTAL"))
            for key in qualified:
                qualified[key] = db.execute("SELECT beta,status,method FROM effects WHERE u=? AND v=?",
                                            key).fetchone()
            jobs = (key for key, fit in qualified.items() if fit is None)
            for batch in batches(bounded_map(pool, effect, jobs, args.threads, ordered=False), 16):
                with db:
                    db.executemany("INSERT INTO effects VALUES(?,?,?,?,?)", batch)
                for a, b, value, status, method in batch:
                    qualified[a, b] = (value, status, method)
            timing["effect_lookup_and_fit"] += time.monotonic() - after_distance
            if time.monotonic() - last > 30:
                print(f"[loci] processed {sum(counts.values()):,} significant locus pairs, "
                      f"{fits['OK']:,} signed effects", flush=True)
                last = time.monotonic()
            for pair, item in zip(chunk, info):
                status = item[0]
                counts[status] += 1
                if status in ("DISTAL", "PROVISIONALLY_DISTAL"):
                    beta, result, method = qualified[pair[2:4]]
                    fits[result] += 1
                    if result == "OK":
                        matrix.add(*pair[:2], beta, status == "PROVISIONALLY_DISTAL")
                else:
                    beta, result, method = None, "SKIPPED_" + status, "NONE"
                yield (*pair, *item, beta, result, method)

    write_gzip(args.out / "associations.tsv.gz",
               ["predictor_locus", "response_locus", "predictor_pattern", "response_pattern",
                "p_exact", "p_lower", "p_upper", "distance_status", "min_gap_bp",
                "co_present", "measured", "unknown", "unchecked", "missing_call_samples",
                "beta", "beta_status", "beta_method"], rows())
    matrix.draw(args.out, display)
    methods = dict(db.execute("SELECT method,count(*) FROM effects GROUP BY method"))
    return dict(distance_counts=dict(counts), beta_status=dict(fits), display_sample=display,
                distinct_effect_attempts=sum(methods.values()), effect_methods=methods,
                numerical_seconds_this_invocation=dict(timing))
