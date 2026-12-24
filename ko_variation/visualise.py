"""Render a bounded, offline signed association matrix from saved results."""
import argparse
import csv
import gzip
from importlib.resources import files
import json
import math
from pathlib import Path

import numpy as np

from .dataset import dataset, read_json
from .discovery_store import digest, write_gzip, atomic_json


def region(text, n):
    if not text:
        return (0, n), (0, n)
    spans = [tuple(int(i) for i in r.split(":")) for r in text.split(",")]
    if len(spans) != 2 or any(len(r) != 2 or not 0 <= r[0] < r[1] <= n for r in spans):
        raise ValueError("Use --region rowStart:rowStop,colStart:colStop with zero-based, half-open ranks")
    return spans


def render(args, n, summary):
    rows, cols = region(args.region, n)
    rank = np.empty(n, dtype=int)
    with gzip.open(args.input/"genomic_order.tsv.gz", "rt") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            rank[int(r["locus"])] = int(r["rank"])
    height, width = [min(768, hi-lo) for lo, hi in (rows, cols)]
    total = np.zeros((height, width))
    count = np.zeros_like(total, dtype=np.int64)
    peak = np.zeros_like(total)
    detail = np.zeros((height, width, 6), dtype=np.int64)
    shown, failed = 0, 0
    with gzip.open(args.results/"associations.tsv.gz", "rt", newline="") as source:
        for item in csv.DictReader(source, delimiter="\t"):
            if item["distance_status"] != "DISTAL":
                continue
            u, v = int(item["predictor_locus"]), int(item["response_locus"])
            a, b = int(rank[u]), int(rank[v])
            cells = set()
            for i, j in ((a,b), (b,a)):
                if rows[0] <= i < rows[1] and cols[0] <= j < cols[1]:
                    cells.add(((i-rows[0])*height//(rows[1]-rows[0]),
                               (j-cols[0])*width//(cols[1]-cols[0])))
            if not cells:
                continue
            if item["beta_status"] != "OK":
                failed += 1
                continue
            value = float(item["beta"])
            if not math.isfinite(value):
                raise ValueError("Nonfinite effect reported as OK")
            shown += 1
            for cell in cells:
                if not count[cell] or abs(value) > abs(peak[cell]):
                    peak[cell] = value
                    detail[cell] = [u, v, item["min_gap_bp"], item["measured"], item["unknown"], item["unchecked"]]
                count[cell] += 1
                total[cell] += value

    # Only occupied pixels enter the HTML. Every peak refers to an actual fitted pair.
    def tiles():
        for i, j in zip(*np.nonzero(count)):
            yield (int(i), int(j), int(count[i,j]), float(total[i,j]/count[i,j]),
                   float(peak[i,j]), *detail[i,j].tolist())

    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        raise ValueError("Use an empty visualisation directory")
    write_gzip(args.out/"bins.tsv.gz", ["row", "column", "count", "mean_beta", "peak_beta",
               "peak_predictor", "peak_response", "min_gap_bp", "measured", "unknown", "unchecked"], tiles())
    meta = dict(rows=rows, columns=cols, height=height, width=width, fits=shown, failed=failed,
                distal_bp=summary["distal_bp"], dataset=summary["dataset"],
                associations=summary["associations_digest"])
    template = files("ko_variation").joinpath("templates/association_matrix.html").read_text(encoding="utf8")
    before, after = template.split("/*TILES*/")
    with (args.out/"matrix.html").open("w", encoding="utf8") as page:
        page.write(before.replace("/*META*/", json.dumps(meta)))
        for cell in tiles():
            page.write(json.dumps(cell, separators=(",", ":"))+",\n")
        page.write(after)
    atomic_json(args.out/"visualisation.json", meta)
    print(f"[visualise] {shown:,} fitted pairs, {failed:,} failed fits in view. {args.out/'matrix.html'}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("input", "results", "out"):
        p.add_argument("--"+key, required=True, type=Path)
    p.add_argument("--region", help="Zero-based row and column ranges, e.g. 0:300,500:900 (ends excluded)")
    args = p.parse_args(argv)
    info = dataset(args.input, ["genomic_order.tsv.gz"])
    summary = read_json(args.results/"calculation_summary.json")
    if summary["dataset"] != digest(args.input/"manifest.json"):
        raise ValueError("Results do not match the reconstructed dataset")
    if summary["associations_digest"] != digest(args.results/"associations.tsv.gz"):
        raise ValueError("Association export changed since calculation")
    render(args, info["loci"], summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
