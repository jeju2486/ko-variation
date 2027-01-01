"""KOVAR Tool 2: visualise signed associations from saved results offline."""
import argparse
import csv
import gzip
from importlib.resources import files
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.ndimage import label, find_objects

from .dataset import dataset, dataset_key, read_json, version_option
from .matrix_index import select
from .discovery_store import digest, write_gzip, atomic_json


VIEW_FILES = {"matrix.html", "bins.tsv.gz", "regions.tsv.gz", "visualisation.json"}
VIEW_FILES.update({name + ".partial" for name in VIEW_FILES})
PROFILE_FILES = ("paper.svg", "paper_layers.svg", "paper_caption.txt",
                 "locus_order.tsv.gz", "unplaced.tsv.gz", "evidence.tsv.gz")
PROFILE_PRODUCTS = VIEW_FILES.union(PROFILE_FILES, (name+".partial" for name in PROFILE_FILES))


def region(text, n):
    if not text:
        return (0, n), (0, n)
    spans = [tuple(int(i) for i in r.split(":")) for r in text.split(",")]
    if len(spans) != 2 or any(len(r) != 2 or not 0 <= r[0] < r[1] <= n for r in spans):
        raise ValueError("Use --region rowStart:rowStop,colStart:colStop with zero-based, half-open ranks")
    return spans


def records(path):
    with gzip.open(path, "rt", encoding="utf8") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def inspection(args, pairs, info, binary=False):
    """Attach only loci in this view. Never show a truncated family total."""
    if not pairs:
        return None
    wanted = {i for pair in pairs for i in pair[:2]}
    loci = {int(r["locus"]): dict(family=r["family"], unitig=r.get("unitig"), copy=r.get("copy"))
            for r in records(args.input/"loci.tsv.gz") if int(r["locus"]) in wanted}
    patterns = args.results/"patterns.tsv.gz"
    if patterns.is_file():
        for r in records(patterns):
            i = int(r["locus"])
            if i in loci and r["pattern"]:
                loci[i]["pattern"] = int(r["pattern"])
    units = {r["unitig"] for r in loci.values() if r["unitig"] is not None}
    sequences = {}
    if units and "unitigs.tsv.gz" in info["products"] and (args.input/"unitigs.tsv.gz").is_file():
        dataset(args.input, ["unitigs.tsv.gz"])
        sequences = {r["unitig"]: r["sequence"] for r in records(args.input/"unitigs.tsv.gz")
                     if r["unitig"] in units}
    # Compare full callable masks, including partial final bytes.
    names = ["presence.bin", "missing.bin"]
    if all(k in info["products"] and (args.input/k).is_file() for k in names):
        dataset(args.input, names)
        n = len(info["samples"])
        present, missing = [np.memmap(args.input/k, mode="r", dtype="u1",
                                      shape=(info["loci"], (n+7)//8)) for k in names]
        if binary:
            missing = np.broadcast_to(np.uint8(0), present.shape)
        valid = np.packbits(np.ones(n, dtype=bool))
        seen = {}
        for i, entry in loci.items():
            if "pattern" not in entry:
                continue
            mask = missing[i].tobytes()
            opposite = (mask, (present[i] ^ (valid ^ missing[i])).tobytes())
            if opposite in seen:
                entry["complement"] = seen[opposite]["pattern"]
                seen[opposite]["complement"] = entry["pattern"]
            seen[mask, present[i].tobytes()] = entry
        for i, entry in loci.items():
            if "pattern" in entry:
                entry["complement"] = seen[missing[i].tobytes(), present[i].tobytes()].get("complement")
    return dict(loci=loci, sequences=sequences, pairs=pairs)


def conditional_rows(results, features):
    """Map feature labels to display ranks, preserving the oriented test ID."""
    ranks = {(f["locus"], f["kind"], f["feature"]): i for i, f in enumerate(features)}
    for row in records(results/"conditional.tsv.gz"):
        if row["status"] != "OK" or row["distance"] != "distal":
            continue
        def rank(side):
            return ranks[row[side+"_locus"], row[side+"_kind"], row[side]]
        yield dict(predictor_locus=rank("predictor"), response_locus=rank("response"),
                   beta_status=row["effect_status"], beta=row["beta"], beta_method="DENSE",
                   min_gap_bp=row["minimum_gap_bp"], measured=row["placed_samples"],
                   unknown=0, unchecked=0, test_id=row["test_id"], component=row["component"],
                   observations=int(row["n"]))


def render(args, n, summary, annotations, features=None):
    view = None
    args.out.mkdir(parents=True, exist_ok=True)
    products = PROFILE_PRODUCTS if summary.get("features") == "profiles" else VIEW_FILES
    if any((args.out/name).exists() for name in products):
        raise ValueError("View products already exist. Choose another output directory.")
    if features is not None and summary.get("features") == "profiles":
        from .profile_view import ProfileMap
        view = ProfileMap(args, features, summary["dataset"], summary.get("include_snps", True))
        n = max(1, len(view.order))
    rows, cols = region(args.region, n)
    if view:
        rows, cols = view.span(rows), view.span(cols)
    if features is not None:
        rank = view.coordinates if view else range(n)
        items = conditional_rows(args.results, features)
        if view:
            items = view.placed(items)
    else:
        rank = np.empty(n, dtype=int)
        for r in records(args.input/"genomic_order.tsv.gz"):
            rank[int(r["locus"])] = int(r["rank"])
        items = select(args, summary, rank, rows, cols)
    height, width = [min(args.bins, hi-lo) for lo, hi in (rows, cols)]
    total = np.zeros((height, width))
    count = np.zeros_like(total, dtype=np.int64)
    peak = np.zeros_like(total)
    detail = np.zeros((height, width, 6), dtype=np.int64)
    shown, failed = 0, 0
    approximate, positive, negative, measured = [np.zeros_like(count) for _ in range(4)]
    provenance = {}
    signed = np.zeros((2, height, width))
    endpoints = np.full((2, height, width, 2), -1, dtype=np.int64)
    pairs = [] if not view and annotations and args.detail_limit else None
    for item in items:
        u, v = int(item["predictor_locus"]), int(item["response_locus"])
        a, b = int(rank[u]), int(rank[v])
        cells = set()
        positions = ((a,b), (b,a))
        if view and item["beta_status"] == "OK":
            positions = [tuple(sorted((a,b), reverse=float(item["beta"]) < 0))]
        for i, j in positions:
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
        if view:
            view.add(item, next(iter(cells)), value)
        if pairs is not None:
            if shown > args.detail_limit:
                pairs = None
            else:
                pairs.append([u, v, value, item["beta_method"], int(item["min_gap_bp"]),
                              sorted(i*width+j for i, j in cells)])
                if features is not None:
                    pairs[-1].extend([item["test_id"], item["component"], item["observations"]])
        for cell in cells:
            if (not count[cell] or abs(value) > abs(peak[cell]) or
                    (abs(value) == abs(peak[cell]) and (u, v) < tuple(detail[cell][:2]))):
                peak[cell] = value
                detail[cell] = [u, v, item["min_gap_bp"], item["measured"], item["unknown"], item["unchecked"]]
                provenance[cell] = (item["beta_method"], item.get("anchor_predictor",""),
                                    item.get("changed_samples",""))
            key = (int(value < 0), *cell)
            if value and (abs(value) > abs(signed[key]) or
                          (value == signed[key] and (u, v) < tuple(endpoints[key]))):
                signed[key] = value
                endpoints[key] = u, v
            approximate[cell] += item["beta_method"] == "NEIGHBOUR"
            positive[cell] += value > 0
            negative[cell] += value < 0
            measured[cell] += int(item["measured"])
            count[cell] += 1
            total[cell] += value

    # Components are descriptive and resolution-dependent.
    components, regions = label(count > 0)
    families = {}
    if features is not None:
        families = {i: f["family"] for i, f in enumerate(features)}
    elif annotations:
        wanted = set(detail[count > 0, :2].ravel())
        wanted.update(endpoints[endpoints >= 0])
        with gzip.open(args.input/"loci.tsv.gz", "rt", encoding="utf8") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                i = int(row["locus"])
                if i in wanted:
                    families[i] = row["family"]
    # Only occupied pixels enter the HTML. Every peak refers to an actual fitted pair.
    def sign_fields(i, j):
        for k in (0, 1):
            u, v = endpoints[k,i,j]
            if u < 0:
                yield from ("",)*5
            else:
                yield from (float(signed[k,i,j]), int(u), int(v), families.get(u,""), families.get(v,""))

    def tiles():
        for i, j in zip(*np.nonzero(count)):
            yield (int(i), int(j), int(count[i,j]), float(total[i,j]/count[i,j]),
                   float(peak[i,j]), *detail[i,j].tolist(), int(positive[i,j]), int(negative[i,j]),
                   int(approximate[i,j]), float(measured[i,j]/count[i,j]), int(components[i,j]),
                   *provenance[i,j], *(families.get(k,"") for k in detail[i,j,:2]), *sign_fields(i,j))

    write_gzip(args.out/"bins.tsv.gz", ["row", "column", "count", "mean_beta", "peak_beta",
               "peak_predictor", "peak_response", "min_gap_bp", "measured", "unknown", "unchecked",
               "positive", "negative", "approximate", "mean_measured", "region", "peak_method",
               "anchor_predictor", "changed_samples", "predictor_family", "response_family",
               *(sign+"_"+field for sign in ("positive", "negative")
                 for field in ("peak_beta", "predictor", "response", "predictor_family", "response_family"))], tiles())
    occupied = np.bincount(components.ravel())
    write_gzip(args.out/"regions.tsv.gz", ["region","row_start","row_end","col_start","col_end","occupied_bins"],
               ((i, a.start, a.stop, b.start, b.stop, int(occupied[i]))
                for i,(a,b) in enumerate(find_objects(components), 1)))

    data = None
    if pairs and features is not None:
        data = dict(loci={i: features[i] for pair in pairs for i in pair[:2]}, pairs=pairs)
    elif pairs:
        data = inspection(args, pairs, read_json(args.input/"manifest.json"), summary.get("call_policy") == "binary")
    meta = dict(details=bool(data), detail_limit=args.detail_limit, regions=int(regions), rows=rows, columns=cols, height=height, width=width, fits=shown, failed=failed,
                distal_bp=summary["distal_bp"], dataset=summary["dataset"],
                associations=summary["associations_digest"])
    if features is not None:
        meta.update(conditional=True, features=summary["features_digest"])
    if view:
        meta.update(threshold=summary.get("threshold"), bonferroni_tests=summary.get("bonferroni_tests"))
        if summary.get("regional"):
            meta["regional"] = summary["regional"]
        view.write(meta)
        atomic_json(args.out/"visualisation.json", meta)
        if not args.refresh:
            print(f"[visualise] {shown:,} mapped labels, {view.unplaced:,} unplaced. "
                  f"{args.out/'matrix.html'} and {args.out/'paper.svg'}")
        return meta
    template = files("ko_variation").joinpath("templates/association_matrix.html").read_text(encoding="utf8")
    before, after = template.split("/*TILES*/")
    with (args.out/"matrix.html").open("w", encoding="utf8") as page:
        page.write(before.replace("/*META*/", json.dumps(meta)))
        for cell in tiles():
            page.write(json.dumps(cell, separators=(",", ":")).replace("<", "\\u003c")+",\n")
        page.write(after.replace("/*DETAILS*/", json.dumps(data, separators=(",", ":")).replace("<", "\\u003c")))
    atomic_json(args.out/"visualisation.json", meta)
    if not getattr(args, "refresh", False):
        print(f"[visualise] {shown:,} fitted pairs, {failed:,} failed fits in view. {args.out/'matrix.html'}")


def refresh_profiles(args, summary, features):
    """Publish only recognised view products, leaving unrelated files untouched."""
    out = args.out
    if out.is_symlink() or summary.get("features") != "profiles":
        raise ValueError("--refresh requires an Option C view in a regular directory")
    out.mkdir(parents=True, exist_ok=True)
    previous = out/"visualisation.json"
    if any((out/name).exists() for name in PROFILE_PRODUCTS):
        info = read_json(previous) if previous.is_file() else {}
        if not info.get("profiles"):
            raise ValueError(f"Refusing to replace an unrecognised view in {out}")
        if info.get("include_snps", True) != summary.get("include_snps", True):
            raise ValueError("Choose a separate view directory when changing the tested feature set")
        if (out/"evidence.tsv.gz").exists() and info.get("evidence_file") != "evidence.tsv.gz":
            raise ValueError("Refusing to overwrite an unrelated evidence.tsv.gz")
        for name in ("paper_layers.svg", "paper_caption.txt"):
            if (out/name).exists() and name not in info.get("paper_files", []):
                raise ValueError(f"Refusing to replace an unrelated file: {out/name}")
        if not (info.get("consensus_order") or info.get("reference")) and any((out/name).exists() for name in PROFILE_FILES):
            raise ValueError(f"Refusing to overwrite unrelated files in {out}")
    with TemporaryDirectory(dir=out) as tmp:
        staged = argparse.Namespace(**vars(args))
        staged.out = Path(tmp)
        meta = render(staged, max(1, len(features)), summary, True, features)
        for name in ("bins.tsv.gz", "regions.tsv.gz", "locus_order.tsv.gz", "unplaced.tsv.gz", "evidence.tsv.gz",
                     *meta["paper_files"], "matrix.html", "visualisation.json"):
            (Path(tmp)/name).replace(out/name)
    print(f"[visualise] {out/'matrix.html'} and {out/'paper.svg'}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    version_option(p)
    for key in ("input", "results", "out"):
        p.add_argument("--"+key, required=True, type=Path)
    p.add_argument("--refresh", action="store_true", help="Replace the generated Option C view files")
    p.add_argument("--expected-null-backend", choices=("dense", "tree"),
                   help="Reject a different calculation backend before writing the view")
    p.add_argument("--expected-features", choices=("profiles", "profiles-with-snps"),
                   help="Check the runner's selected profile feature set before writing the view")
    source = p.add_mutually_exclusive_group()
    source.add_argument("--reference", help="Use a graph sample ID instead of the DBG cleaner projection")
    source.add_argument("--reference-preview", type=Path,
                        help="Require a projected DBG cleaner HTML (default: auto-detect overview.html)")
    p.add_argument("--region", help="Zero-based rows,columns (Option C reference-order ranks), e.g. 0:300,500:900 (ends excluded)")
    p.add_argument("--bins", type=int, default=768, help="Maximum bins per axis, 1 to 768")
    p.add_argument("--index", type=Path, help="Create or reuse an optional SQLite index of distal rank tiles")
    p.add_argument("--detail-limit", type=int, default=50000,
                   help="Full details up to this many fits (Option C always keeps layer peaks)")
    args = p.parse_args(argv)
    if args.detail_limit < 0:
        p.error("--detail-limit cannot be negative")
    if not 1 <= args.bins <= 768:
        p.error("--bins must be between 1 and 768")
    if args.index and args.index.resolve().parent == args.out.resolve():
        if args.index.name.lower() in VIEW_FILES:
            p.error("Choose an index filename separate from the view products")
    from .cleaner import FILES, MARKER_FILES, graph_folder
    graph = graph_folder(args.input)
    if graph:
        if args.index:
            p.error("--index is only available for legacy results")
        summary = read_json(args.results/"conditional_summary.json")
        if (args.reference is not None or args.reference_preview) and summary.get("features") != "profiles":
            p.error("Reference options require a DBG cleaner profile calculation")
        if "features_digest" not in summary:
            p.error("Resume kovar-calculate once to export the conditional feature table")
        features = args.results/"conditional_features.tsv.gz"
        identity = read_json(args.results/"conditional_identity.json")
        if summary.get("features") == "profiles":
            from .profiles import revision
            include_snps = summary.get("include_snps", True)
            if (identity.get("revision") != revision(identity["dataset"], include_snps)
                    or summary.get("regional") != identity["dataset"].get("regional")):
                p.error("Profile summary disagrees with checkpoint revision")
            expected = "profiles-with-snps" if include_snps else "profiles"
            if args.expected_features and args.expected_features != expected:
                p.error(f"Results require FEATURES={expected}. Check RESULTS.")
        elif args.expected_features:
            p.error("Expected a DBG cleaner profile calculation")
        backend = identity["settings"].get("null_backend", "dense")
        if args.expected_null_backend and backend != args.expected_null_backend:
            p.error(f"Results use {backend} nulls. Check RESULTS or set NULL_BACKEND={backend}.")
        inputs = identity["dataset"]
        if "analysis" in inputs:
            from .profiles import input_hashes
            current = input_hashes(graph)
            csv.field_size_limit(max(csv.field_size_limit(), 64 << 20))
        else:
            current = {name: digest(graph/name) for name in FILES + MARKER_FILES
                       if (graph/name).is_file()}
        if (current != inputs or current.get("graph.json") != summary["dataset"] or
                digest(features) != summary["features_digest"] or
                digest(args.results/"conditional.tsv.gz") != summary["associations_digest"]):
            raise ValueError("Conditional graph or result files do not match the calculation")
        # Keep a blank canvas for a graph with no variable features.
        print("[Tool 2] Association visualisation", flush=True)
        if args.refresh:
            refresh_profiles(args, summary, list(records(features)))
        else:
            render(args, max(1, summary["retained_labels"]), summary, True, list(records(features)))
        return 0
    if (args.refresh or args.reference is not None or args.reference_preview or
            args.expected_null_backend or args.expected_features):
        p.error("--refresh and reference options require a DBG cleaner profile calculation")
    info = dataset(args.input, ["genomic_order.tsv.gz"])
    summary = read_json(args.results/"calculation_summary.json")
    if summary["dataset"] not in (dataset_key(info), digest(args.input/"manifest.json")):
        raise ValueError("Results do not match the reconstructed dataset")
    annotations = "loci.tsv.gz" in info["products"] and (args.input/"loci.tsv.gz").is_file()
    if annotations:
        dataset(args.input, ["loci.tsv.gz"])
    render(args, info["loci"], summary, annotations)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
