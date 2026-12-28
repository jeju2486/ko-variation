"""Compare the reference and production workflows on synthetic binary data only."""
import argparse
from collections import Counter
import csv
import gzip
import math
from pathlib import Path
import tempfile

import numpy as np
from scipy.special import expit
from scipy.stats import norm
from threadpoolctl import threadpool_limits

from ko_variation import calculate, glmm, locus_index, visualise
from ko_variation.dataset import OCCURRENCE, SCHEMA, read_json
from ko_variation.discovery_store import atomic_json, digest, write_gzip
from ko_variation.locus_models import Models
from check_effects import check


def orientation(models, u, v):
    x, y = models.calls[[u,v]]
    mask = (x >= 0) & (y >= 0)
    fit, cache = models.null(v, mask.tobytes())
    p = logp = None
    if fit.converged and fit.status == "OK":
        score, = glmm.score_predictor_block(x[mask], cache, compute_spa_adjustment=False)
        if score.status == "OK":
            p = score.p_score
            logp = (math.log(2) + norm.logsf(abs(score.score_z))) / math.log(10)
    _, _, beta, status, _ = models.effect((u,v))
    return p, logp, beta if status == "OK" else None


def sensitivity(root, n, pairs, seed):
    """Known independent null and linked alternatives. Keep the prespecified family fixed."""
    rng = np.random.default_rng(seed)
    groups = np.arange(n) % 8
    K = .6*(groups[:,None] == groups) + .4*np.eye(n)
    calls = np.empty((2*pairs,n), dtype=np.int8)
    effects = np.resize([0., 2., -2., 6.], pairs)
    for i, beta in enumerate(effects):
        x, y = calls[2*i:2*i+2]
        noise = np.sqrt(.6)*rng.normal(size=8)[groups] + np.sqrt(.4)*rng.normal(size=n)
        x[:] = rng.binomial(1, .5 if (i//4)%2 == 0 else .15, n)
        y[:] = rng.binomial(1, expit(noise+beta*(x-.5)))
        if (i//8)%2:
            y[::13] = -1
    for name, data in dict(covariance=K, calls=calls, representatives=np.arange(2*pairs),
                           complete=(calls >= 0).all(axis=1)).items():
        np.save(root/(name+".npy"), data)
    models = Models(root)
    threshold = .05/pairs
    cells = {str(g): {"null": Counter(), "alternative": Counter()} for g in (0,1,5,20)}
    for i, true in enumerate(effects):
        u, v = 2*i, 2*i+1
        x, y = calls[u:v+1]
        mask = (x >= 0) & (y >= 0)
        smallest = np.bincount(2*x[mask]+y[mask], minlength=4).min()
        p, logp, beta = orientation(models,u,v)
        q, logq, reverse = orientation(models,v,u)
        for gate, counts in cells.items():
            stats = counts["alternative" if true else "null"]
            stats["generated"] += 1
            if smallest < int(gate):
                continue
            stats["eligible"] += 1
            stats["score_failures"] += int(p is None)
            stats["nominal_rejections"] += int(p is not None and p <= .05)
            stats["family_threshold_rejections"] += int(p is not None and p <= threshold)
            if p is not None and q is not None:
                stats["both_scored"] += 1
                stats["decision_changes"] += int((p <= threshold) != (q <= threshold))
                stats["max_log10_p_difference"] = max(stats["max_log10_p_difference"], float(abs(logp-logq)))
            stats["effect_failures"] += int(beta is None)
            if beta is not None:
                stats["signed_error_sum"] += float(beta-true)
            if beta is not None and reverse is not None:
                stats["both_fitted"] += 1
                stats["max_beta_difference"] = max(stats["max_beta_difference"], abs(beta-reverse))
    for groups in cells.values():
        for stats in groups.values():
            nfit = stats["eligible"]-stats["effect_failures"]
            stats["mean_signed_error"] = stats.pop("signed_error_sum", 0)/nfit if nfit else None
            stats["rejection_rate_all_generated"] = stats["family_threshold_rejections"]/stats["generated"]
    return dict(threshold=threshold, by_minimum_cell=cells)


def panel(root, n, width, seed):
    """Nested predictors with small differences, repeated masks and a common response."""
    rng = np.random.default_rng(seed)
    y = (np.arange(n) < n//2).astype(np.int8)
    x = y.copy()
    for side in (0,1):
        x[rng.choice(np.flatnonzero(y==side), n//7, replace=False)] ^= 1
    calls = np.tile(x, (width,1))
    flips = rng.permutation(n-2)
    for j in range(width-1):
        if j % 3 == 0:
            calls[j] = 1-calls[j]
        calls[j, flips[j % len(flips)]] ^= 1
        if j % 5 == 0 or j >= len(flips):
            calls[j, rng.integers(n-2)] ^= 1
        if j%4 == 3:
            calls[j, -2:] = -1
    calls[-1] = y
    return write_panel(root, calls)


def write_panel(root, calls):
    width, n = calls.shape
    folder = root/"data"
    folder.mkdir(parents=True)
    names = [f"s{i}" for i in range(n)]
    (root/"tree").write_text("("+",".join(f"{s}:1" for s in names)+");")
    np.packbits(calls == 1, axis=1).tofile(folder/"presence.bin")
    np.packbits(calls < 0, axis=1).tofile(folder/"missing.bin")
    np.save(folder/"circles.npy", [0,0])
    np.save(folder/"lengths.npy", np.full(width, 10))
    write_gzip(folder/"samples.tsv.gz", ["sample","unchecked"], ((s,0) for s in names))
    write_gzip(folder/"genomic_order.tsv.gz", ["rank","locus"], ((i,i) for i in range(width)))
    u,s = np.nonzero(calls == 1)
    records = np.zeros(len(u), dtype=OCCURRENCE)
    records["locus"], records["sample"], records["contig"], records["start"] = u,s,1,20000*u
    records.tofile(folder/"occurrences.bin")
    locus_index.build(folder, calls.shape)
    atomic_json(folder/"manifest.json", dict(schema=SCHEMA, samples=names, loci=width,
                products={f.name:digest(f) for f in folder.iterdir()}))
    return folder


def table(path):
    with gzip.open(path, "rt", encoding="utf8") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def compare(root, n, width, seed):
    data = panel(root, n, width, seed)
    runs, decisions, peaks = {}, [], []
    for name in ("reference", "production"):
        out = root/name
        calculate.main(["--input",str(data),"--tree",str(root/"tree"),"--out",str(out),"--mode",name])
        stats = read_json(out/"calculation_summary.json")
        runs[name] = {k:stats[k] for k in ("seconds","patterns","bonferroni_tests","distance_rows","beta_status",
                                          "wall_seconds","elapsed_seconds","search_worker_seconds","effect_reuse")}
        decisions.append({(r["predictor_locus"],r["response_locus"]):
                          (r["distance_status"],r["min_gap_bp"],r["measured"],r["beta_status"])
                          for r in table(out/"associations.tsv.gz")})
        view = root/(name+"-view")
        visualise.main(["--input",str(data),"--out",str(view),"--results",str(out),"--bins","4","--detail-limit","0"])
        peaks.append({(r["row"],r["column"],sign):(r[sign+"_predictor"],r[sign+"_response"])
                      for r in table(view/"bins.tsv.gz") for sign in ("positive","negative")
                      if r[sign+"_peak_beta"] and int(r["row"]) <= int(r["column"])})
    a,b = decisions
    left,right = peaks
    # A different maximum can be a tie. Measure how far the new winner falls
    # short when both candidates are evaluated with the reference model.
    full = {(r["predictor_locus"],r["response_locus"]):float(r["beta"])
            for r in table(root/"reference"/"associations.tsv.gz") if r["beta_status"] == "OK"}
    lost = [(full[left[k]]-full[right[k]])*(1 if k[2]=="positive" else -1)
            for k in left.keys() & right.keys() if left[k]!=right[k] and right[k] in full]
    reference, production = runs["reference"], runs["production"]
    return dict(width=width, runs=runs, missing=len(a.keys()-b.keys()), extra=len(b.keys()-a.keys()),
                elapsed_speedup=reference["elapsed_seconds"]/production["elapsed_seconds"],
                hamming=stats["hamming"], rates=stats["search_rates"],
                changed=sum(a[k]!=b[k] for k in a.keys() & b.keys()),
                signed_bins=len(left.keys() | right.keys()),
                peak_changes=sum(left.get(k)!=right.get(k) for k in left.keys() | right.keys()),
                changed_winners_compared=len(lost), tied_within_1e_8=sum(abs(d)<=1e-8 for d in lost),
                largest_reference_peak_loss=max(lost, default=None),
                counts=stats["search_counts"], masks=stats["active_mask_summary"],
                refits=check(root/"production", width*width, seed))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--seed", type=int, default=712)
    p.add_argument("--pairs", type=int, default=24)
    p.add_argument("--samples", type=int, default=192)
    p.add_argument("--sizes", type=int, nargs="+", default=[16,32,64])
    args = p.parse_args()
    if args.out.exists() or args.pairs < 4 or args.samples < 160 or min(args.sizes) < 4:
        p.error("Choose a new report path, at least 4 pairs, 160 samples and widths >= 4")
    with tempfile.TemporaryDirectory() as tmp, threadpool_limits(limits=1):
        root = Path(tmp)
        sensitivity_report = sensitivity(root,args.samples,args.pairs,args.seed)
        panels = [compare(root/str(w),args.samples,w,args.seed) for w in sorted(set(args.sizes))]
    slopes = {}
    for mode in ("reference","production"):
        runs = [r["runs"][mode] for r in panels]
        x = [r["patterns"] for r in runs]
        if len(set(x)) >= 3:
            slopes[mode] = {stage:float(np.polyfit(np.log(x),np.log([r["seconds"][stage] for r in runs]),1)[0])
                            for stage in runs[0]["seconds"] if all(r["seconds"][stage]>0 for r in runs)}
    atomic_json(args.out, dict(seed=args.seed, samples=args.samples, sensitivity=sensitivity_report,
                               panels=panels, descriptive_timing_slopes=slopes))
    if any(r["missing"] or r["extra"] or r["changed"] for r in panels):
        raise SystemExit("Reference mismatch. See saved report.")
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
