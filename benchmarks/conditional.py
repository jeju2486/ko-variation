"""Synthetic DBG cleaner contract and paired conditional search benchmark."""
import argparse
import csv
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ko_variation.calculate import main


def panel(root, seed=42, null=False, n=320, *, markers=True, split=False, flip=.23):
    rng = np.random.default_rng(seed)
    samples = [f"s{i}" for i in range(n)]
    tree = root/"tree.nwk"
    clades = ["(" + ",".join(s+":1" for s in samples[i:i+16]) + "):0.05"
              for i in range(0, n, 16)]
    tree.write_text("(" + ",".join(clades) + ");")
    graph = dict(schema="dbg-cleaner-1", samples=samples, loci={}, markers={}, alleles={},
                 paths=[dict(sample=s, contig="c", length=200000, circular=False,
                             occurrences=[]) for s in samples])
    tables = {k: {} for k in ("carriage", "allele_callable", "marker_callable",
                               "alleles", "markers", "intervals")}

    def coin():
        return rng.random(n) < .5

    def linked(x):
        return coin() if null else x ^ (rng.random(n) < flip)

    a, c, e, h = coin(), coin(), coin(), coin()
    all_samples = np.ones(n, bool)
    # A/B carriage, C/D variants, E/F and G/H mixed. I is independent.
    for j, (locus, present, variant) in enumerate([
            ("A", a, None), ("B", linked(a), None), ("C", all_samples, c),
            ("D", all_samples, linked(c)), ("E", e, None), ("F", all_samples, linked(e)),
            ("G", all_samples, linked(h)), ("H", h, None), ("I", coin(), coin())]):
        mask = present.copy()
        if locus == "C":
            mask[::23] = False
        graph["loci"][locus] = dict(family=locus, copies={s: 1 for s in np.array(samples)[present]},
                                    masked_carriers=list(np.array(samples)[present & ~mask]))
        tables["carriage"][locus] = present
        tables["allele_callable"][locus] = mask
        versions = [present] if variant is None else [~variant, variant]
        if split and locus == "C":
            # Neutral backgrounds split each C state into rare exact alleles.
            # A short marker shared across backgrounds still encodes the state.
            versions = [bits & (np.arange(n) % 25 == b)
                        for b in range(25) for bits in versions]
        for k, bits in enumerate(versions):
            if not (bits & mask).any():
                continue
            name = locus+str(k)
            graph["alleles"][name] = dict(locus=locus, sequence="seq"+name)
            tables["alleles"][name] = bits & mask
        if markers and variant is not None:
            name = "m"+locus
            members = [locus+str(k) for k in range(1, len(versions), 2)
                       if locus+str(k) in graph["alleles"]]
            graph["markers"][name] = dict(locus=locus, unitig="shared", alleles=members)
            tables["markers"][name] = variant & mask
            marker_mask = mask.copy()
            if locus == "D":
                marker_mask[::19] = False
            tables["marker_callable"][name] = marker_mask
        for i in np.flatnonzero(present):
            allele = next((locus+str(k) for k, bits in enumerate(versions) if bits[i]), None)
            graph["paths"][i]["occurrences"].append(dict(
                id=f"{i}_{locus}", locus=locus, start=20000*j+1, end=20000*j+100,
                allele=allele if mask[i] else None))

    (root/"graph.json").write_text(json.dumps(graph))
    for table, rows in tables.items():
        with (root/(table+".tsv")).open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(["id", *samples])
            for name, values in rows.items():
                writer.writerow([name, *values.astype(int)])
    (root/"uncertainty.tsv").write_text("sample\tstatus\n")
    (root/"hits.tsv").write_text("sample\tmarker\n")
    return tree


def results(folder):
    with gzip.open(folder/"conditional.tsv.gz", "rt") as stream:
        return sorted(csv.DictReader(stream, delimiter="\t"),
                      key=lambda row: (row["response"], row["predictor"]))


def compare(a, b):
    if len(a) != len(b):
        raise AssertionError("Different number of results")
    for left, right in zip(a, b):
        for key in left:
            if key in ("p_score", "beta_score", "beta") and left[key]:
                np.testing.assert_allclose(float(left[key]), float(right[key]), rtol=1e-9, atol=0)
            elif left[key] != right[key]:
                raise AssertionError((key, left, right))


def benchmark():
    import psutil
    from contextlib import redirect_stdout
    import io
    from time import perf_counter
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--null-panels", type=int, default=10)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    process = psutil.Process()
    times = {"reference": [], "production": []}
    false = failures = 0
    for i in range(args.repeats+args.null_panels):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            null = i >= args.repeats
            seed = 45+i-args.repeats if null else 42
            tree = panel(root, seed=seed, null=null)
            modes = ["production"] if null else list(times)[::(-1 if i % 2 else 1)]
            for mode in modes:
                out = root/mode
                start = perf_counter()
                with redirect_stdout(io.StringIO()):
                    main(["--input", tmp, "--tree", str(tree), "--out", str(out), "--mode", mode])
                elapsed = perf_counter()-start
                summary = json.loads((out/"conditional_summary.json").read_text())
                if null:
                    false += int(summary["significant_tests"] > 0)
                    failures += summary.get("failed_labels", 0)
                else:
                    times[mode].append(elapsed)
                    if i == 0:
                        print(mode, summary)
            if null and summary["significant_tests"]:
                print("checking null discoveries against reference, seed", seed)
                main(["--input", tmp, "--tree", str(tree), "--out", str(root/"reference"),
                      "--mode", "reference"])
                compare(results(root/"reference"), results(root/"production"))
            elif not null:
                compare(results(root/"reference"), results(root/"production"))
    print("median seconds", {k: float(np.median(v)) for k, v in times.items()})
    print("null panels with discoveries", false, "/", args.null_panels, "failed labels", failures)
    info = process.memory_info()
    if hasattr(info, "peak_wset"):
        peak = info.peak_wset
    else:
        import resource
        import sys
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if sys.platform != "darwin":
            peak *= 1024
    print("process peak MiB", peak/2**20)


if __name__ == "__main__":
    benchmark()
