"""Compare full alleles with optional markers on matched synthetic panels."""
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from .conditional import main, panel, results, compare


def run(split, markers):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        tree = panel(root, markers=markers, split=split)
        out = root/"result"
        with redirect_stdout(io.StringIO()):
            main(["--tree", str(tree), "--input", tmp, "--mode", "production", "--out", str(out)])
        return json.loads((out/"conditional_summary.json").read_text()), results(out)


def benchmark():
    for split in (False, True):
        timings = {False: [], True: []}
        calls = {}
        for order in [(False, True), (True, False), (False, True)]:
            for markers in order:
                summary, hits = run(split, markers)
                timings[markers].append(summary["elapsed_seconds"])
                calls[markers] = hits
                if len(timings[markers]) == 1:
                    pairs = sorted({"".join(sorted([r["response_locus"], r["predictor_locus"]]))
                                    for r in hits if r["status"] == "OK"})
                    print("split", split, "markers", markers, "pairs", pairs,
                          "family", summary["bonferroni_tests"], "null fits", summary["null_fits"])
            compare(calls[False], [r for r in calls[True] if "marker" not in
                                   (r["predictor_kind"], r["response_kind"])])
        print("median seconds by marker inclusion", {k: median(v) for k, v in timings.items()})


if __name__ == "__main__":
    benchmark()
