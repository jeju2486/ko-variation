"""Build observed allele profiles from retained DBG cleaner SNP calls."""
from collections import defaultdict
import csv
import hashlib
import json

from .cleaner import FILES as GRAPH_FILES, matrix, retained
from .dataset import digest, read_json


FILES = ("settings.json", "patterns.tsv", "pattern_masks.tsv",
         "pattern_sources.tsv", "variants.tsv")


def receipt_inputs(run, species=None):
    """Read the graph and analysis hashes from a completed 0.4 runner export."""
    path = run/".dbg-cleaner.json"
    if not path.is_file():
        return None
    receipt = read_json(path)
    if receipt.get("format") != 1 or (species and receipt.get("species") != species):
        raise ValueError(f"Unexpected DBG cleaner receipt format or dataset in {path}")
    stages = receipt["stages"]
    for stage in ("graph", "alignments", "analysis", "summary"):
        if not stages.get(stage, {}).get("key"):
            raise ValueError(f"Incomplete DBG cleaner stage {stage} in {run}")
    if digest(run/"graph"/"summary.json") != stages["summary"]["files"]["graph/summary.json"]:
        raise ValueError(f"DBG cleaner summary disagrees with {path}")
    inputs = {name: stages["graph"]["files"]["graph/"+name] for name in GRAPH_FILES}
    inputs["analysis"] = {name: stages["analysis"]["files"]["analysis/"+name] for name in FILES}
    if "projection" in stages:
        carriage = stages.get("carriage", {})
        files = carriage.get("files", {})
        if (not stages["projection"].get("key") or not carriage.get("key")
                or not stages["projection"].get("map_id") or not files.get("carriage/carriage_callable.tsv")
                or digest(run/"carriage/summary.json") != files.get("carriage/summary.json")):
            raise ValueError(f"Incomplete PPanGGOLiN carriage export in {run}. Finish the DBG cleaner all stage.")
        inputs["regional"] = dict(map_id=stages["projection"]["map_id"],
                                  mask=files["carriage/carriage_callable.tsv"])
    return inputs


def input_hashes(graph):
    """Keep profile identities independent of paths, previews and build timings."""
    expected = receipt_inputs(graph.parent)
    actual = {name: digest(graph/name) for name in GRAPH_FILES}
    actual["analysis"] = {name: digest(graph.parent/"analysis"/name) for name in FILES}
    if (graph/"locus_regions.tsv").is_file() or (expected and "regional" in expected):
        folder = graph.parent/"carriage"
        report = read_json(folder/"summary.json")
        screen = report.get("carriage_sensitivity", {})
        mask = digest(folder/"carriage_callable.tsv")
        if (not report.get("map_id") or screen.get("mask_sha256") != mask
                or screen.get("carriage_sha256") != actual["carriage.tsv"]):
            raise ValueError(f"PPanGGOLiN carriage mask or calls disagree with {folder}/summary.json")
        actual["regional"] = dict(map_id=report["map_id"], mask=mask)
    if expected is not None and expected != actual:
        raise ValueError(f"Graph or SNP inputs disagree with the DBG cleaner receipt in {graph.parent}")
    return actual


def revision(inputs, include_snps):
    """Separate regional checkpoints from historical binary carriage runs."""
    if "regional" in inputs:
        return 5 if include_snps else 4
    return 2 if include_snps else 3


def select_run(base, override=None):
    """Prefer the stable dataset directory. Only search older runs when it is absent."""
    if override is not None:
        graphs = [override if (override/"graph.json").is_file() else override/"graph"]
    elif any((base/name).exists() for name in (".dbg-cleaner.json", ".dbg-cleaner.lock", "graph", "analysis")):
        graphs = [base/"graph"]
    else:
        files = sorted(base.glob("*/graph/summary.json"), key=lambda p: p.stat().st_mtime_ns, reverse=True)
        graphs = [p.parent for p in files]

    for graph in graphs:
        run = graph.parent
        if not all((graph/name).is_file() for name in (*GRAPH_FILES, "summary.json")):
            continue
        if not all((run/"analysis"/name).is_file() for name in FILES):
            continue
        summary = read_json(graph/"summary.json")
        if summary["unitigs"] or summary["markers"]:
            continue
        inputs = receipt_inputs(run, base.name)
        tag = run.resolve().name
        # Rebuilds reuse the same path. Keep historical timestamped names intact.
        if inputs is not None or run.resolve() == base.resolve():
            data = json.dumps(inputs or input_hashes(graph), sort_keys=True)
            tag += "-" + hashlib.sha256(data.encode()).hexdigest()[:16]
        return tag, graph.resolve()
    raise ValueError(f"No completed unitig-free graph and analysis in {override or base}. Check DBG_RUN.")


def select(graph, mode):
    folder = graph.parent/"analysis"
    if mode == "alleles":
        return None
    if mode is None and not folder.exists() and not (graph.parent/".dbg-cleaner.json").exists():
        summary = graph/"summary.json"
        if not summary.exists() or "analysis" not in read_json(summary):
            return None
    if not (folder/"settings.json").is_file():
        raise ValueError(f"Missing completed DBG cleaner analysis in {folder}")
    return Analysis(folder, include_snps=mode == "profiles-with-snps")


def records(path):
    # A common state may list thousands of distinct full-allele IDs.
    csv.field_size_limit(max(csv.field_size_limit(), 64 << 20))
    with path.open(encoding="utf8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def describe(sites):
    return ",".join(f"{column}:{base}" for column, base in sorted(sites))


class Analysis:
    def __init__(self, folder, *, include_snps=False):
        self.folder = folder
        self.include_snps = include_snps
        self.settings = read_json(folder/"settings.json")
        self.sources = {}

    def add_variants(self, graph, callable_a, allele_calls, min_maf, add):
        samples = graph["samples"]
        counts = self.settings["counts"]
        if self.settings["samples"] != samples or counts["loci"] != len(graph["loci"]):
            raise ValueError("DBG analysis sample order or locus count disagrees with graph")
        maf, rate = self.settings["maf"], self.settings["min_call_rate"]
        if not 0 <= maf <= .5 or not 0 < rate <= 1:
            raise ValueError("Invalid DBG analysis thresholds")

        # Several columns can share one positive vector and mask. Keep all
        # positions and both nucleotide states for the profile annotation.
        by_locus = defaultdict(list)
        parents, sites = {}, {}
        for row in records(self.folder/"variants.tsv"):
            if row["reason"] != "retained":
                continue
            locus, pid, column = row["locus"], row["pattern"], int(row["column"])
            if (locus not in callable_a or not pid or column < 1 or (locus, column) in sites
                    or parents.setdefault(pid, locus) != locus):
                raise ValueError(f"Invalid retained site at {locus} column {column}")
            bases = {b: int(n) for b, n in (v.split(":") for v in row["counts"].split())}
            yes = row["positive"]
            if len(bases) != 2 or yes not in bases or not bases.keys() <= set("ACGT"):
                raise ValueError(f"{pid}: expected a biallelic nucleotide column")
            no, = bases.keys() - {yes}
            sites[locus, column] = pid, yes, no, bases[yes], bases[no]
        if len(sites) != counts["retained_sites"] or len(parents) != counts["patterns"]:
            raise ValueError("Retained sites or patterns disagree with analysis settings")

        calls = matrix(self.folder, "patterns", samples, parents)
        masks = matrix(self.folder, "pattern_masks", samples, parents)
        columns, sources = defaultdict(list), {}
        for row in records(self.folder/"pattern_sources.tsv"):
            pid, locus, col = row["pattern"], row["locus"], int(row["column"])
            site = sites.pop((locus, col), None)
            if not site or site[:2] != (pid, row["positive"]):
                raise ValueError(f"Inconsistent SNP source at {locus} column {col}")
            _, yes, no, n1, n0 = site
            mask, bits = masks[pid], calls[pid]
            if (mask & ~callable_a[locus] or bits & ~mask or min(n0, n1) <= 0
                    or bits.bit_count() != n1 or mask.bit_count() != n0+n1
                    or min(n0, n1)/(n0+n1) < maf
                    or (n0+n1)/callable_a[locus].bit_count() < rate):
                raise ValueError(f"{pid}: inconsistent SNP calls, mask or thresholds")
            positive = 0
            for aid in row["positive_alleles"].split(","):
                if aid not in allele_calls or graph["alleles"][aid]["locus"] != locus:
                    raise ValueError(f"{pid}: invalid source allele {aid}")
                positive |= allele_calls[aid] & callable_a[locus]
            if positive != bits:
                raise ValueError(f"{pid}: source alleles disagree with positive calls")
            if not columns[pid]:
                by_locus[locus].append(pid)
                if self.include_snps:
                    sources[pid] = row["positive_alleles"]
            columns[pid].append((col, yes, no))
        if sites:
            raise ValueError("Missing pattern sources for retained sites")

        alleles = defaultdict(list)
        for aid, info in graph["alleles"].items():
            if info["locus"] in by_locus:
                alleles[info["locus"]].append(aid)
        for locus, pids in by_locus.items():
            complete = callable_a[locus]
            for pid in pids:
                complete &= masks[pid]
                if self.include_snps:
                    add(locus, "snp", pid, calls[pid], masks[pid])
                    bases = describe((c, y) for c, y, _ in columns[pid])
                    self.sources[pid] = bases, sources[pid]

            # Callable copies of an exact allele share an aligned row.
            # Use one representative bit per allele to avoid dense sample strings.
            members = defaultdict(list)
            partial = {masks[p] for p in pids if masks[p] != callable_a[locus]}
            for aid in alleles[locus]:
                bits = allele_calls[aid] & callable_a[locus]
                if not bits:
                    continue
                if any((bits & mask) not in (0, bits) for mask in partial):
                    raise ValueError(f"{aid}: inconsistent callability within an exact allele")
                if bits & complete:
                    representative = bits & -bits
                    signature = tuple(bool(calls[p] & representative) for p in pids)
                    members[signature].append(aid)
            for signature, ids in members.items():
                bits = 0
                for aid in ids:
                    bits |= allele_calls[aid] & complete
                if not retained(bits, complete, min_maf):
                    continue
                bases = describe((col, yes if state else no)
                                 for pid, state in zip(pids, signature)
                                 for col, yes, no in columns[pid])
                name = "H" + hashlib.sha256(f"{locus}|{bases}".encode()).hexdigest()[:24]
                add(locus, "profile", name, bits, complete)
                self.sources[name] = bases, ",".join(sorted(ids))
