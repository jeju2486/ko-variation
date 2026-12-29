"""Locus-specific SNPs and observed complete profiles from DBG cleaner 0.2."""
from collections import defaultdict
import csv
import hashlib

from .cleaner import matrix, retained
from .dataset import digest, read_json


FILES = ("settings.json", "patterns.tsv", "pattern_masks.tsv",
         "pattern_sources.tsv", "variants.tsv")


def fingerprints(folder):
    return {name: digest(folder/name) for name in FILES}


def select(graph, mode):
    folder = graph.parent/"analysis"
    if mode == "alleles":
        return None
    if mode is None and not folder.exists():
        summary = graph/"summary.json"
        if not summary.exists() or "analysis" not in read_json(summary):
            return None
    if not (folder/"settings.json").is_file():
        raise ValueError(f"Missing completed DBG cleaner analysis in {folder}")
    return Analysis(folder)


def records(path):
    # A common state may list thousands of distinct full-allele IDs.
    csv.field_size_limit(max(csv.field_size_limit(), 64 << 20))
    with path.open(encoding="utf8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def describe(sites):
    return ",".join(f"{column}:{base}" for column, base in sorted(sites))


class Analysis:
    def __init__(self, folder):
        self.folder = folder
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
