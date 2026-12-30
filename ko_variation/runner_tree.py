"""Resolve the rooted tree for the DBG cleaner runner without unitig preparation."""
import csv
from math import isfinite
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from .dataset import read_json
from .discovery_store import atomic_json, digest


def required(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty tree: {path}")
    return path


def select_tree(root, out, species, graph, rooted="", raw=""):
    if rooted:
        return required(Path(rooted))
    prep = out/"prepared_inputs"
    saved = prep/f"{species}_core.rooted.treefile"
    if not raw and saved.exists():
        return required(saved)

    folder = root/f"iqtree_{species}_output"
    filename = f"{species}_core.treefile"
    candidates = [folder/species/filename, folder/filename]
    source = Path(raw) if raw else next((p for p in candidates if p.is_file()), None)
    if source is None:
        raise ValueError(f"No rooted tree at {saved} or IQ-TREE file at {candidates[0]} "
                         f"or {candidates[1]}. Set TREE to a rooted tree or RAW_TREE to an IQ-TREE file.")
    source_hash = digest(required(source))
    cached = prep/f"{species}_core.midpoint.treefile"
    receipt = cached.with_suffix(".json")
    if cached.exists():
        if not receipt.is_file():
            raise ValueError(f"Unmanaged tree at {cached}. Set TREE to use it explicitly.")
        record = read_json(receipt)
        if record.get("rooted") != digest(cached):
            raise ValueError(f"Modified tree at {cached}. Set TREE to use it explicitly.")
        if record.get("source") == source_hash:
            return required(cached)

    try:
        from Bio import Phylo
    except ImportError as error:
        raise ValueError("Midpoint rooting requires Biopython. Install biopython in the active "
                         "environment or set TREE to an existing rooted tree.") from error

    tree = Phylo.read(source, "newick")
    tips = [tip.name for tip in tree.get_terminals()]
    with (graph/"carriage.tsv").open(encoding="utf8", newline="") as stream:
        samples = next(csv.reader(stream, delimiter="\t"))[1:]
    if len(tips) != len(set(tips)) or set(tips) != set(samples):
        missing = sorted(set(samples) - set(tips))
        extra = sorted(map(str, set(tips) - set(samples)))
        raise ValueError(f"Expected unique IQ-TREE tips matching DBG cleaner. "
                         f"Missing {len(missing)} {missing[:3]}, extra {len(extra)} {extra[:3]}.")
    lengths = [clade.branch_length for clade in tree.find_clades() if clade is not tree.root]
    if not any(lengths) or any(x is None or not isfinite(x) or x < 0 for x in lengths):
        raise ValueError(f"Invalid or missing branch lengths in {source}")
    print(f"[prepare] Midpoint-rooting {source} for {len(tips):,} samples", file=sys.stderr)
    tree.root_at_midpoint()
    prep.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=prep) as tmp:
        path = Path(tmp)/cached.name
        Phylo.write(tree, path, "newick", format_branch_length="%0.15g")
        path.replace(cached)
        atomic_json(receipt, {"source": source_hash, "rooted": digest(cached)})
    return cached
