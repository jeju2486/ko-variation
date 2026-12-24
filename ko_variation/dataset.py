"""Versioned files shared by the three independent commands."""
from contextlib import closing, contextmanager
import json
from pathlib import Path
import sqlite3

import numpy as np

from . import __version__
from .discovery_store import atomic_json, digest

SCHEMA = "kovar-loci-1"
# Zero-based identifiers. Negative locus means ambiguous. Contig IDs start at 1.
OCCURRENCE = np.dtype([("unitig", "<i4"), ("sample", "<i4"), ("contig", "<i4"),
                       ("start", "<i8"), ("reverse", "?"), ("context", "<i4"),
                       ("locus", "<i4"), ("evidence", "u1")])
EVIDENCE = ("unresolved", "two_sided", "partial_context", "consensus")


def version_option(parser):
    parser.add_argument("--version", action="version", version=__version__)


def fingerprints(*names):
    return {name: digest(Path(__file__).with_name(name+".py")) for name in names}


def read_json(path):
    return json.loads(path.read_text(encoding="utf8"))


def incidental(path):
    """Desktop metadata and redirected logs are independent of run products."""
    return path.is_file() and (path.name in {".DS_Store", "Thumbs.db", "desktop.ini"}
                               or path.suffix.lower() == ".log")


def has_outputs(folder):
    return any(not incidental(p) for p in folder.iterdir())


@contextmanager
def output_dir(out, name, identity, resume):
    out.mkdir(exist_ok=True, parents=True)
    path = out / (name+"_identity.json")
    if has_outputs(out) and not (resume and path.is_file()):
        raise ValueError(f"Use an empty output directory or resume a {name} run")
    with closing(sqlite3.connect(out / ".coordinator.sqlite", timeout=0)) as lock:
        lock.execute("BEGIN EXCLUSIVE")
        if path.exists():
            if read_json(path) != identity:
                raise ValueError(f"Incompatible {name} inputs, code or settings. Use a fresh directory.")
        else:
            atomic_json(path, identity)
        yield


def dataset(folder, verify=None):
    manifest = read_json(folder / "manifest.json")
    if manifest.get("schema") != SCHEMA:
        raise ValueError("Incompatible reconstructed dataset format")
    for key in verify if verify is not None else manifest["products"]:
        if key not in manifest["products"]:
            raise ValueError(f"Reconstructed file missing from manifest: {key}")
        if digest(folder / key) != manifest["products"][key]:
            raise ValueError(f"Reconstructed file changed: {key}")
    return manifest


def calculation_dataset(folder, use_order):
    """Authenticate just the products consumed by this calculation path."""
    products = dataset(folder, [])["products"]
    required = ["presence.bin", "missing.bin", "lengths.npy", "circles.npy", "samples.tsv.gz"]
    if "placed.bin" in products:
        required.extend(["placed.bin", "placed_contig.npy", "placed_start.npy"])
    else:
        required.append("occurrences.bin")
    if use_order and "similar_loci.npy" in products:
        required.append("similar_loci.npy")
    return dataset(folder, required)


def file_rows(path, dtype=OCCURRENCE):
    with path.open("rb") as stream:
        while True:
            rows = np.fromfile(stream, dtype=dtype, count=262144)
            if not len(rows):
                break
            yield rows
