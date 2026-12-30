"""Versioned files shared by the three independent commands."""
from contextlib import closing, contextmanager
import hashlib
import json
from pathlib import Path
import sqlite3

import numpy as np

from . import __version__
from .discovery_store import atomic_json, digest

SCHEMA = "kovar-loci-1"
# Bump the corresponding revision when saved work can no longer be reused.
REVISIONS = {"reconstruction": 1, "calculation": 2}
# Original v0.9.7 LF and CRLF fingerprints of modules with compatible changes.
# For unversioned checkpoints every other module still has to match exactly.
LEGACY = {
    "bounded_loci": ("7e97414d6483a9cf2df5c1e55579982b7a5750b8ba1177582bda9732cc16ead8",
                     "3703c1e16dd163cfb7de807443bf7f4e818e4ab862e64012184b131a3f6ceecc"),
    "discovery_store": ("a7594a210eeccd8b5bb4b960e9ab872b4b1dbd6d8de1d135644472af62497d33",
                        "9f5720380a86ef4263e1381ed160f8b0c098d6e0310579a137a86ff9ab067330"),
    "locus_models": ("bfae9ed71d4b42eacf895ce1f3d3cdf60135690d836cf86667f6674db3d07565",
                     "9ad9fa40cea2ea6235e4477f9f0f36ab5e76bd5cf5ba1e0bf01d2e2b9fa09b8d"),
    "dataset": ("2da90c8de8bf5f97c05f871ace6a8cfdff0de033648f7782a6ca8a2fdb4b2c79",
                "124ebf0c180dc57ee4719f219620bde189aaf5d219153d7e82763d60caaaab9f"),
    "reconstruct": ("359bfdc3a1a70f5670953a2df34fcb45ea930696e521c311a1f665edbb57009d",
                    "fc4a83f3301406bfca1bbfa2c41e707288cc99496e11a478cf5c918e51343da4"),
    "calculate": ("917e3d7ee1264cc158343793ad74257fefb2736524036009bdc0dd353cacf728",
                  "f725636c8baf8e94651aae59c54a1789ce03f9e935025d5523705ed434553c3d"),
}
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
                               or path.suffix.lower() in {".log", ".md", ".txt", ".out", ".err"})


def compatible(previous, current):
    """Keep exact input and setting checks. Source hashes record provenance."""
    if "revision" not in previous:
        if current["revision"] != 1:
            return False
        expected = dict(current)
        del expected["revision"]
        if "manifest" in expected:
            expected["dataset"] = expected.pop("manifest")
        code = dict(expected["code"])
        for module, hashes in LEGACY.items():
            old = previous.get("code", {}).get(module)
            if module in code and old in hashes:
                code[module] = old
        return previous == dict(expected, code=code)

    def contract(identity):
        values = dict(identity)
        values.pop("code")
        values.pop("manifest", None)
        for key in ("numpy", "scipy", "numba", "matcher"):
            if values.get(key):
                values[key] = values[key].split(".")[:2]
        return values
    return contract(previous) == contract(current)


@contextmanager
def output_dir(out, name, identity, resume, *, reset=None):
    out.mkdir(exist_ok=True, parents=True)
    path = out / (name+"_identity.json")
    existing = (resume or reset is not None) and path.is_file()
    if not existing and any(not incidental(p) for p in out.iterdir()):
        raise ValueError(f"Use an empty output directory or resume a {name} run")
    with closing(sqlite3.connect(out / ".coordinator.sqlite", timeout=0)) as lock:
        lock.execute("BEGIN EXCLUSIVE")
        if reset and path.is_file():
            reset(out, read_json(path))
            atomic_json(path, identity)
        elif path.exists():
            if not compatible(read_json(path), identity):
                raise ValueError(f"Incompatible {name} inputs, settings or revision. Use a fresh directory.")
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


def dataset_key(manifest):
    """Keep the locus mapping, calls and coordinates bound to each result."""
    products = {k: v for k, v in manifest["products"].items() if k != "reconstruction_summary.json"}
    payload = json.dumps(dict(manifest, products=products), sort_keys=True)
    return hashlib.sha256(payload.encode()).hexdigest()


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
