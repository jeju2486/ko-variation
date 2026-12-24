"""Optional offline, sparse rank index for repeated regional views of a result."""
from contextlib import closing
import csv
import gzip
import json
from pathlib import Path
import sqlite3

from .discovery_store import digest

TILE = 256
KEYS = ("predictor_locus", "response_locus", "beta", "beta_status", "beta_method",
        "min_gap_bp", "measured", "unknown", "unchecked", "anchor_predictor", "changed_samples")


def stream(path):
    with gzip.open(path, "rt", newline="", encoding="utf8") as source:
        for item in csv.DictReader(source, delimiter="\t"):
            if item["distance_status"] == "DISTAL":
                yield item


def signature(path, summary):
    info = path.stat()
    return json.dumps([1, TILE, summary["dataset"], summary["associations_digest"],
                       info.st_size, info.st_mtime_ns])


def build(index, path, rank, identity):
    index.parent.mkdir(parents=True, exist_ok=True)
    # An incomplete build is never published as a finished index.
    import tempfile
    with tempfile.TemporaryDirectory(dir=index.parent) as tmp:
        target = Path(tmp)/"matrix.sqlite"
        with closing(sqlite3.connect(target)) as db, db:
            db.execute("CREATE TABLE identity(value TEXT)")
            db.execute("INSERT INTO identity VALUES(?)", (identity,))
            db.execute("""CREATE TABLE hits(t INTEGER, s INTEGER, a INTEGER, b INTEGER,
                       u INTEGER,v INTEGER,beta TEXT,status TEXT,method TEXT,gap INTEGER,
                       measured INTEGER,unknown INTEGER,unchecked INTEGER,anchor INTEGER,k INTEGER,
                       PRIMARY KEY(t,s,a,b)) WITHOUT ROWID""")

            def rows():
                for item in stream(path):
                    a, b = (int(rank[int(item[key])]) for key in KEYS[:2])
                    yield a//TILE, b//TILE, a, b, *(item.get(key,"") for key in KEYS)
            db.executemany("INSERT INTO hits VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", rows())
        if index.exists():
            raise FileExistsError(index)
        target.rename(index)


def select(args, summary, rank, rows, cols):
    path = args.results/"associations.tsv.gz"
    index = args.index
    identity = signature(path, summary)
    if index is None or not index.exists():
        if summary["associations_digest"] != digest(path):
            raise ValueError("Association export changed since calculation")
        if index is None:
            yield from stream(path)
            return
        build(index, path, rank, identity)
    with closing(sqlite3.connect(index.resolve().as_uri()+"?mode=ro", uri=True)) as db:
        stored, = db.execute("SELECT value FROM identity").fetchone()
        if stored != identity:
            # A transfer or touch can change mtime without changing the exported bytes.
            if json.loads(stored)[:-1] != json.loads(identity)[:-1] or digest(path) != summary["associations_digest"]:
                raise ValueError("Association export changed or incompatible index. Use a new index path.")
        for flipped, (x,y) in enumerate(((rows,cols),(cols,rows))):
            if flipped and rows == cols:
                break
            for t in range(x[0]//TILE, (x[1]-1)//TILE+1):
                result = db.execute("""SELECT a,b,u,v,beta,status,method,gap,measured,unknown,unchecked,anchor,k
                    FROM hits WHERE t=? AND s BETWEEN ? AND ? AND a>=? AND a<? AND b>=? AND b<?""",
                                    (t, y[0]//TILE, (y[1]-1)//TILE, *x, *y))
                for a,b,*item in result:
                    if flipped and rows[0] <= a < rows[1] and cols[0] <= b < cols[1]:
                        continue
                    yield dict(zip(KEYS, item))
