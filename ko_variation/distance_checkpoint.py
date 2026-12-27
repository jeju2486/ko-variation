"""Restart an expanded TSV at the last committed gzip member."""
import csv
import gzip
import hashlib
import io
from itertools import islice
import os

from .dataset import read_json
from .discovery_store import atomic_json


PART_ROWS = 262144


def write_distances(path, checkpoint, header, source):
    """source(skip) yields the deterministic suffix of the expanded pair stream."""
    partial = path.with_suffix(path.suffix + ".partial")
    saved = read_json(checkpoint) if checkpoint.exists() else None
    checksum = hashlib.sha256()
    count = saved["rows"] if saved else 0
    # Recover a crash between rename and publication of measured.json.
    if saved and saved["complete"] and not partial.exists():
        partial = path
    with partial.open("r+b" if saved else "w+b") as dest:
        if saved:
            remaining = saved["bytes"]
            while remaining:
                block = dest.read(min(remaining, 8 << 20))
                if not block:
                    raise ValueError("Truncated distance checkpoint")
                checksum.update(block)
                remaining -= len(block)
            if checksum.hexdigest() != saved["digest"]:
                raise ValueError("Distance checkpoint checksum mismatch")
            dest.truncate()  # Discard only uncommitted bytes.
            print(f"[calculate] verified {count:,} saved distance rows", flush=True)
        if not saved or not saved["complete"]:
            rows = iter(source(count))
            while True:
                buf = io.BytesIO()
                with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as gz, \
                        io.TextIOWrapper(gz, encoding="utf8", newline="") as text:
                    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
                    if not count:
                        writer.writerow(header)
                    before = count
                    for row in islice(rows, PART_ROWS):
                        writer.writerow(row)
                        count += 1
                if count > before or not count:
                    dest.write(buf.getbuffer())
                    checksum.update(buf.getbuffer())
                    dest.flush()
                    os.fsync(dest.fileno())
                complete = count - before < PART_ROWS
                atomic_json(checkpoint, dict(rows=count, bytes=dest.tell(),
                                             digest=checksum.hexdigest(), complete=complete))
                if complete:
                    break
    if partial != path:
        os.replace(partial, path)
    return count, checksum.hexdigest()
