"""Run Pyseer's draft annotation with contig-safe exact hits."""
import argparse
from contextlib import closing
import csv
from pathlib import Path
import sqlite3
import sys


BOUNDARY_COLUMNS = ("locus", "reference", "contig", "qualified_contig",
                    "hit_start", "hit_end", "contig_length")


def filter_draft_hits(bwa_iter, contigs, loci, rejected):
    """Agree with Pyseer's remaining-query order across successive draft references."""
    remaining = list(loci)

    def mapper(reference, fasta, algorithm):
        if algorithm != "fastmap":
            raise ValueError(f"Expected draft fastmap hits, got {algorithm}")
        unmatched = []
        for locus, hit in zip(remaining, bwa_iter(reference, fasta, algorithm), strict=True):
            valid = []
            for contig, start, end, strand in hit.positions:
                geometry = contigs.get(contig)
                if geometry is None:
                    raise ValueError(f"Unknown qualified contig {contig} in {reference} for unitig {locus}")
                sample, original, length = geometry
                if not 1 <= start <= min(end, length):
                    raise ValueError(f"Invalid start for unitig {locus}: {sample}/{original} "
                                     f"{start}-{end} on a {length} bp contig")
                # BWA fastmap can report a hit spanning adjacent entries in
                # its concatenated reference index. Its start determines the
                # reported contig, but the full hit must fit inside that contig.
                if end > length:
                    rejected.writerow((locus, sample, original, contig, start, end, length))
                else:
                    valid.append((contig, start, end, strand))
            if len(valid) != len(hit.positions):
                hit = hit._replace(mapped=bool(valid), positions=valid)
            if not hit.mapped:
                unmatched.append(locus)
            yield hit
        remaining[:] = unmatched

    return mapper


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("queries", type=Path)
    parser.add_argument("references", type=Path)
    parser.add_argument("hits", type=Path)
    parser.add_argument("--geometry", type=Path, required=True)
    parser.add_argument("--boundary-audit", type=Path, required=True)
    parser.add_argument("--tmp-prefix", type=Path, required=True)
    args = parser.parse_args(argv)

    with args.queries.open(encoding="utf-8", newline="") as stream:
        loci = [int(row["locus"]) for row in csv.DictReader(stream, delimiter="\t")]
    database = args.geometry.resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(database, uri=True)) as db:
        contigs = {contig: (sample, original, length) for contig, sample, original, length in
                   db.execute("SELECT contig, reference, original_contig, length FROM contigs")}

    from pyseer.kmer_mapping import annotate_hits

    with args.boundary_audit.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(BOUNDARY_COLUMNS)
        original_iter, original_argv = annotate_hits.bwa_iter, sys.argv
        annotate_hits.bwa_iter = filter_draft_hits(original_iter, contigs, loci, writer)
        sys.argv = ["annotate_hits", str(args.queries), str(args.references), str(args.hits),
                    "--tmp-prefix", str(args.tmp_prefix)]
        try:
            annotate_hits.main()
        finally:
            annotate_hits.bwa_iter, sys.argv = original_iter, original_argv
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
