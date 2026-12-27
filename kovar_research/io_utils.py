from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np



@dataclass
class FastaMatrix:
    sample_names: list[str]
    X: np.ndarray  # samples x loci, uint8, 1=presence, 0=absence


def read_fake_fasta(path: str | Path, presence_char: str = "C", absence_char: str = "A") -> FastaMatrix:
    """Read PAN-GWES-style fake FASTA as samples x loci binary matrix.

    Default encoding: A=absent=0, C=present=1.
    """
    path = Path(path)
    pchar = presence_char.upper()
    achar = absence_char.upper()
    if len(pchar) != 1 or len(achar) != 1 or pchar == achar:
        raise ValueError("presence_char and absence_char must be different single characters")

    names: list[str] = []
    seqs: list[str] = []
    name: Optional[str] = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    names.append(name)
                    seqs.append("".join(chunks).upper())
                name = line[1:].split()[0]
                chunks = []
            else:
                if name is None:
                    raise ValueError(f"FASTA sequence encountered before header in {path}")
                chunks.append(line)
        if name is not None:
            names.append(name)
            seqs.append("".join(chunks).upper())

    if not names:
        raise ValueError(f"No FASTA records found in {path}")
    if len(set(names)) != len(names):
        raise ValueError("Duplicate sample names found in FASTA")
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise ValueError(f"FASTA records have unequal lengths: {sorted(lengths)[:10]}")

    n = len(seqs)
    L = len(seqs[0])
    X = np.empty((n, L), dtype=np.uint8)
    valid = {pchar, achar}
    pbyte = pchar.encode("ascii")
    for i, seq in enumerate(seqs):
        bad = set(seq) - valid
        if bad:
            raise ValueError(
                f"Unexpected characters in {names[i]}: {sorted(bad)}. "
                f"Expected only {achar}/{pchar}."
            )
        arr = np.frombuffer(seq.encode("ascii"), dtype="S1")
        X[i, :] = (arr == pbyte).astype(np.uint8)
    return FastaMatrix(names, X)
