#!/usr/bin/env python3
"""
Pairwise Hamming distances from a unitig presence/absence table.

Reads the Bifrost query output (unitigs as rows, isolates as columns, 0/1) and
writes a lower-triangular PHYLIP distance matrix.

The table is far too large to hold in memory (55 GB for 5,319,221 unitigs x
5,468 isolates), so it is streamed in chunks and the distance is accumulated
from two running quantities:

    row_sums[i] = number of retained unitigs present in isolate i
    dot[i][j]   = number of retained unitigs present in both i and j

from which the Hamming distance follows directly:

    D[i][j] = (row_sums[i] + row_sums[j] - 2 * dot[i][j]) / n_kept

i.e. the proportion of retained unitigs on which the two isolates disagree.

Unitigs present in fewer than FREQ_LOW or more than FREQ_HIGH of isolates are
excluded: a unitig at or near fixation, or at or near absence, contributes
almost nothing to any pairwise comparison while still adding to the
denominator.

Usage:
  python3 pairwise_hamming.py \
      --pa-table   unitig_query_5468.tsv \
      --id-map     assembly_id_map_5468.tsv \
      --out        unitig_distances_5468.phylip \
      --low 0.05 --high 0.95 --chunk 50000
"""

import argparse
import os
import sys

import numpy as np


def load_id_map(path):
    """assembly path -> isolate id, keyed on the assembly file's basename."""
    import pandas as pd

    df = pd.read_csv(path, sep="\t")
    for col in ("path", "isolate_id"):
        if col not in df.columns:
            sys.exit(f"{path}: expected a '{col}' column, found {list(df.columns)}")
    keys = df["path"].apply(lambda p: os.path.splitext(os.path.basename(str(p)))[0])
    return dict(zip(keys, df["isolate_id"].astype(str)))


def resolve_names(samples, path2id, strict=True):
    """Map the table's column headers (absolute assembly paths) to isolate ids.

    NOTE: the original pipeline stripped only the 'contigs_qc_filtered/'
    component here, leaving an absolute path that never matched a basename key.
    Every sample therefore fell back to its raw path, which is why the PHYLIP
    matrix and the unrooted tree carry full paths as taxon labels. Keying on
    the basename fixes it at source; `strict` makes a failure loud rather than
    silent.
    """
    named, unresolved = [], []
    for s in samples:
        key = os.path.splitext(os.path.basename(str(s)))[0]
        if key in path2id:
            named.append(path2id[key])
        else:
            unresolved.append(s)
            named.append(s)

    if unresolved:
        msg = (f"{len(unresolved)} of {len(samples)} samples did not resolve to "
               f"an isolate id; first few: {unresolved[:3]}")
        if strict:
            sys.exit("ERROR: " + msg + "\n(use --no-strict to write paths instead)")
        print("WARNING: " + msg, file=sys.stderr)

    dup = len(named) - len(set(named))
    if dup:
        sys.exit(f"ERROR: {dup} duplicate taxon labels after renaming")

    return named


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pa-table", required=True, help="Bifrost query TSV")
    ap.add_argument("--id-map", required=True, help="assembly path -> isolate id TSV")
    ap.add_argument("--out", required=True, help="output PHYLIP matrix")
    ap.add_argument("--low", type=float, default=0.05)
    ap.add_argument("--high", type=float, default=0.95)
    ap.add_argument("--chunk", type=int, default=50_000)
    ap.add_argument("--no-strict", action="store_true",
                    help="warn rather than exit when a sample does not resolve")
    args = ap.parse_args()

    # --- header ------------------------------------------------------------
    with open(args.pa_table) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    samples = header[1:]
    n = len(samples)
    if n == 0:
        sys.exit(f"{args.pa_table}: no sample columns in header")

    lo = int(np.ceil(args.low * n))
    hi = int(np.floor(args.high * n))
    print(f"Samples: {n} | Keeping unitigs in {lo}-{hi} samples", flush=True)

    # --- resolve names before the long pass, so a mapping error fails fast --
    path2id = load_id_map(args.id_map)
    named = resolve_names(samples, path2id, strict=not args.no_strict)
    print(f"Resolved {len(named)} sample names via {args.id_map}", flush=True)

    # --- stream ------------------------------------------------------------
    dot = np.zeros((n, n), dtype=np.float64)
    row_sums = np.zeros(n, dtype=np.float64)
    counters = {"kept": 0, "total": 0}

    def process(lines):
        mat = np.array([[int(c) for c in row] for row in lines], dtype=np.float32)
        counters["total"] += mat.shape[0]
        counts = mat.sum(axis=1)
        mat = mat[(counts >= lo) & (counts <= hi)]
        if mat.shape[0] == 0:
            return
        m = mat.T                       # isolates x unitigs
        dot[...] += m @ m.T
        row_sums[...] += m.sum(axis=1)
        counters["kept"] += mat.shape[0]

    with open(args.pa_table) as fh:
        fh.readline()                   # header
        chunk = []
        for raw in fh:
            parts = raw.rstrip("\n").split("\t", 1)
            if len(parts) < 2:
                continue
            chunk.append(parts[1].split("\t"))
            if len(chunk) == args.chunk:
                process(chunk)
                chunk = []
                print(f"  {counters['total']:,} processed | "
                      f"{counters['kept']:,} kept", flush=True)
        if chunk:
            process(chunk)

    print(f"Total: {counters['total']:,} | Kept: {counters['kept']:,}", flush=True)
    if counters["kept"] == 0:
        sys.exit("ERROR: no unitigs passed the frequency filter")

    # --- distances ---------------------------------------------------------
    D = (row_sums[:, None] + row_sums[None, :] - 2.0 * dot) / counters["kept"]
    np.fill_diagonal(D, 0.0)
    D = np.clip(D, 0.0, 1.0)

    with open(args.out, "w") as out:
        out.write(f"    {n}\n")
        for i, s in enumerate(named):
            row = "\t".join(f"{D[i, j]:.6f}" for j in range(i + 1))
            out.write(f"{s}\t{row}\n")

    print(f"Distance matrix: {args.out}", flush=True)
    print(f"  retained unitigs : {counters['kept']:,} of {counters['total']:,} "
          f"({100.0 * counters['kept'] / counters['total']:.1f}%)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
