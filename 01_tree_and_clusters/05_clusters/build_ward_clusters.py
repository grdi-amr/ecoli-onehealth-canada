#!/usr/bin/env python3
"""
Regenerate the Ward k=20 partition on the current cohort.

The existing one_health_amr/cluster_ward_k20.tsv covers 5,289 isolates and
dates from 9 June, before the 189 CANWARD and STEC genomes were added, so the
Adjusted Rand Index comparison in build_tree_height_clusters.py runs on only
5,279 isolates. This rebuilds it from the same Hamming distance matrix the NJ
tree was built from, so both partitions cover the same isolates.

Memory: the square matrix is ~240 MB at float64 for 5,468 isolates and the
condensed form another ~120 MB; SciPy's ward linkage adds its own working
space. Run on a compute node, not the login node:

    srun -p <partition> -A <account> --cpus-per-task=4 \
         --mem-per-cpu=8G --time=01:00:00 --pty bash
    python3 build_ward_clusters.py
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

BASE = os.environ.get("ECOLI_BASE", os.path.expanduser("~/ecoli_analysis"))
WORK_DIR = os.environ.get("ECOLI_WORK_DIR", f"{BASE}/bifrost_snp_5468")

p = argparse.ArgumentParser()
p.add_argument("--phylip",
               default=f"{WORK_DIR}/unitig_distances_5468.phylip")
p.add_argument("--out", default=None,
               help="default: one_health_amr/cluster_ward_k<K>.tsv")
p.add_argument("-k", type=int, default=int(os.environ.get("TARGET_K", 20)))
a = p.parse_args()
if a.out is None:
    a.out = f"{BASE}/one_health_amr/cluster_ward_k{a.k}.tsv"

# ── read the PHYLIP distance matrix ──────────────────────────────────────────
print(f"Reading {a.phylip} ...", flush=True)
with open(a.phylip) as fh:
    n = int(fh.readline().split()[0])
    names = []
    rows = []
    for line in fh:
        if not line.strip():
            continue
        parts = line.split()
        names.append(parts[0])
        rows.append(np.asarray(parts[1:], dtype=np.float64))
if len(names) != n:
    sys.exit(f"header says {n} taxa but {len(names)} rows were read")
print(f"  {n:,} isolates")

# full square or lower triangular -- handle both
if all(len(r) == n for r in rows):
    D = np.vstack(rows)
else:
    D = np.zeros((n, n), dtype=np.float64)
    for i, r in enumerate(rows):
        D[i, :len(r)] = r
        D[:len(r), i] = r
    print("  (lower-triangular input, mirrored)")

D = (D + D.T) / 2.0           # enforce exact symmetry
np.fill_diagonal(D, 0.0)
print(f"  matrix {D.shape}, max distance {D.max():.6f}")

# ── Ward linkage ─────────────────────────────────────────────────────────────
print("Condensing ...", flush=True)
cond = squareform(D, checks=False)
del D
print(f"  {cond.size:,} pairwise distances")

print("Ward linkage ...", flush=True)
Z = linkage(cond, method="ward")
del cond

lab = fcluster(Z, t=a.k, criterion="maxclust")
print(f"  {len(set(lab))} clusters at k={a.k}")

# ── number by decreasing size, matching the Cnn convention ───────────────────
order = pd.Series(lab).value_counts().index          # largest first
remap = {old: i + 1 for i, old in enumerate(order)}
out = pd.DataFrame({
    "isolate_id": names,
    "cluster_id": [f"C{remap[x]:02d}" for x in lab],
}).sort_values("isolate_id")

out.to_csv(a.out, sep="\t", index=False)
print(f"\nwrote {a.out}  ({len(out):,} isolates)")
print(out.cluster_id.value_counts().sort_index().to_string())
