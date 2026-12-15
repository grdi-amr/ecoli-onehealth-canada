#!/usr/bin/env python3
"""
Verify that the tree-height clusters really are a single horizontal cut of the
tree at the stated threshold.

Reviewer question (C. Laing): "Are the clusters properly defined by height?"

Being monophyletic is NOT enough to answer this. A set of clades picked at
assorted depths would also be monophyletic. A height cut makes a stronger
claim: there is one threshold t such that

    depth(cluster root)        >= t     for every cluster
    depth(parent of that root) <  t     for every cluster
    depth(backbone node)       <  t     for every node above the cut

where depth = root-to-node distance along branch lengths.

If all three hold, the partition is exactly the set of subtrees produced by
slicing the rooted tree once at depth t, which is what "tree-height clusters"
asserts.

Usage:
  python3 check_height_cut.py --tree ../bifrost_snp_5468/unitig_tree_5468_rooted.nwk \
      --clusters cluster_assignments.tsv --threshold 0.0616
"""

import argparse
import os
import sys
from collections import defaultdict

try:
    from Bio import Phylo
except ImportError:
    sys.exit("biopython is required:  pip install --break-system-packages biopython")


_EXTS = (".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".gz")


def norm(label):
    if label is None:
        return None
    nm = os.path.basename(str(label).strip().strip("'\""))
    changed = True
    while changed:
        changed = False
        for ext in _EXTS:
            if nm.endswith(ext):
                nm = nm[: -len(ext)]
                changed = True
    return nm


def load_clusters(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        clu_col = 1
        for i, h in enumerate(header):
            if "cluster" in h.lower() and i != 0:
                clu_col = i
                break
        out = {}
        for line in fh:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) > clu_col:
                out[norm(p[0])] = p[clu_col].strip()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--threshold", type=float, required=True,
                    help="the branch-length cut used to define the clusters")
    ap.add_argument("--tol", type=float, default=1e-9,
                    help="numerical tolerance when comparing depths")
    args = ap.parse_args()
    t = args.threshold

    clusters = load_clusters(args.clusters)
    tree = Phylo.read(args.tree, "newick")

    # root-to-node distance for every node, and a parent lookup
    depths = tree.depths()
    if not depths or max(depths.values()) == 0:
        depths = tree.depths(unit_branch_lengths=False)

    parent = {}
    for clade in tree.find_clades(order="level"):
        for ch in clade.clades:
            parent[id(ch)] = clade

    by_cluster = defaultdict(list)
    for tip in tree.get_terminals():
        n = norm(tip.name)
        if n in clusters:
            by_cluster[clusters[n]].append(tip)

    print(f"tree       : {args.tree}")
    print(f"clusters   : {args.clusters}")
    print(f"threshold  : {t}")
    print(f"clusters   : {len(by_cluster)}")
    print(f"tips       : {len(tree.get_terminals())}")

    # ---- cluster roots -----------------------------------------------------
    print("\n=== CLUSTER ROOT DEPTHS ===")
    print("  a height cut requires  depth(parent) < t <= depth(root)")
    print(f"\n  {'cluster':<9}{'n':>7}{'depth(root)':>14}{'depth(parent)':>16}  verdict")

    bad = []
    roots = {}
    for c in sorted(by_cluster, key=lambda x: (-len(by_cluster[x]), x)):
        members = by_cluster[c]
        mrca = members[0] if len(members) == 1 else tree.common_ancestor(members)
        roots[c] = mrca
        d = depths.get(mrca)
        p = parent.get(id(mrca))
        dp = depths.get(p) if p is not None else None

        ok_root = d is not None and d >= t - args.tol
        ok_par = dp is None or dp < t + args.tol
        verdict = "ok" if (ok_root and ok_par) else "FAIL"
        if verdict == "FAIL":
            bad.append((c, d, dp))

        ds = f"{d:.6f}" if d is not None else "-"
        ps = f"{dp:.6f}" if dp is not None else "(root)"
        print(f"  {c:<9}{len(members):>7}{ds:>14}{ps:>16}  {verdict}")

    # ---- backbone ----------------------------------------------------------
    root_ids = {id(v) for v in roots.values()}
    above, below = [], []
    for clade in tree.find_clades():
        if clade.is_terminal():
            continue
        d = depths.get(clade)
        if d is None:
            continue
        if id(clade) in root_ids:
            continue
        # is this node above the cut (backbone) or inside a cluster?
        if d < t - args.tol:
            above.append(clade)
        else:
            below.append(clade)

    print("\n=== BACKBONE ===")
    print(f"  internal nodes strictly above the cut : {len(above)}")
    print(f"  expected for {len(by_cluster)} clusters              : {len(by_cluster) - 1}")
    if len(above) == len(by_cluster) - 1:
        print("  OK: exactly k-1 nodes lie above the cut, as a single slice requires.")
    else:
        print("  !! mismatch - the partition is not a single slice at this threshold.")

    if above:
        dmax = max(depths[c] for c in above)
        print(f"  deepest backbone node                 : {dmax:.6f}  (< {t})")

    if roots:
        dmin = min(depths[r] for r in roots.values() if depths.get(r) is not None)
        print(f"  shallowest cluster root               : {dmin:.6f}  (>= {t})")

    # ---- verdict -----------------------------------------------------------
    print("\n=== RESULT ===")
    if bad:
        print(f"  FAIL: {len(bad)} cluster(s) are not consistent with a cut at {t}:")
        for c, d, dp in bad:
            print(f"        {c}: depth(root)={d}, depth(parent)={dp}")
        return 1
    if len(above) != len(by_cluster) - 1:
        print("  FAIL: node counts above the cut do not match a single slice.")
        return 1
    print(f"  PASS: every cluster root lies at or below depth {t} and every")
    print(f"        parent above it. The partition is exactly the set of")
    print(f"        subtrees obtained by cutting the rooted tree once at {t}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
