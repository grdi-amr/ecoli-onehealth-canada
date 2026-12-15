#!/usr/bin/env python3
"""
Verify that the tree-height clusters are consistent with the tree used to draw
Figure 1.

Three checks, in increasing strictness:

  1. LABEL OVERLAP  - do the tree tip labels match the cluster assignment ids?
                      (the PHYLIP/path bug that broke the Ward comparison)
  2. CONTIGUITY     - does each cluster occupy a single unbroken block in the
                      tree's tip order? This is what determines whether the
                      cluster ring in Figure 1 can appear as solid arcs.
  3. MONOPHYLY      - is each cluster exactly the leaf set of one node?
                      This is the strict version: it fails if a cluster is
                      contiguous but the enclosing clade also swallows tips
                      belonging to another cluster.

Usage:
  python3 check_tree_cluster_fit.py --tree <tree.nwk> --clusters cluster_assignments.tsv
  python3 check_tree_cluster_fit.py --tree <tree.nwk> --clusters cluster_assignments.tsv \
      --itol-colors TREE_COLORS_clusters.txt
"""

import argparse
import os
import sys
from collections import Counter, defaultdict

try:
    from Bio import Phylo
except ImportError:
    sys.exit("biopython is required:  pip install --break-system-packages biopython")


# ---------------------------------------------------------------- label fixing

_EXTS = (".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".gz")


def norm(label):
    """Strip directory paths and assembly extensions from a tip label.

    The tree files in this pipeline have carried full paths at least once
    (/Drives/.../all_contigs/SRR34910761.fa), which silently produces a zero
    overlap with cluster_assignments.tsv.
    """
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


# ---------------------------------------------------------------------- inputs


def load_clusters(path):
    """Read cluster_assignments.tsv -> {isolate_id: cluster}.

    Accepts any 2+ column TSV; uses the first column as the id and looks for a
    column whose header contains 'cluster', falling back to the second column.
    """
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        id_col = 0
        clu_col = 1
        for i, h in enumerate(header):
            if "cluster" in h.lower() and i != id_col:
                clu_col = i
                break
        if len(header) < 2:
            sys.exit(f"{path}: expected at least 2 columns, got {header}")

        out = {}
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(id_col, clu_col):
                continue
            out[norm(parts[id_col])] = parts[clu_col].strip()
    return out, header


def load_tree(path):
    fmt = "newick"
    if path.endswith((".nex", ".nexus")):
        fmt = "nexus"
    tree = Phylo.read(path, fmt)
    return tree


# ---------------------------------------------------------------------- checks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", required=True, help="Newick/Nexus tree drawn in Figure 1")
    ap.add_argument("--clusters", required=True, help="cluster_assignments.tsv")
    ap.add_argument(
        "--itol-colors",
        default=None,
        metavar="OUT",
        help="also write an iTOL TREE_COLORS file colouring each cluster clade",
    )
    ap.add_argument(
        "--min-size",
        type=int,
        default=0,
        help="only colour clusters with at least this many isolates (default 0 = all)",
    )
    args = ap.parse_args()

    clusters, header = load_clusters(args.clusters)
    print(f"cluster file  : {args.clusters}")
    print(f"  header      : {header}")
    print(f"  isolates    : {len(clusters)}")
    print(f"  clusters    : {len(set(clusters.values()))}")

    tree = load_tree(args.tree)
    terminals = tree.get_terminals()
    raw_names = [t.name for t in terminals]
    tip_names = [norm(n) for n in raw_names]
    print(f"\ntree file     : {args.tree}")
    print(f"  tips        : {len(tip_names)}")
    print(f"  example raw : {raw_names[0]!r}")
    print(f"  example norm: {tip_names[0]!r}")

    # ---- check 1: overlap -------------------------------------------------
    tip_set = set(tip_names)
    clu_set = set(clusters)
    common = tip_set & clu_set
    print("\n=== 1. LABEL OVERLAP ===")
    print(f"  tips in tree           : {len(tip_set)}")
    print(f"  ids in cluster table   : {len(clu_set)}")
    print(f"  common                 : {len(common)}")
    print(f"  tree-only (unassigned) : {len(tip_set - clu_set)}")
    print(f"  table-only (not drawn) : {len(clu_set - tip_set)}")

    dup = [n for n, c in Counter(tip_names).items() if c > 1]
    if dup:
        print(f"  !! duplicate tip labels after normalisation: {len(dup)}")
        print(f"     e.g. {dup[:5]}")

    if not common:
        print("\n  FAIL: zero overlap. The tip labels do not match the cluster ids.")
        print("        Compare the two example labels printed above.")
        return 1

    pct = 100.0 * len(common) / max(len(tip_set), 1)
    if pct < 95:
        print(f"\n  WARNING: only {pct:.1f}% of tips have a cluster assignment.")
    else:
        print(f"\n  OK: {pct:.1f}% of tips have a cluster assignment.")

    for n in sorted(tip_set - clu_set)[:10]:
        print(f"     tree-only example: {n}")

    # ---- check 2: contiguity in tip order ---------------------------------
    print("\n=== 2. CONTIGUITY IN TIP ORDER ===")
    print("  (a cluster that is split into >1 block cannot draw as a solid arc)")

    order = [n for n in tip_names if n in clusters]
    runs = defaultdict(int)
    prev = None
    for n in order:
        c = clusters[n]
        if c != prev:
            runs[c] += 1
        prev = c

    sizes = Counter(clusters[n] for n in order)
    broken = []
    print(f"\n  {'cluster':<10}{'n':>7}{'blocks':>9}")
    for c in sorted(sizes, key=lambda x: (-sizes[x], x)):
        flag = "" if runs[c] == 1 else "   <-- split"
        print(f"  {c:<10}{sizes[c]:>7}{runs[c]:>9}{flag}")
        if runs[c] != 1:
            broken.append(c)

    if broken:
        print(f"\n  FAIL: {len(broken)} cluster(s) are not contiguous: {', '.join(broken)}")
        print("        The ring in Figure 1 will show these as scattered fragments.")
    else:
        print("\n  OK: every cluster occupies exactly one unbroken block of tips.")

    # ---- check 3: monophyly ------------------------------------------------
    print("\n=== 3. MONOPHYLY ===")
    print("  (is each cluster exactly the leaf set of a single node?)")

    by_cluster = defaultdict(list)
    for t in terminals:
        n = norm(t.name)
        if n in clusters:
            by_cluster[clusters[n]].append(t)

    mrca_nodes = {}
    impure = []
    print(f"\n  {'cluster':<10}{'n':>7}{'clade_size':>12}{'intruders':>11}")
    for c in sorted(by_cluster, key=lambda x: (-len(by_cluster[x]), x)):
        members = by_cluster[c]
        if len(members) == 1:
            mrca = members[0]
            clade_leaves = [members[0]]
        else:
            mrca = tree.common_ancestor(members)
            clade_leaves = mrca.get_terminals()
        mrca_nodes[c] = mrca
        intruders = sum(
            1 for lf in clade_leaves
            if clusters.get(norm(lf.name)) not in (c, None)
        )
        flag = "" if intruders == 0 else "   <-- impure"
        print(f"  {c:<10}{len(members):>7}{len(clade_leaves):>12}{intruders:>11}{flag}")
        if intruders:
            impure.append((c, intruders))

    if impure:
        print(f"\n  FAIL: {len(impure)} cluster(s) are not monophyletic:")
        for c, k in impure:
            print(f"        {c}: enclosing clade contains {k} tip(s) from other clusters")
        print("\n  This means the tree being drawn is NOT the tree the clusters came")
        print("  from, or it was re-rooted / re-ladderised after clustering.")
    else:
        print("\n  OK: every cluster is exactly one clade. The cladogram fits the")
        print("      clustering, and the ring in Figure 1 is faithful to the tree.")

    # ---- optional: iTOL branch colours ------------------------------------
    if args.itol_colors:
        write_itol(args.itol_colors, mrca_nodes, sizes, args.min_size, tree)
        print(f"\n  wrote iTOL TREE_COLORS file: {args.itol_colors}")
        print("  Drag it onto the iTOL tree to colour each cluster's branches and")
        print("  shade its wedge, which is what the reviewer is asking for.")

    print()
    ok = bool(common) and not broken and not impure
    print("RESULT:", "PASS - cladogram fits the clustering" if ok else "CHECK FAILED - see above")
    return 0 if ok else 1


# ----------------------------------------------------------------- iTOL output

# Okabe-Ito extended; distinguishable at the top, greys for the small clusters
_PALETTE = [
    "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7",
    "#56B4E9", "#F0E442", "#000000", "#8C564B", "#17BECF",
]
_GREY = "#BBBBBB"


def write_itol(path, mrca_nodes, sizes, min_size, tree):
    """Write an iTOL TREE_COLORS dataset.

    Each cluster gets:
      - a 'range' line on its MRCA  -> shaded wedge behind the clade
      - a 'clade' line on its MRCA  -> coloured branches within the clade

    Clusters below --min-size are left grey so that colour is spent on the
    clusters that carry enough isolates to be interpretable.
    """
    # iTOL identifies an internal node by any two of its descendant leaves.
    def node_id(node):
        leaves = node.get_terminals()
        if len(leaves) == 1:
            return leaves[0].name
        return f"{leaves[0].name}|{leaves[-1].name}"

    ordered = sorted(sizes, key=lambda x: (-sizes[x], x))
    with open(path, "w") as fh:
        fh.write("TREE_COLORS\nSEPARATOR TAB\nDATA\n")
        ci = 0
        for c in ordered:
            if c not in mrca_nodes:
                continue
            if sizes[c] < min_size:
                color = _GREY
            else:
                color = _PALETTE[ci % len(_PALETTE)]
                ci += 1
            nid = node_id(mrca_nodes[c])
            fh.write(f"{nid}\trange\t{color}\t{c}\n")
            fh.write(f"{nid}\tclade\t{color}\tnormal\t2\n")


if __name__ == "__main__":
    sys.exit(main())
