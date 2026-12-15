#!/usr/bin/env python3
"""
Step 6 - midpoint-root the neighbour-joining tree and tidy its tip labels.

In the original analysis this work was done by
tree_height_clusters/build_tree_data_5468.py, which also emitted the JSON used
to draw Figure 1. It is separated here because rooting is a pipeline step and
figure preparation is not.

Tip labels: the upstream distance matrix historically carried absolute
assembly paths as taxon labels, so this script stripped them to basenames
(build_tree_data_5468.py line 65). With the basename fix now applied in
03_distances/pairwise_hamming.py the labels arrive clean, and the stripping
here is a harmless no-op retained for robustness. --require-clean turns it into
an assertion instead, for anyone who wants the stricter guarantee.

Midpoint rooting: the original pipeline rooted twice - once with dendropy at
the end of the SLURM script, then again with ete3 in build_tree_data_5468.py,
whose output overwrote the first. Only the ete3 result was used. This script
keeps one implementation; --backend selects it.

Usage:
  python3 root_and_relabel.py --in unitig_tree_5468.nwk \
                              --out unitig_tree_5468_rooted.nwk
"""

import argparse
import os
import sys


def strip_label(name):
    """/path/to/contigs_qc_filtered/ISOLATE.fa -> ISOLATE"""
    if name is None:
        return None
    base = os.path.basename(str(name).strip().strip("'\""))
    for ext in (".fa", ".fasta", ".fna"):
        if base.endswith(ext):
            base = base[: -len(ext)]
            break
    return base


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True, help="unrooted Newick")
    ap.add_argument("--out", required=True, help="midpoint-rooted Newick")
    ap.add_argument("--backend", choices=("ete3", "dendropy"), default="ete3",
                    help="midpoint rooting implementation (default: ete3, "
                         "matching the original analysis)")
    ap.add_argument("--require-clean", action="store_true",
                    help="fail if any tip label still looks like a file path")
    args = ap.parse_args()

    if args.backend == "ete3":
        try:
            from ete3 import Tree
        except ImportError:
            sys.exit("ete3 is required for --backend ete3")

        tree = Tree(args.inp, format=1)
        tips = tree.get_leaves()
        print(f"  {len(tips)} tips")

        dirty = [t.name for t in tips if t.name != strip_label(t.name)]
        if dirty and args.require_clean:
            sys.exit(f"ERROR: {len(dirty)} tip labels are not clean isolate ids; "
                     f"first: {dirty[0]}")
        for t in tips:
            t.name = strip_label(t.name)

        names = [t.name for t in tree.get_leaves()]
        if len(names) != len(set(names)):
            sys.exit("ERROR: duplicate tip labels after relabelling")

        tree.set_outgroup(tree.get_midpoint_outgroup())
        tree.write(outfile=args.out, format=1)

    else:
        try:
            import dendropy
        except ImportError:
            sys.exit("dendropy is required for --backend dendropy")

        tree = dendropy.Tree.get(path=args.inp, schema="newick",
                                 preserve_underscores=True)
        taxa = tree.taxon_namespace
        print(f"  {len(taxa)} tips")

        dirty = [t.label for t in taxa if t.label != strip_label(t.label)]
        if dirty and args.require_clean:
            sys.exit(f"ERROR: {len(dirty)} tip labels are not clean isolate ids; "
                     f"first: {dirty[0]}")
        for t in taxa:
            t.label = strip_label(t.label)

        labels = [t.label for t in taxa]
        if len(labels) != len(set(labels)):
            sys.exit("ERROR: duplicate tip labels after relabelling")

        tree.reroot_at_midpoint(update_bipartitions=False)
        tree.write(path=args.out, schema="newick",
                   suppress_rooting=True, unquoted_underscores=True)

    print(f"Written: {args.out}")
    print(f"  backend: {args.backend}")
    if dirty:
        print(f"  relabelled {len(dirty)} tips from paths to isolate ids")
    return 0


if __name__ == "__main__":
    sys.exit(main())
