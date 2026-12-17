#!/usr/bin/env python3
"""
Collect EzClermont per-isolate output into one table, and cross-tabulate
phylogroup against the tree-height clusters.

The cross-tabulation is the point. Tree-height clusters are defined by one
method on one distance matrix; Clermont phylogroups are assigned by an
independent in-silico typing scheme. If the clusters correspond to
phylogroups, that is external corroboration that the partition captures real
lineage structure rather than an artefact of the unitig distance.

Outputs:
  <prefix>_phylogroups.tsv        isolate_id, phylogroup
  <prefix>_tc_crosstab.tsv        clusters x phylogroups, counts
  <prefix>_tc_purity.tsv          per cluster: n, dominant phylogroup, purity
  <prefix>_sector_crosstab.tsv    sectors x phylogroups (with --metadata)

Usage:
  python3 collect_phylogroups.py \
      --clermont-dir phylogroups/clermont_out \
      --clusters tree_height_clusters/cluster_assignments.tsv \
      --metadata pyseer/publication_figures/supp_table_S1_metadata_5468.csv \
      --prefix phylogroups/phylo
"""

import argparse
import os
import sys
from collections import Counter, defaultdict
from glob import glob


# Clermont phylogroups and the other labels EzClermont emits. "U" is an
# unresolved quadruplex profile, "cryptic" a cryptic Escherichia clade, and
# "EC_control_fail" means the internal E. coli control did not amplify.
KNOWN = ["A", "B1", "B2", "C", "D", "E", "F", "G",
         "U", "cryptic", "U/cryptic", "EC_control_fail",
         "E or cladeI", "Unknown", "cladeI", "cladeII", "cladeIII",
         "cladeIV", "cladeV", "Escherichia albertii", "Escherichia fergusonii"]

# Groups of closely related phylogroups. A cluster spanning only members of
# one group is phylogenetically coherent even though a single-group purity
# statistic scores it poorly: TC04, for instance, is 279 B2 + 141 F + 167 G
# and nothing else, which reads as 47.5% pure but 100% coherent.
#
# These groupings should be cited to the Clermont references before use.
RELATED = [
    ("B2/F/G", {"B2", "F", "G"}),
    ("B1/C", {"B1", "C"}),
    ("A", {"A"}),
    ("D", {"D"}),
    ("E", {"E"}),
    ("cryptic", {"cryptic", "U/cryptic"}),
]


def parse_one(path):
    """Return (isolate_id, phylogroup) from one .clermont.txt file.

    EzClermont writes the experiment name and the phylogroup on one line.
    Tolerant of tab- or space-separated, and of a bare phylogroup with no
    name, in which case the id comes from the filename. Some phylogroup labels
    contain spaces ("E or cladeI"), so the label itself is never split.
    """
    stem = os.path.basename(path)
    for suffix in (".clermont.txt", ".clermont", ".txt"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break

    try:
        with open(path) as fh:
            lines = [ln.strip() for ln in fh if ln.strip()]
    except OSError as e:
        return stem, None, f"unreadable: {e}"

    if not lines:
        return stem, None, "empty"

    line = lines[0]
    if line in KNOWN:
        return stem, line, None
    if "\t" in line:
        parts = [p.strip() for p in line.split("\t") if p.strip()]
    else:
        parts = line.split(None, 1)

    if len(parts) >= 2:
        return parts[0], parts[-1], None
    if len(parts) == 1:
        return stem, parts[0], None
    return stem, None, "unparsed"


def load_clusters(path):
    out = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        clu = 1
        for i, h in enumerate(header):
            if "cluster" in h.lower() and i != 0:
                clu = i
                break
        for ln in fh:
            if not ln.strip():
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) > clu:
                out[p[0].strip()] = p[clu].strip()
    return out


def load_sectors_from_tree_json(path):
    """isolate_id -> sector, from tree_data_5468.json.

    Preferred over the S1 CSV. The assemblies - and therefore the tree, the
    cluster assignments and these phylogroups - are keyed on accessions
    (SRR*, GCA_*), while S1 and onehealth_loaders key CSNIP and STEC on NML
    ids. Joining on the CSV silently drops 543 isolates, all Human, which is
    every CSNIP and STEC genome.

    build_tree_data_5468.py already reconciles all three metadata sources to
    patch sectors onto the tree, so the JSON carries a resolved sector for
    every tip under the same ids used here.
    """
    import json

    code2sec = {"H": "Human", "F": "Food", "A": "Animal", "E": "Environmental"}
    out = {}

    def walk(node):
        if "n" in node:
            name = str(node["n"])
            sec = node.get("s")
            if sec is not None:
                out[name] = code2sec.get(str(sec), str(sec))
        for ch in node.get("c", []):
            walk(ch)

    with open(path) as fh:
        walk(json.load(fh))
    return out


def load_sectors(path):
    """isolate_id -> sector, from the S1 metadata CSV."""
    import csv
    out = {}
    with open(path, newline="") as fh:
        rdr = csv.DictReader(fh)
        cols = rdr.fieldnames or []
        id_col = next((c for c in cols if c.strip().lower() in
                       ("isolate id", "isolate_id", "isolateid")), None)
        sec_col = next((c for c in cols if c.strip().lower() == "sector"), None)
        if not id_col or not sec_col:
            print(f"  WARNING: {path}: no isolate/sector columns in {cols[:6]}",
                  file=sys.stderr)
            return out
        for row in rdr:
            iid = (row.get(id_col) or "").strip()
            if iid:
                out[iid] = (row.get(sec_col) or "").strip()
    return out


def order_groups(groups):
    known = [g for g in KNOWN if g in groups]
    rest = sorted(g for g in groups if g not in KNOWN)
    return known + rest


def write_crosstab(path, rows, row_order, col_order, row_label):
    with open(path, "w") as fh:
        fh.write(row_label + "\t" + "\t".join(col_order) + "\tTotal\n")
        col_tot = Counter()
        for r in row_order:
            counts = rows.get(r, Counter())
            tot = sum(counts.values())
            fh.write(r + "\t" + "\t".join(str(counts.get(c, 0)) for c in col_order)
                     + f"\t{tot}\n")
            for c in col_order:
                col_tot[c] += counts.get(c, 0)
        fh.write("Total\t" + "\t".join(str(col_tot[c]) for c in col_order)
                 + f"\t{sum(col_tot.values())}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clermont-dir", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--metadata", default=None,
                    help="S1 metadata CSV (keys CSNIP/STEC on NML ids; drops 543)")
    ap.add_argument("--tree-json", default=None,
                    help="tree_data_5468.json - preferred sector source, "
                         "keyed on the same ids as the assemblies")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--pattern", default="*.clermont.txt")
    args = ap.parse_args()

    files = sorted(glob(os.path.join(args.clermont_dir, args.pattern)))
    print(f"EzClermont outputs: {len(files)} files in {args.clermont_dir}")
    if not files:
        sys.exit("no files matched; check --clermont-dir and --pattern")

    phylo, problems = {}, []
    for f in files:
        iid, grp, err = parse_one(f)
        if err or not grp:
            problems.append((os.path.basename(f), err or "no phylogroup"))
            continue
        phylo[iid] = grp

    print(f"  parsed            : {len(phylo)}")
    if problems:
        print(f"  unparsed/empty    : {len(problems)}")
        for name, why in problems[:5]:
            print(f"      {name}: {why}")

    counts = Counter(phylo.values())
    unexpected = [g for g in counts if g not in KNOWN]
    print("\nPhylogroup distribution:")
    for g in order_groups(counts):
        print(f"  {g:<24}{counts[g]:>6}  ({100.0*counts[g]/len(phylo):.1f}%)")
    if unexpected:
        print(f"\n  NOTE: values not in the expected Clermont set: {unexpected}")
        print("  Check the output format before using these.")

    with open(args.prefix + "_phylogroups.tsv", "w") as fh:
        fh.write("isolate_id\tphylogroup\n")
        for iid in sorted(phylo):
            fh.write(f"{iid}\t{phylo[iid]}\n")
    print(f"\nWrote {args.prefix}_phylogroups.tsv ({len(phylo)} rows)")

    # --- against the tree-height clusters ---------------------------------
    clusters = load_clusters(args.clusters)
    common = set(phylo) & set(clusters)
    print(f"\nCluster assignments : {len(clusters)}")
    print(f"  typed and clustered: {len(common)}")
    missing = set(clusters) - set(phylo)
    if missing:
        print(f"  clustered but untyped: {len(missing)}  e.g. {sorted(missing)[:3]}")

    if not common:
        sys.exit("\nERROR: no isolate ids in common. Compare an id from each file.")

    by_cluster = defaultdict(Counter)
    for iid in common:
        by_cluster[clusters[iid]][phylo[iid]] += 1

    groups = order_groups({g for c in by_cluster.values() for g in c})
    clus_order = sorted(by_cluster, key=lambda c: (-sum(by_cluster[c].values()), c))

    write_crosstab(args.prefix + "_tc_crosstab.tsv", by_cluster,
                   clus_order, groups, "cluster")
    print(f"Wrote {args.prefix}_tc_crosstab.tsv")

    def best_related(cnt):
        """Largest related-phylogroup group represented in this cluster."""
        best, best_n = None, 0
        for name, members in RELATED:
            n = sum(v for g, v in cnt.items() if g in members)
            if n > best_n:
                best, best_n = name, n
        return best, best_n

    with open(args.prefix + "_tc_purity.tsv", "w") as fh:
        fh.write("cluster\tn\tdominant_phylogroup\tn_dominant\tpurity_pct"
                 "\trelated_group\tn_related\tcoherence_pct\tn_phylogroups\n")
        print(f"\n  {'cluster':<9}{'n':>7}  {'dominant':<10}{'purity':>8}   "
              f"{'group':<9}{'coherence':>10}{'groups':>8}")
        for c in clus_order:
            cnt = by_cluster[c]
            tot = sum(cnt.values())
            dom, ndom = cnt.most_common(1)[0]
            pur = 100.0 * ndom / tot
            rel, nrel = best_related(cnt)
            coh = 100.0 * nrel / tot if rel else 0.0
            fh.write(f"{c}\t{tot}\t{dom}\t{ndom}\t{pur:.1f}"
                     f"\t{rel or ''}\t{nrel}\t{coh:.1f}\t{len(cnt)}\n")
            print(f"  {c:<9}{tot:>7}  {dom:<10}{pur:>7.1f}%   "
                  f"{(rel or '-'):<9}{coh:>9.1f}%{len(cnt):>8}")
    print(f"\nWrote {args.prefix}_tc_purity.tsv")

    weighted = sum(max(by_cluster[c].values()) for c in by_cluster)
    coherent = sum(best_related(by_cluster[c])[1] for c in by_cluster)
    print(f"\nOverall purity   : {100.0*weighted/len(common):.1f}% "
          f"(dominant single phylogroup)")
    print(f"Overall coherence: {100.0*coherent/len(common):.1f}% "
          f"(dominant group of related phylogroups)")

    # --- against sector ----------------------------------------------------
    sectors = None
    if args.tree_json:
        sectors = load_sectors_from_tree_json(args.tree_json)
        print(f"\nSectors from {os.path.basename(args.tree_json)}: {len(sectors)} tips")
    elif args.metadata:
        sectors = load_sectors(args.metadata)
        print(f"\nSectors from {os.path.basename(args.metadata)}: {len(sectors)} rows")

    if sectors is not None:
        both = set(phylo) & set(sectors)
        if len(both) < len(phylo):
            print(f"  WARNING: {len(phylo) - len(both)} typed isolates have no "
                  f"sector; the sector table covers {len(both)} of {len(phylo)}")
        if both:
            by_sector = defaultdict(Counter)
            for iid in both:
                by_sector[sectors[iid]][phylo[iid]] += 1
            sec_order = sorted(by_sector, key=lambda s: -sum(by_sector[s].values()))
            write_crosstab(args.prefix + "_sector_crosstab.tsv", by_sector,
                           sec_order, groups, "sector")
            print(f"Wrote {args.prefix}_sector_crosstab.tsv ({len(both)} isolates)")
        else:
            print("  no isolate ids shared with the metadata; sector crosstab skipped")

    return 0


if __name__ == "__main__":
    sys.exit(main())
