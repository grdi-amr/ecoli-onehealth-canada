#!/usr/bin/env python3
"""
Partition the Bifrost NJ phylogenetic tree into ~20 contiguous groups
by finding the branch-length threshold (distance from midpoint root)
that yields approximately TARGET_K monophyletic clades.

For a bifurcating tree, cluster_count(T) = 1 + (# internal nodes with depth < T),
so the threshold for exactly k clusters is between internal_depths[k-2] and
internal_depths[k-1].

Outputs in tree_height_clusters/:
  cluster_assignments.tsv    isolate_id, tree_cluster_id
  cluster_stats.tsv          per-cluster stats + contiguity
  cluster_threshold.txt      the branch-length cut, for check_height_cut.py
  itol_colorstrip.txt        iTOL DATASET_COLORSTRIP annotation
  threshold_scan.pdf/png     cluster count vs threshold
  comparison_ward.tsv        ARI + size comparison vs Ward at the same k
  comparison_figure.pdf/png  side-by-side size + ARI figure
"""
import os, sys, bisect
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from Bio import Phylo
from sklearn.metrics import adjusted_rand_score
import pathlib

sys.setrecursionlimit(50000)

BASE     = pathlib.Path(os.environ.get("ECOLI_BASE", os.path.expanduser("~/ecoli_analysis")))
WORK_DIR = pathlib.Path(os.environ.get("ECOLI_WORK_DIR", BASE / "bifrost_snp_5468"))
TREE     = WORK_DIR / "unitig_tree_5468_rooted.nwk"
HUM      = BASE / "human_cipars/human_csnip_metadata.csv"
OUT      = BASE / "tree_height_clusters"
OUT.mkdir(exist_ok=True)

TARGET_K = int(os.environ.get("TARGET_K", 20))
WARD     = BASE / f"one_health_amr/cluster_ward_k{TARGET_K}.tsv"

CLU_PALETTE = [
    "#4e79a7","#f28e2b","#e15759","#76b7b2","#59a14f",
    "#edc948","#b07aa1","#ff9da7","#9c755f","#bab0ac",
    "#1f77b4","#aec7e8","#ffbb78","#2ca02c","#98df8a",
    "#d62728","#ff9896","#9467bd","#c5b0d5","#8c564b",
]

# ── 1. Load tree, strip paths, midpoint-root ──────────────────────────────────
print("Loading tree...", flush=True)
tree = Phylo.read(str(TREE), "newick")

for tip in tree.get_terminals():
    tip.name = os.path.basename(tip.name).replace(".fa", "")

n_tips = tree.count_terminals()
print(f"  {n_tips} tips  (pre-rooted at midpoint by build_tree_data_5468.py)")

# ── 2. Iterative depth computation ───────────────────────────────────────────
print("Computing node depths...", flush=True)
parent_map = {}   # id(node) -> parent node or None
depth_map  = {}   # id(node) -> float distance from root

stack = [(tree.root, None, 0.0)]
while stack:
    node, parent, d = stack.pop()
    parent_map[id(node)] = parent
    depth_map[id(node)]  = d
    for child in node.clades:
        stack.append((child, node, d + (child.branch_length or 0.0)))

all_nodes = list(tree.find_clades())
n_internal = sum(1 for n in all_nodes if not n.is_terminal())
print(f"  {n_internal} internal nodes, max depth = {max(depth_map.values()):.6f}")

# Sort internal node depths for fast threshold lookup
internal_depths = sorted(depth_map[id(n)] for n in all_nodes if not n.is_terminal())

# ── 3. Threshold scan figure ─────────────────────────────────────────────────
# For bifurcating tree: cluster_count(T) = 1 + bisect_left(internal_depths, T)
print("Scanning thresholds...", flush=True)
max_d  = internal_depths[-1]
T_vals = np.linspace(0, max_d * 1.01, 2000)
counts = [1 + bisect.bisect_left(internal_depths, t) if t > 0 else 1 for t in T_vals]
for _t in (0.050, 0.055, 0.0616, 0.065, 0.070, 0.080, 0.090, 0.100):
    print(f"  threshold {_t:.4f} -> {1 + bisect.bisect_left(internal_depths, _t)} clusters")
counts = np.array(counts)

# Find exact threshold for TARGET_K
# cluster_count = k when T in (internal_depths[k-2], internal_depths[k-1])
# (0-indexed: between [k-2] and [k-1])
if len(internal_depths) < TARGET_K:
    raise ValueError(f"Fewer than {TARGET_K} internal nodes in tree")

T_lo    = internal_depths[TARGET_K - 2]
T_hi    = internal_depths[TARGET_K - 1]
T_final = (T_lo + T_hi) / 2.0
actual_k = 1 + bisect.bisect_left(internal_depths, T_final)
print(f"  Target k={TARGET_K} → threshold {T_final:.6f}  (actual k={actual_k})")

# Threshold scan figure
fig, ax = plt.subplots(figsize=(10, 4))
ax.plot(T_vals, counts, color="#333333", lw=1.2)
ax.axvline(T_final, color="#D55E00", lw=1.5, linestyle="--",
           label=f"Selected threshold ({T_final:.5f})\nk = {actual_k} clusters")
ax.axhline(TARGET_K, color="#0072B2", lw=1.0, linestyle=":", alpha=0.7,
           label=f"Target k = {TARGET_K}")
ax.set_xlabel("Branch-length threshold (distance from midpoint root)", fontsize=10)
ax.set_ylabel("Number of clusters", fontsize=10)
ax.set_title("Cluster count vs. branch-length threshold (Bifrost NJ tree)", fontsize=11)
ax.set_ylim(0, min(200, counts.max() * 1.05))
ax.legend(loc="upper left", fontsize=9)
# Inset zoom around the selected threshold
axins = ax.inset_axes([0.55, 0.25, 0.4, 0.5])
zoom_mask = (T_vals >= T_lo * 0.5) & (T_vals <= T_hi * 2)
axins.plot(T_vals[zoom_mask], counts[zoom_mask], color="#333333", lw=1.2)
axins.axvline(T_final, color="#D55E00", lw=1.5, linestyle="--")
axins.axhline(TARGET_K, color="#0072B2", lw=1.0, linestyle=":", alpha=0.7)
axins.set_title(f"Zoom around k={TARGET_K}", fontsize=7)
axins.tick_params(labelsize=6)
plt.tight_layout()
fig.savefig(OUT / "threshold_scan.pdf", dpi=150)
fig.savefig(OUT / "threshold_scan.png", dpi=150)
PUB = BASE / "pyseer" / "publication_figures"
PUB.mkdir(parents=True, exist_ok=True)
fig.savefig(PUB / "Supplementary_Fig_S1_threshold_scan.pdf", dpi=150)
fig.savefig(PUB / "Supplementary_Fig_S1_threshold_scan.png", dpi=150)
plt.close()
print(f"  Saved: threshold_scan.pdf/png")

# ── 4. Assign tips to clusters ────────────────────────────────────────────────
print("Assigning tips to clusters...", flush=True)

# Find cluster roots: depth >= T AND parent_depth < T (or root)
cluster_roots = []
for node in all_nodes:
    nd  = depth_map[id(node)]
    par = parent_map[id(node)]
    if nd >= T_final and (par is None or depth_map[id(par)] < T_final):
        cluster_roots.append(node)

print(f"  {len(cluster_roots)} cluster roots found")

# Sort by subtree size (descending) → TC01 = largest
cluster_roots.sort(key=lambda n: len(list(n.get_terminals())), reverse=True)

iso_to_cluster = {}
cluster_id_map = {}  # id(root) -> cluster label
for rank, root in enumerate(cluster_roots, 1):
    cid = f"TC{rank:02d}"
    cluster_id_map[id(root)] = cid
    for tip in root.get_terminals():
        iso_to_cluster[tip.name] = cid

n_assigned = len(iso_to_cluster)
print(f"  {n_assigned} tips assigned")

# ── 5. Cluster stats + contiguity ────────────────────────────────────────────
# Leaf order from DFS traversal (same as circular tree rendering)
leaf_order    = [t.name for t in tree.get_terminals()]
leaf_clusters = [iso_to_cluster.get(l, "__none__") for l in leaf_order]

def contiguous_runs(sequence, target):
    runs, cur = [], 0
    for v in sequence:
        if v == target:
            cur += 1
        elif cur:
            runs.append(cur); cur = 0
    if cur: runs.append(cur)
    return runs

rows = []
for rank, root in enumerate(cluster_roots, 1):
    cid   = f"TC{rank:02d}"
    tips  = [t.name for t in root.get_terminals()]
    n     = len(tips)
    runs  = contiguous_runs(leaf_clusters, cid)
    rows.append({
        'cluster_id':       cid,
        'n_isolates':       n,
        'n_runs':           len(runs),
        'largest_run':      max(runs) if runs else 0,
        'largest_run_pct':  round(max(runs) / n * 100, 1) if runs else 0,
        'root_depth':       depth_map[id(root)],
    })

stats_df = pd.DataFrame(rows)
stats_df.to_csv(OUT / "cluster_stats.tsv", sep='\t', index=False)
print(f"\nCluster stats:")
print(stats_df[['cluster_id','n_isolates','n_runs','largest_run_pct']].to_string(index=False))

print(f"\nContiguity summary:")
print(f"  Clusters with 1 run (perfectly contiguous): {(stats_df['n_runs']==1).sum()}/{actual_k}")
print(f"  Clusters with ≥80% in 1 run:               {(stats_df['largest_run_pct']>=80).sum()}/{actual_k}")
print(f"  Mean largest-run %:                        {stats_df['largest_run_pct'].mean():.1f}%")

# ── 6. Save cluster assignments ───────────────────────────────────────────────
asgn_df = pd.DataFrame({'isolate_id': list(iso_to_cluster.keys()),
                         'tree_cluster_id': list(iso_to_cluster.values())})
asgn_df.sort_values('isolate_id').to_csv(OUT / "cluster_assignments.tsv", sep='\t', index=False)
print(f"\nSaved: cluster_assignments.tsv ({len(asgn_df)} rows)")
(OUT / "cluster_threshold.txt").write_text(f"{T_final:.8f}\n")

# ── 7. iTOL color-strip dataset ───────────────────────────────────────────────
cid_list = [f"TC{i:02d}" for i in range(1, actual_k + 1)]
color_map = {cid: CLU_PALETTE[i % len(CLU_PALETTE)] for i, cid in enumerate(cid_list)}

itol_lines = [
    "DATASET_COLORSTRIP",
    "SEPARATOR TAB",
    f"DATASET_LABEL\tTree-height clusters (k={actual_k})",
    "COLOR\t#777777",
    f"LEGEND_TITLE\tTree clusters",
    "LEGEND_SHAPES\t" + "\t".join(["1"] * actual_k),
    "LEGEND_COLORS\t" + "\t".join(color_map[c] for c in cid_list),
    "LEGEND_LABELS\t" + "\t".join(cid_list),
    "",
    "DATA",
]
for iso, cid in sorted(iso_to_cluster.items()):
    itol_lines.append(f"{iso}\t{color_map[cid]}\t{cid}")

(OUT / "itol_colorstrip.txt").write_text("\n".join(itol_lines) + "\n")
print(f"Saved: itol_colorstrip.txt")

# ── 8. Comparison with Ward at the same k ─────────────────────────────────────────────
print(f"\nComparing with Ward k={TARGET_K} clusters...", flush=True)
ward_df = pd.read_csv(WARD, sep='\t')
hum_df  = pd.read_csv(HUM, dtype=str)
srr_to_nml = dict(zip(hum_df['srr_run'], hum_df['nmlpid']))
# Ward uses raw IDs; tree uses raw IDs (same)
ward_map = dict(zip(ward_df['isolate_id'], ward_df['cluster_id']))

# Intersection
common = set(iso_to_cluster) & set(ward_map)
print(f"  Common isolates: {len(common)}")
if not common:
    # adjusted_rand_score([], []) is 1.0, i.e. "identical partitions"
    sys.exit(f"ERROR: no isolate ids shared between the tree and {WARD}.\n"
             f"  tree id: {next(iter(iso_to_cluster), None)!r}   "
             f"Ward id: {next(iter(ward_map), None)!r}")
if len(common) < len(iso_to_cluster):
    print(f"  WARNING: {len(iso_to_cluster) - len(common)} tree isolates are not in "
          f"the Ward table; the ARI covers only the {len(common)} shared")

tc_labels   = [iso_to_cluster[i] for i in sorted(common)]
ward_labels = [ward_map[i]        for i in sorted(common)]

ari = adjusted_rand_score(ward_labels, tc_labels)
print(f"  Adjusted Rand Index (Ward vs Tree-height): {ari:.4f}")

# Size distribution comparison
ward_sizes = ward_df['cluster_id'].value_counts().sort_index()
tc_sizes   = pd.Series(iso_to_cluster).value_counts().sort_index()

comp_rows = []
for cid in sorted(set(ward_sizes.index) | set(tc_sizes.index)):
    comp_rows.append({
        'cluster': cid,
        f'ward_k{TARGET_K}_size': ward_sizes.get(cid, 0),
        'tree_height_size': tc_sizes.get(cid, 0),
    })
comp_df = pd.DataFrame(comp_rows)
comp_df.to_csv(OUT / "comparison_ward.tsv", sep='\t', index=False)

# Comparison figure
fig, axes = plt.subplots(1, 2, figsize=(14, 5))

# Left: side-by-side cluster sizes
ax = axes[0]
n_bars = max(TARGET_K, actual_k)
wards = [ward_sizes.get(f"C{i:02d}", 0) for i in range(1, n_bars + 1)]
trees = [tc_sizes.get(f"TC{i:02d}", 0) for i in range(1, n_bars + 1)]
x = np.arange(n_bars)
ax.bar(x - 0.2, wards, 0.4, color="#0072B2", alpha=0.8, label=f"Ward k={TARGET_K}")
ax.bar(x + 0.2, trees, 0.4, color="#E69F00", alpha=0.8, label=f"Tree-height k={actual_k}")
ax.set_xticks(x)
ax.set_xticklabels([f"C{i:02d}" if i%4==1 else "" for i in range(1, n_bars + 1)], fontsize=8)
ax.set_xlabel("Cluster rank (by size)", fontsize=10)
ax.set_ylabel("Number of isolates", fontsize=10)
ax.set_title(f"Cluster size: Ward k={TARGET_K} vs Tree-height k={actual_k}", fontsize=11)
ax.legend(fontsize=9)

# Right: ARI text + description
ax2 = axes[1]
ax2.axis('off')
summary_text = (
    f"Adjusted Rand Index\n"
    f"Ward k={TARGET_K} vs Tree-height k={actual_k}\n\n"
    f"ARI = {ari:.4f}\n\n"
    f"ARI interpretation:\n"
    f"  1.0 = identical partitions\n"
    f"  0.0 = random (chance agreement)\n"
    f" <0.0 = less than chance\n\n"
    f"Common isolates compared: {len(common):,}\n\n"
    f"Tree-height clusters:\n"
    f"  n clusters = {actual_k}\n"
    f"  Threshold  = {T_final:.5f}\n"
    f"  Perfectly contiguous: {(stats_df['n_runs']==1).sum()}/{actual_k}\n"
    f"  Mean largest-run %:   {stats_df['largest_run_pct'].mean():.1f}%"
)
ax2.text(0.05, 0.95, summary_text, transform=ax2.transAxes,
         fontsize=10, verticalalignment='top', fontfamily='monospace',
         bbox=dict(boxstyle='round', facecolor='#f5f5f5', alpha=0.8))

plt.tight_layout()
fig.savefig(OUT / "comparison_figure.pdf", dpi=150)
fig.savefig(OUT / "comparison_figure.png", dpi=150)
plt.close()
print(f"Saved: comparison_figure.pdf/png")
print(f"\nAll outputs in: {OUT}")
