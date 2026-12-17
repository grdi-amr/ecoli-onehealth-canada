# Clustering

- `build_ward_clusters.py` — Ward linkage on the same distance matrix, for the
  adjusted Rand index comparison reported in the Methods (ARI = 0.5117). Run
  this first; the next script reads its output.
- `build_tree_height_clusters.py` — cuts the rooted tree at the branch-length
  threshold giving `TARGET_K` clusters; writes `cluster_assignments.tsv`,
  `cluster_stats.tsv`, `cluster_threshold.txt` and the threshold scan.

Both take their paths and `TARGET_K` from `config/config.sh` when it has been
sourced.
