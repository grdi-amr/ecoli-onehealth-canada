# Clustering

Copy in from the analysis directory:

- `build_tree_height_clusters.py` — cuts the rooted tree at the branch-length
  threshold giving TARGET_K clusters; writes `cluster_assignments.tsv`,
  `cluster_stats.tsv` and the threshold scan.
- `build_ward_clusters.py` — Ward linkage on the same distance matrix, for the
  adjusted Rand index comparison reported in the Methods (ARI = 0.5117).

Before committing, replace the hard-coded BASE path with a read from
`config/config.sh` or an argument.
