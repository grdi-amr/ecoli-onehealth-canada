#!/bin/bash
# End-to-end run: assembly list -> rooted tree -> clusters -> Figure 1.
# Each step is also runnable on its own; see README.md.
set -euo pipefail
cd "$(dirname "$0")"
source config/config.sh

echo "=== $(date '+%F %H:%M:%S') start (cohort $COHORT) ==="

./01_graph/build_graph.sh
./01_graph/extract_unitigs.sh
./02_query/query_unitigs.sh
./03_distances/run_distances.sh
./04_tree/build_nj.sh

echo "$(date '+%H:%M:%S') Step 6: midpoint root"
"$PYTHON" 04_tree/root_and_relabel.py --in "$TREE_NWK" --out "$TREE_ROOTED"

echo "$(date '+%H:%M:%S') Step 7: tree-height clusters"
"$PYTHON" 05_clusters/build_tree_height_clusters.py

echo "$(date '+%H:%M:%S') Step 8: Figure 1"
"$PYTHON" 06_figures/build_tree_height_tree.py

echo "$(date '+%H:%M:%S') validation"
"$PYTHON" validation/check_tree_cluster_fit.py \
    --tree "$TREE_ROOTED" --clusters cluster_assignments.tsv
"$PYTHON" validation/check_height_cut.py \
    --tree "$TREE_ROOTED" --clusters cluster_assignments.tsv --threshold 0.0616

echo "=== $(date '+%F %H:%M:%S') all done ==="
