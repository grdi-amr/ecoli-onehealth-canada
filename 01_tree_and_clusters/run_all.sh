#!/bin/bash
# End-to-end run: assembly list -> rooted tree -> clusters -> Figure 1.
# Each step is also runnable on its own; see README.md.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ../config/config.sh

CLUSTER_DIR="$BASE/tree_height_clusters"
CLUSTERS_TSV="$CLUSTER_DIR/cluster_assignments.tsv"
WARD_TSV="$BASE/one_health_amr/cluster_ward_k${TARGET_K}.tsv"
PHYLO_DIR="$BASE/phylogroups"
PHYLO_TSV="$PHYLO_DIR/phylo_phylogroups.tsv"
EZCLERMONT="${EZCLERMONT:-ezclermont}"

# Fail now rather than at step 9, several hours in.
if [[ ! -s "$PHYLO_TSV" ]] && ! command -v "$EZCLERMONT" >/dev/null 2>&1; then
    echo "ERROR: Figure 1 needs phylogroups, but $PHYLO_TSV does not exist" >&2
    echo "       and ezclermont is not on PATH (set EZCLERMONT to its full path)." >&2
    exit 1
fi

mkdir -p "$CLUSTER_DIR" "$(dirname "$WARD_TSV")" "$PHYLO_DIR"

echo "=== $(date '+%F %H:%M:%S') start (cohort $COHORT) ==="

./01_graph/build_graph.sh
./01_graph/extract_unitigs.sh
./02_query/query_unitigs.sh
./03_distances/run_distances.sh
./04_tree/build_nj.sh

echo "$(date '+%H:%M:%S') Step 6: relabel, midpoint root, build figure JSON"
"$PYTHON" 04_tree/build_tree_data_5468.py

echo "$(date '+%H:%M:%S') Step 7: Ward clusters (comparison partition)"
"$PYTHON" 05_clusters/build_ward_clusters.py --phylip "$DIST_PHYLIP" --out "$WARD_TSV" -k "$TARGET_K"

echo "$(date '+%H:%M:%S') Step 8: tree-height clusters"
"$PYTHON" 05_clusters/build_tree_height_clusters.py

if [[ -s "$PHYLO_TSV" ]]; then
    echo "$(date '+%H:%M:%S') Step 9: phylogroups - reusing $PHYLO_TSV"
else
    # One task covering the whole cohort, run serially. On a cluster it is much
    # faster to submit run_ezclermont.sh as an array first; genomes already
    # typed are skipped here.
    echo "$(date '+%H:%M:%S') Step 9: Clermont phylogroups"
    SLURM_ARRAY_TASK_ID=0 EZC_CHUNK="$COHORT" EZC_BASE="$BASE" \
        EZC_LIST="$ASSEMBLY_LIST" EZC_OUTDIR="$PHYLO_DIR/clermont_out" \
        EZCLERMONT="$EZCLERMONT" \
        ./07_phylogroups/run_ezclermont.sh
    "$PYTHON" 07_phylogroups/collect_phylogroups.py \
        --clermont-dir "$PHYLO_DIR/clermont_out" \
        --clusters "$CLUSTERS_TSV" \
        --tree-json "$CLUSTER_DIR/tree_data_5468.json" \
        --prefix "$PHYLO_DIR/phylo"
fi

echo "$(date '+%H:%M:%S') Step 10: Figure 1"
"$PYTHON" 06_figures/build_tree_height_tree.py

echo "$(date '+%H:%M:%S') validation"
"$PYTHON" validation/check_tree_cluster_fit.py \
    --tree "$TREE_ROOTED" --clusters "$CLUSTERS_TSV"
"$PYTHON" validation/check_height_cut.py \
    --tree "$TREE_ROOTED" --clusters "$CLUSTERS_TSV" \
    --threshold "$(cat "$CLUSTER_DIR/cluster_threshold.txt")"

echo "=== $(date '+%F %H:%M:%S') all done ==="
