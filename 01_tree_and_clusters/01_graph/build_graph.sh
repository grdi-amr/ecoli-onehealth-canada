#!/bin/bash
# Step 1 - build the coloured compacted de Bruijn graph.
#
# -c keeps per-sample colours, which is what makes the later presence/absence
# query possible. Without it the graph is unicoloured and the whole pipeline
# downstream is impossible.
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && while [ ! -d config ] && [ "$PWD" != / ]; do cd ..; done; pwd)"
source "$REPO_ROOT/config/config.sh"

mkdir -p "$WORK_DIR"
echo "$(date '+%H:%M:%S') Step 1: build coloured graph (k=$KMER)"

"$BIFROST" build \
    -s "$ASSEMBLY_LIST" \
    -o "$GRAPH_PREFIX" \
    -k "$KMER" -t "$THREADS" -c -v

echo "$(date '+%H:%M:%S') Step 1 done -> ${GRAPH_PREFIX}.gfa.gz"
