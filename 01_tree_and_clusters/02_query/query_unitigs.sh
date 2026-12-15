#!/bin/bash
# Step 3 - query every unitig back against the coloured graph.
#
# Produces the presence/absence table: unitigs as rows, isolates as columns,
# 0/1. -e 1.0 requires an exact k-mer match, so a 1 means the unitig is present
# in that isolate's assembly, not merely similar to something in it.
#
# WARNING: the output is very large. For 5,468 isolates x 5.3M unitigs it is
# ~55 GB uncompressed. Check free space before running.
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && while [ ! -d config ] && [ "$PWD" != / ]; do cd ..; done; pwd)"
source "$REPO_ROOT/config/config.sh"

echo "$(date '+%H:%M:%S') Step 3: query unitigs against coloured graph"

"$BIFROST" query \
    -g "${GRAPH_PREFIX}.gfa.gz" \
    -C "${GRAPH_PREFIX}.bfg_colors" \
    -I "${GRAPH_PREFIX}.bfi" \
    -q "$UNITIGS_FA" \
    -o "$QUERY_PREFIX" \
    -e "$QUERY_IDENTITY" -t "$THREADS" --verbose

echo "$(date '+%H:%M:%S') Step 3 done -> $QUERY_TSV"
