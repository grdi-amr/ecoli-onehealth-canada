#!/bin/bash
# Step 5 - neighbour-joining tree from the distance matrix.
#
# The input is a matrix of pairwise distances over unitig presence/absence,
# not a multiple sequence alignment. No nucleotide substitution model applies
# to presence/absence data, so maximum-likelihood inference is not available
# for this tree; see README.md.
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && while [ ! -d config ] && [ "$PWD" != / ]; do cd ..; done; pwd)"
source "$REPO_ROOT/config/config.sh"

echo "$(date '+%H:%M:%S') Step 5: build NJ tree"

"$QUICKTREE" -in m -out t "$DIST_PHYLIP" > "$TREE_NWK"

echo "$(date '+%H:%M:%S') Step 5 done -> $TREE_NWK"
