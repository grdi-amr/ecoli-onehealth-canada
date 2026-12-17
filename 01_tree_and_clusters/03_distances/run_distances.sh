#!/bin/bash
# Step 4 - pairwise Hamming distances from the presence/absence table.
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && while [ ! -d config ] && [ "$PWD" != / ]; do cd ..; done; pwd)"
source "$REPO_ROOT/config/config.sh"

echo "$(date '+%H:%M:%S') Step 4: pairwise Hamming distances"

"$PYTHON" "$(dirname "$0")/pairwise_hamming.py" \
    --pa-table "$QUERY_TSV" \
    --id-map   "$ID_MAP" \
    --out      "$DIST_PHYLIP" \
    --low "$FREQ_LOW" --high "$FREQ_HIGH" --chunk "$CHUNK"

echo "$(date '+%H:%M:%S') Step 4 done -> $DIST_PHYLIP"
