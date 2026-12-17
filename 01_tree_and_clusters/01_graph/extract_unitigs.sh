#!/bin/bash
# Step 2 - extract unitig sequences from the GFA as FASTA.
#
# GFA 'S' records hold the segment name in field 2 and the sequence in field 3.
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && while [ ! -d config ] && [ "$PWD" != / ]; do cd ..; done; pwd)"
source "$REPO_ROOT/config/config.sh"

echo "$(date '+%H:%M:%S') Step 2: extract unitigs from GFA"

zcat "${GRAPH_PREFIX}.gfa.gz" \
  | awk '/^S/ {print ">"$2"\n"$3}' > "$UNITIGS_FA"

echo "$(grep -c '^>' "$UNITIGS_FA") unitigs extracted -> $UNITIGS_FA"
