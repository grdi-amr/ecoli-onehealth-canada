#!/bin/bash
# ---------------------------------------------------------------------------
# Central configuration. Every path and parameter used by the pipeline lives
# here; no script below should contain an absolute path of its own.
#
#   source config/config.sh
# ---------------------------------------------------------------------------

# --- cohort ----------------------------------------------------------------
COHORT=5468                      # number of isolates; used in output filenames

# --- directories -----------------------------------------------------------
# BASE is the ANALYSIS DATA root: the directory holding bifrost_snp_*,
# contigs_qc_filtered/, tree_height_clusters/ and the metadata. It is NOT
# this repository. Set ECOLI_BASE to your own data root before sourcing.
BASE="${ECOLI_BASE:-$HOME/ecoli_analysis}"

ASSEMBLY_DIR="${ECOLI_ASSEMBLY_DIR:-$BASE/contigs_qc_filtered}"
WORK_DIR="${ECOLI_WORK_DIR:-$BASE/bifrost_snp_${COHORT}}"

# --- tool binaries ---------------------------------------------------------
# Set these to the binaries in your own environments (see environment/).
BIFROST="${BIFROST:-bifrost}"
QUICKTREE="${QUICKTREE:-quicktree}"
PYTHON="${PYTHON:-python3}"

# --- graph construction (01_graph) -----------------------------------------
KMER=31                          # Bifrost -k
THREADS=16                       # Bifrost -t

# --- unitig query (02_query) -----------------------------------------------
QUERY_IDENTITY=1.0               # Bifrost query -e ; 1.0 = exact k-mer match

# --- distance calculation (03_distances) -----------------------------------
FREQ_LOW=0.05                    # keep unitigs present in >= 5% of isolates
FREQ_HIGH=0.95                   # ... and <= 95%
CHUNK=50000                      # unitig rows held in memory at once

# --- clustering (05_clusters) ----------------------------------------------
TARGET_K=20                      # number of tree-height clusters
# The threshold is derived from TARGET_K, not set by hand. For this cohort it
# resolves to 0.0616, which lies between internal_depths[18] = 0.061090 and
# internal_depths[19] = 0.062070.

# --- derived filenames -----------------------------------------------------
ASSEMBLY_LIST="$WORK_DIR/assembly_list_${COHORT}.txt"
ID_MAP="$WORK_DIR/assembly_id_map_${COHORT}.tsv"
GRAPH_PREFIX="$WORK_DIR/all_${COHORT}_graph"
UNITIGS_FA="$WORK_DIR/unitigs_${COHORT}.fa"
QUERY_PREFIX="$WORK_DIR/unitig_query_${COHORT}"
QUERY_TSV="${QUERY_PREFIX}.tsv"
DIST_PHYLIP="$WORK_DIR/unitig_distances_${COHORT}.phylip"
TREE_NWK="$WORK_DIR/unitig_tree_${COHORT}.nwk"
TREE_ROOTED="$WORK_DIR/unitig_tree_${COHORT}_rooted.nwk"

export COHORT BASE ASSEMBLY_DIR WORK_DIR BIFROST QUICKTREE PYTHON \
       KMER THREADS QUERY_IDENTITY FREQ_LOW FREQ_HIGH CHUNK TARGET_K \
       ASSEMBLY_LIST ID_MAP GRAPH_PREFIX UNITIGS_FA QUERY_PREFIX QUERY_TSV \
       DIST_PHYLIP TREE_NWK TREE_ROOTED
# read by the Python scripts
export ECOLI_BASE="$BASE" ECOLI_WORK_DIR="$WORK_DIR"
