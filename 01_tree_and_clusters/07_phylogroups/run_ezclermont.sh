#!/bin/bash
# ---------------------------------------------------------------------------
# In-silico Clermont phylotyping of the full cohort with EzClermont.
#
# Generalised from PRJNA1303168/clermont.sh, which ran over one BioProject's
# mikrokondo assemblies. Three differences:
#
#   1. Input is assembly_list_5468.txt (one assembly path per line), the same
#      file Bifrost is given, so the cohort is defined in one place.
#   2. Handles plain and gzipped FASTA; the cohort assemblies are uncompressed
#      .fa while the mikrokondo ones are .fasta.gz.
#   3. Chunked: each array task processes CHUNK isolates, so 5,468 genomes fit
#      in ~55 tasks rather than exceeding MaxArraySize.
#
# Isolate ids are the assembly filename stem, matching the convention used by
# the rest of the pipeline (and by cluster_assignments.tsv).
#
# Submit:
#   mkdir -p logs
#   sbatch -p <partition> -A <account> run_ezclermont.sh
# with ECOLI_BASE exported, or config/config.sh sourced, in the submitting shell.
# Re-submit after a partial run: already-written outputs are skipped.
# ---------------------------------------------------------------------------
#SBATCH --array=0-54
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=4:00:00
#SBATCH --job-name=ezclermont_5468
#SBATCH --error=logs/ezclermont_%a.err
#SBATCH --output=logs/ezclermont_%a.out

set -uo pipefail

# --- configuration ---------------------------------------------------------
# Every variable below is namespaced EZC_*. config/config.sh exports generic
# names (ASSEMBLY_LIST, CHUNK, OUTDIR, BASE ...) and a sourced value would
# otherwise silently override these: that is exactly how an earlier run ended
# up reading the repository directory instead of the data directory.
EZC_BASE="${EZC_BASE:-${ECOLI_BASE:-$HOME/ecoli_analysis}}"
EZC_LIST="${EZC_LIST:-${ECOLI_WORK_DIR:-$EZC_BASE/bifrost_snp_5468}/assembly_list_5468.txt}"
EZC_OUTDIR="${EZC_OUTDIR:-$EZC_BASE/phylogroups/clermont_out}"
EZC_LOGDIR="${EZC_LOGDIR:-$EZC_BASE/phylogroups/logs}"
EZC_CHUNK="${EZC_CHUNK:-100}"      # isolates per array task
EZC_MIN_CONTIG="${EZC_MIN_CONTIG:-500}"
EZCLERMONT="${EZCLERMONT:-ezclermont}"

OUTDIR="$EZC_OUTDIR"
LOGDIR="$EZC_LOGDIR"
CHUNK="$EZC_CHUNK"
MIN_CONTIG="$EZC_MIN_CONTIG"

mkdir -p "$OUTDIR" "$LOGDIR"

echo "assembly list : $EZC_LIST"
echo "output dir    : $OUTDIR"
echo "chunk size    : $CHUNK"

if [[ ! -r "$EZC_LIST" ]]; then
    echo "ERROR: cannot read assembly list: $EZC_LIST" >&2
    exit 1
fi
if ! command -v "$EZCLERMONT" >/dev/null 2>&1; then
    echo "ERROR: ezclermont not on PATH (set EZCLERMONT to its full path)" >&2
    exit 1
fi

# --- work out this task's slice -------------------------------------------
TOTAL=$(wc -l < "$EZC_LIST")
START=$(( SLURM_ARRAY_TASK_ID * CHUNK + 1 ))
END=$(( START + CHUNK - 1 ))
if (( START > TOTAL )); then
    echo "Task $SLURM_ARRAY_TASK_ID: nothing to do (start $START > $TOTAL)"
    exit 0
fi
(( END > TOTAL )) && END=$TOTAL

echo "[$(date '+%Y-%m-%d %H:%M:%S')] Task $SLURM_ARRAY_TASK_ID: lines $START-$END of $TOTAL"

n_done=0; n_skip=0; n_fail=0

while IFS= read -r FASTA; do
    [[ -z "$FASTA" ]] && continue

    # isolate id = filename stem, matching assembly_id_map / cluster_assignments
    ID=$(basename "$FASTA")
    ID="${ID%.gz}"
    ID="${ID%.fasta}"; ID="${ID%.fa}"; ID="${ID%.fna}"
    # mikrokondo assemblies are named <id>.final.filtered.assembly.fasta.gz
    ID="${ID%.final.filtered.assembly}"

    OUT="$OUTDIR/${ID}.clermont.txt"

    if [[ -s "$OUT" ]]; then
        n_skip=$((n_skip + 1))
        continue
    fi

    if [[ ! -f "$FASTA" ]]; then
        echo "ERROR: assembly not found: $FASTA"
        n_fail=$((n_fail + 1))
        continue
    fi

    # gzipped or plain
    if [[ "$FASTA" == *.gz ]]; then
        READER=(zcat "$FASTA")
    else
        READER=(cat "$FASTA")
    fi

    if "${READER[@]}" | "$EZCLERMONT" - -e "$ID" -m "$MIN_CONTIG" \
            > "$OUT" 2> "$OUTDIR/${ID}.clermont.log"; then
        n_done=$((n_done + 1))
    else
        # EzClermont can exit non-zero on an unresolved profile, which is a
        # result rather than a failure. Keep the output if it wrote one, and
        # record the id so the collect step can account for it.
        if [[ -s "$OUT" ]]; then
            echo "NOTE: non-zero exit but output written for $ID: $(cat "$OUT")"
            n_done=$((n_done + 1))
        else
            echo "ERROR: ezclermont produced no output for $ID"
            echo "$ID" >> "$LOGDIR/failed_task_${SLURM_ARRAY_TASK_ID}.txt"
            rm -f "$OUT"
            n_fail=$((n_fail + 1))
        fi
    fi
done < <(sed -n "${START},${END}p" "$EZC_LIST")

echo "[$(date '+%Y-%m-%d %H:%M:%S')] Task $SLURM_ARRAY_TASK_ID done:" \
     "$n_done typed, $n_skip skipped, $n_fail failed"
