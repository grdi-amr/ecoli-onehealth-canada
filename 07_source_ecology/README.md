# Source composition by tree-height cluster (Figure 2)

How the four One Health sectors are distributed across the tree-height clusters
TC01–TC20, and which cluster × sector combinations are enriched or depleted.

| Step | Script | Produces |
|------|--------|----------|
| 1 | `analyze_source_by_cluster.py` | `source_by_cluster.tsv`, `source_proportions.tsv`, `source_enrichment.tsv`, plus five exploratory figures |
| 2 | `plot_figure2.py` | Figure 2 — panel A, 100 % stacked source proportions; panel B, chi-square standardised residuals |

Run step 1 first: step 2 reads its tables.

```bash
source ../config/config.sh
python3 analyze_source_by_cluster.py
python3 plot_figure2.py
```

Both take `--base` (default `$ECOLI_BASE`) and `--out`, so nothing is written
to a path compiled into the script.

---

## This figure spans three directories

Unusually for this project, Figure 2 reads from two output directories and
writes to a third. Reproducing it means knowing all three, which is why they
are listed here rather than left implicit:

| Role | Directory | Why there |
|------|-----------|-----------|
| reads | `$BASE/tree_height_clusters/` | cluster assignments, and the `source_*.tsv` tables step 1 writes |
| reads | `$BASE/pyseer/publication_figures/` | the S1 cohort metadata, and the supplementary cluster table supplying the `n=` labels |
| writes | `$BASE/one_health_amr/figures/` | where the manuscript figures are collected |

---

## Inputs

| File | Supplies |
|------|----------|
| `tree_height_clusters/cluster_assignments.tsv` | TC01–TC20 membership (from `01_tree_and_clusters/`) |
| `pyseer/publication_figures/supp_table_S1_metadata_5468.csv` | sector per isolate |
| `human_cipars/human_csnip_metadata.csv` | SRR → NML id, for the CSNIP human isolates |
| `wgs_escherichia_metadata.csv` | alternative → canonical isolate id |
| `PRJNA287560_stec.txt` | GCA/GCF/SRR → FWSEC id, for the STEC human isolates |
| `pyseer/publication_figures/Supplementary_Table_S9_TC_Cluster_STs.tsv` | the per-cluster `n=` shown on both panels |

Four of the six are identifier maps. The cohort uses two identifier
conventions — assembly stems in the tree, NML ids in the metadata — and the
CSNIP and STEC isolates, all Human, only join across that boundary through
these files. See `01_tree_and_clusters/07_phylogroups/README.md`.

### Two inputs were renamed after the figure was last built

Both renames are path-only; the contents are the same data:

| Old name | Current name |
|----------|--------------|
| `human_cipars/human_cipars_metadata.csv` | `human_cipars/human_csnip_metadata.csv` (CIPARS became CSNIP) |
| `PRJNA287560.txt` | `PRJNA287560_stec.txt` |

The scripts in this directory read the current names. The versions that
produced the published figure read the old ones, so they no longer run as
committed in `source-ecology-raw`.

### The cluster table is numbered twice

`plot_figure2.py` takes the `n=` labels from a supplementary table whose
filename hard-codes **S9**, while the manuscript also refers to that table as
**S2**. Whichever number is final, change it in both places: the filename and
the manuscript. `--cluster-table` overrides the path without editing the
script.

---

## The two scripts are cross-checked

Panels A and B draw their bars and residuals from `source_by_cluster.tsv`, but
label every cluster with `n=` from the supplementary table. Nothing ties those
two sources together, so `plot_figure2.py` compares them and exits if any
cluster disagrees. A silent mismatch would publish a figure whose labels
contradict its own data.

---

## Verifying against the published figure

The tables can be regenerated into a scratch directory and compared with the
ones that produced the published figure, without overwriting anything:

```bash
python3 analyze_source_by_cluster.py --out /tmp/fig2_check
diff /tmp/fig2_check/source_by_cluster.tsv "$BASE/tree_height_clusters/source_by_cluster.tsv"
```

Identical output confirms that the renamed inputs carry the same data as the
originals, which is the only remaining question about this figure's
provenance: the cluster assignment it was built from is byte-identical to the
current one.

---

## Requirements

| Tool | Version | Note |
|------|---------|------|
| pandas | 2.2.3 | |
| numpy | 2.1.2 | |
| scipy | 1.18.1 | `chi2_contingency` |
| matplotlib | 3.7.3 | version used for the published figure |

The published PDF was written by matplotlib 3.7.3. Later versions lay the
panels out slightly differently; an earlier copy of this figure made with
3.10.7 differs visibly from the published one.
