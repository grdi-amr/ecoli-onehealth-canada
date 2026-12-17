# Clermont phylotyping

In-silico Clermont phylotyping of the cohort with EzClermont, and
cross-tabulation of phylogroup against the tree-height clusters.

The cross-tabulation is the point. Tree-height clusters are defined by one
method on one distance matrix; Clermont phylogroups are assigned by an
independent typing scheme that knows nothing about the tree. Agreement between
them is external corroboration that the partition captures real lineage
structure rather than an artefact of the unitig distance.

---

## Running

From this directory, after steps 6 and 8 of the pipeline:

```bash
source ../../config/config.sh

# 1. type every assembly (SLURM array, 55 tasks x 100 isolates)
mkdir -p logs
sbatch -p <partition> -A <account> run_ezclermont.sh

# 2. collect, and cross-tabulate against the clusters
python3 collect_phylogroups.py \
    --clermont-dir "$BASE/phylogroups/clermont_out" \
    --clusters     "$BASE/tree_height_clusters/cluster_assignments.tsv" \
    --tree-json    "$BASE/tree_height_clusters/tree_data_5468.json" \
    --prefix       "$BASE/phylogroups/phylo"
```

Figure 1 reads `$BASE/phylogroups/phylo_phylogroups.tsv`, so keep that prefix.

`run_ezclermont.sh` reads `assembly_list_5468.txt` — the same file Bifrost is
given — so the cohort is defined in one place. It skips isolates already
typed, so a partial run can be resubmitted without redoing work.

EzClermont is invoked as `ezclermont - -e <isolate_id> -m 500`, reading the
assembly from stdin so gzipped input works without a temporary file. Isolate
ids are the assembly filename stem, matching `cluster_assignments.tsv`.

### Outputs

Written to `$BASE/phylogroups/`, not to this repository.

| File | Contents |
|------|----------|
| `phylo_phylogroups.tsv` | isolate_id, phylogroup |
| `phylo_tc_crosstab.tsv` | clusters × phylogroups, counts |
| `phylo_tc_purity.tsv` | per cluster: dominant phylogroup, purity, coherence |
| `phylo_sector_crosstab.tsv` | sectors × phylogroups |

---

## Purity and coherence

`collect_phylogroups.py` reports two statistics per cluster.

**Purity** is the fraction of a cluster falling in its single commonest
phylogroup.

**Coherence** allows groups of closely related phylogroups — B2/F/G and B1/C —
and is the more meaningful measure where a clade spans sister groups. A
cluster composed entirely of B2, F and G is phylogenetically coherent even
though a single-group purity statistic scores it poorly.

The groupings are defined in `RELATED` at the top of the script. They should
be cited to the Clermont references before the coherence figures are used in a
manuscript, since they are the load-bearing claim in that statistic.

Note that EzClermont also emits `U` (unresolved quadruplex profile), `cryptic`
(cryptic *Escherichia* clade), `U/cryptic` and `EC_control_fail` (the internal
*E. coli* control did not amplify). These are results, not parse failures, but
isolates carrying them may not be *E. coli sensu stricto* and are worth
reviewing before inclusion.

---

## Identifier spaces — read before joining anything

This project has **two** identifier conventions, and they do not fully
overlap:

| Keyed on | Examples | Used by |
|----------|----------|---------|
| Assembly stem | `SRR34910761`, `GCA_005014055` | assemblies, PHYLIP matrix, tree, `cluster_assignments.tsv`, these phylogroups |
| NML id | `01A15CRGN013`, `FWSEC0001` | `supp_table_S1_metadata_5468.csv`, `shared/onehealth_loaders.py` |

Joining across that boundary silently drops every CSNIP and STEC isolate —
several hundred, all Human. Nothing errors; the Human count is simply wrong.

This is why `collect_phylogroups.py` takes sector from `tree_data_5468.json`
rather than the S1 metadata. `build_tree_data_5468.py` reconciles all three
metadata sources when it patches sectors onto the tree, so the JSON carries a
resolved sector for every tip under assembly-stem ids.

Pass `--metadata` instead of `--tree-json` only if you have verified the id
convention matches; the script warns when isolates fail to join, but the
warning is easy to miss.

---

## Requirements

| Tool | Version |
|------|---------|
| EzClermont | 1.0.0 |

Reference: Waters NR, Abram F, Brennan F, Holmes A, Pritchard L. Easy
phylotyping of *Escherichia coli* via the EzClermont web app and command-line
tool. *Access Microbiology* 2020. PMC7656184.
