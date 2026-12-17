# Unitig-based phylogeny and population structure of 5,468 *Escherichia coli* genomes

Reference-free construction of a whole-genome phylogeny from a coloured
compacted de Bruijn graph, and the tree-height clustering derived from it.

---

## Pipeline

| Step | Script | Produces |
|------|--------|----------|
| 1 | `01_graph/build_graph.sh` | coloured cDBG (`all_5468_graph.gfa.gz`, `.bfi`, `.bfg_colors`) |
| 2 | `01_graph/extract_unitigs.sh` | `unitigs_5468.fa` |
| 3 | `02_query/query_unitigs.sh` | `unitig_query_5468.tsv` — presence/absence, unitigs × isolates |
| 4 | `03_distances/run_distances.sh` | `unitig_distances_5468.phylip` — pairwise Hamming |
| 5 | `04_tree/build_nj.sh` | `unitig_tree_5468.nwk` — unrooted NJ tree |
| 6 | `04_tree/build_tree_data_5468.py` | `unitig_tree_5468_rooted.nwk` — relabelled and midpoint-rooted — plus `tree_data_5468.json` for Figure 1 |
| 7 | `05_clusters/build_ward_clusters.py` | `cluster_ward_k20.tsv` — Ward partition, for the ARI comparison in step 8 |
| 8 | `05_clusters/build_tree_height_clusters.py` | `cluster_assignments.tsv` — TC01–TC20 |
| 9 | `07_phylogroups/run_ezclermont.sh`, `collect_phylogroups.py` | `phylo_phylogroups.tsv` — Clermont phylogroups, for the Figure 1 ring |
| 10 | `06_figures/build_tree_height_tree.py` | Figure 1 |

Run end to end with `./run_all.sh`, or each step individually. `run_all.sh`
reuses an existing `phylo_phylogroups.tsv`; without one it types every genome
serially, so on a cluster submit `run_ezclermont.sh` as an array beforehand.

### Note on provenance

Steps 1–5 ran as a single SLURM job in the original analysis. That script
contained a sixth step which midpoint-rooted the tree with DendroPy; its output
was then overwritten by `build_tree_data_5468.py`, which re-reads the
*unrooted* tree, strips the tip labels to basenames and roots with
`Bio.Phylo`. Only the Biopython result was used, and the DendroPy step has been
dropped here.

The original distance-matrix writer attempted to map assembly paths to isolate
ids but keyed the lookup on a path rather than a basename, so every sample fell
back to its raw path. The PHYLIP matrix and the unrooted tree therefore carry
absolute paths as taxon labels, and the relabelling in step 6 is what produces
the clean isolate ids used downstream. This is fixed at source in
`03_distances/pairwise_hamming.py`, which now exits rather than silently
falling back. Results are unaffected — labels play no part in the distance
calculation, tree topology or clustering — but intermediate files produced by
this repository are readable where the originals were not.

---

## Inputs

The pipeline starts from **assembled genomes in FASTA format**, one file per
isolate. Read-level processing (assembly, QC) is upstream and not covered here.

Two files describe the cohort:

**`assembly_list_5468.txt`** — one assembly path per line, passed to
`bifrost build -s`. This defines the set of genomes in the graph and the order
of the columns in the presence/absence table.

```
/path/to/assemblies/N24-03773.fa
/path/to/assemblies/AMC3224.fa
/path/to/assemblies/EC2014AMR6822.fa
```

**`assembly_id_map_5468.tsv`** — maps each assembly file to the isolate
identifier used throughout the analysis. Tab-separated, with a header:

```
path	isolate_id
/path/to/assemblies/N24-03773.fa	N24-03773
/path/to/assemblies/AMC3224.fa	AMC3224
```

The `isolate_id` values become the taxon labels in the distance matrix and the
tree, and must match the identifiers used in the metadata and in
`cluster_assignments.tsv`.

Both can be generated from a directory of assemblies:

```bash
ls -1 /path/to/assemblies/*.fa > assembly_list_5468.txt

{ printf 'path\tisolate_id\n'
  while read -r p; do
      printf '%s\t%s\n' "$p" "$(basename "$p" .fa)"
  done < assembly_list_5468.txt
} > assembly_id_map_5468.tsv
```

That uses the filename stem as the isolate id. If your identifiers differ from
the filenames, write the map accordingly — the pipeline exits rather than
guessing if any assembly fails to resolve to an id.

### Note on `bifrost build -s`

`-s` filters *k*-mers by abundance and is the reads-oriented flag; `-r` is the
usual choice for assembled genomes. The published analysis used `-s`, which is
retained here so the pipeline reproduces what was run.

### Cohort size

Filenames embed the cohort size (`5468`). `config/config.sh` exposes this as
`COHORT`, but the clustering and figure scripts still contain it literally.
Running a different cohort requires updating those paths.

---

## Parameters

Every value below is set in `config/config.sh`.

| Parameter | Value | Where | Note |
|-----------|-------|-------|------|
| *k*-mer size | 31 | Bifrost build | |
| colours | on (`-c`) | Bifrost build | required for the presence/absence query |
| query identity | 1.0 | Bifrost query | exact *k*-mer match |
| frequency filter | 0.05 – 0.95 | distances | unitigs in 274–5,194 of 5,468 isolates |
| chunk size | 50,000 | distances | unitig rows held in memory at once |
| distance | Hamming | distances | proportion of retained unitigs that differ |
| tree | neighbour-joining | quicktree | |
| rooting | midpoint | `Bio.Phylo` | |
| clusters | *k* = 20 | clustering | fixed *a priori*; see below |

### Cohort figures

| Quantity | Value |
|----------|-------|
| isolates | 5,468 |
| unitigs in graph | 5,319,221 |
| unitigs found in ≥1 colour | 5,318,932 |
| unitigs retained after frequency filter | **2,069,535** (38.9%) |
| median unitig length | 34 bp (range 31–105) |
| internal nodes in the tree | 5,467 |
| maximum root-to-tip depth | 0.246720 |
| branch-length cut | 0.061580 (0.0616 as reported) |
| clusters | 20 (TC01–TC20) |

The tree rests on the 2,069,535 retained unitigs, not on all 5,319,221.

### Why a frequency filter

A unitig present in nearly every isolate, or nearly none, contributes almost
nothing to any pairwise comparison while still adding to the denominator.
Excluding the tails concentrates the distance on unitigs that discriminate
between isolates.

### Why neighbour-joining rather than maximum likelihood

The input is a matrix of pairwise distances computed from binary unitig
presence/absence, not a multiple sequence alignment. The nucleotide
substitution models underlying maximum-likelihood inference do not apply to
presence/absence data. The tree is used to define broad-scale clusters for
descriptive comparison, not to infer evolutionary relationships, divergence
times or ancestral states, and its branch lengths should not be read as
evolutionary distances.

### Why *k* = 20

Fixed in advance rather than selected from the data. Cluster count increases
smoothly with the threshold in this region, so no value is distinguished by a
discontinuity, and choosing *k* from the data would risk tuning the partition
to downstream results. Twenty resolves the major lineages at a resolution that
can be reported individually.

| Threshold | Clusters |
|-----------|---------:|
| 0.050 | 11 |
| 0.055 | 13 |
| 0.0616 | 20 |
| 0.065 | 25 |
| 0.070 | 32 |
| 0.080 | 47 |
| 0.090 | 72 |
| 0.100 | 143 |

---

## Validation

`validation/` holds two scripts that check the published tree against the
published cluster assignments. They need only the rooted tree and
`cluster_assignments.tsv`, both small enough to deposit, so anyone can run them
without reproducing the pipeline.

```bash
python3 validation/check_tree_cluster_fit.py \
    --tree unitig_tree_5468_rooted.nwk --clusters cluster_assignments.tsv

python3 validation/check_height_cut.py \
    --tree unitig_tree_5468_rooted.nwk --clusters cluster_assignments.tsv \
    --threshold 0.0616
```

`check_tree_cluster_fit.py` verifies that tip labels match the assignments,
that each cluster occupies one unbroken block of tips, and that each cluster is
exactly one clade. `check_height_cut.py` verifies the stronger claim that the
partition is a single horizontal slice: every cluster root at or below the
threshold, every parent above it, and exactly *k* − 1 internal nodes above the
cut.

Expected results for this cohort:

```
label overlap      5,468 / 5,468
contiguity         20 / 20 clusters in one block
monophyly          20 / 20 clusters, 0 intruders
height cut         PASS  (deepest backbone node 0.061090,
                          shallowest cluster root 0.062070,
                          19 backbone nodes = k-1)
```

---

## Requirements

| Tool | Version | Step |
|------|---------|------|
| Bifrost | 1.3.5 | 1, 3 |
| quicktree | 2.5 | 5 |
| Biopython | 1.88 | 6, validation |
| numpy | 2.1.2 | 4 |
| pandas | 2.2.3 | 4, 6, 7, 8, 10 |
| scipy | 1.18.1 | 7 |
| scikit-learn | unpinned | 8 |
| EzClermont | 1.0.0 | 9 |
| ete3 | 3.1.3 | — |

Environment files are in `environment/`. Set tool paths in `config/config.sh`
or export them before running.

---

## Storage

The presence/absence table is **~55 GB** for this cohort and the colour file
**~3.3 GB**. Neither is in this repository; `.gitignore` excludes them. Budget
roughly 100 GB of working space for a full run.

The distance matrix (129 MB), the rooted tree (168 KB) and
`cluster_assignments.tsv` (98 KB) are the artefacts worth depositing with the
paper.
