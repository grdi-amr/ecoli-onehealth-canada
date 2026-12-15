# Unitig-based phylogeny and population structure of 5,468 *Escherichia coli* genomes

Reference-free construction of a whole-genome phylogeny from a coloured
compacted de Bruijn graph, and the tree-height clustering derived from it, for
*E. coli* isolates from human, food, animal and environmental sources in
Canada.

This repository covers the pipeline from assembly list through tree
generation, clustering, and Figure 1. It does not cover the AMR gene,
plasmid, prophage or GWAS analyses, which are reported separately.

---

## Pipeline

| Step | Script | Produces |
|------|--------|----------|
| 1 | `01_graph/build_graph.sh` | coloured cDBG (`all_5468_graph.gfa.gz`, `.bfi`, `.bfg_colors`) |
| 2 | `01_graph/extract_unitigs.sh` | `unitigs_5468.fa` |
| 3 | `02_query/query_unitigs.sh` | `unitig_query_5468.tsv` — presence/absence, unitigs × isolates |
| 4 | `03_distances/run_distances.sh` | `unitig_distances_5468.phylip` — pairwise Hamming |
| 5 | `04_tree/build_nj.sh` | `unitig_tree_5468.nwk` — unrooted NJ tree |
| 6 | `04_tree/root_and_relabel.py` | `unitig_tree_5468_rooted.nwk` — midpoint-rooted |
| 7 | `05_clusters/build_tree_height_clusters.py` | `cluster_assignments.tsv` — TC01–TC20 |
| 8 | `06_figures/build_tree_height_tree.py` | Figure 1 |

Run end to end with `./run_all.sh`, or each step individually.

### Note on provenance

In the original analysis steps 1–5 ran as a single SLURM job
(`run_bifrost_query_5468.sh`). That script also contained a sixth step which
midpoint-rooted the tree with DendroPy; its output was subsequently overwritten
by `build_tree_data_5468.py`, which re-read the *unrooted* tree, stripped the
tip labels and rooted with ete3. Only the ete3 result was used. The duplicate
step has been removed here and rooting consolidated into
`04_tree/root_and_relabel.py`.

The original distance-matrix writer attempted to map assembly paths to isolate
ids but keyed the lookup on a path rather than a basename, so every sample fell
back to its raw path. The PHYLIP matrix and the unrooted tree therefore carry
absolute paths as taxon labels; the relabelling in step 6 is what produced the
clean isolate ids used downstream. This has been fixed at source in
`03_distances/pairwise_hamming.py`, which now also exits rather than silently
falling back. Results are unaffected — labels play no part in the distance
calculation, tree topology or clustering — but intermediate files produced by
this repository will be readable where the originals were not.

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
| rooting | midpoint | ete3 | |
| clusters | *k* = 20 | clustering | fixed *a priori*; see below |

### Cohort figures

| Quantity | Value |
|----------|-------|
| isolates | 5,468 |
| unitigs in graph | 5,319,221 |
| unitigs found in ≥1 colour | 5,318,932 |
| unitigs retained after frequency filter | **2,069,535** (38.9%) |
| median unitig length | 34 bp (range 31–105) |
| branch-length cut | 0.0616 |
| clusters | 20 (TC01–TC20) |

The tree rests on the 2,069,535 retained unitigs, not on all 5,319,221.

### Why a frequency filter

A unitig present in nearly every isolate, or nearly none, contributes almost
nothing to any pairwise comparison while still adding to the denominator.
Excluding the tails concentrates the distance on unitigs that actually
discriminate between isolates.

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
smoothly with the threshold in this region (13 clusters at 0.055, 20 at 0.0616,
26 at 0.068), so no value is distinguished by a discontinuity, and choosing *k*
from the data would risk tuning the partition to downstream results. Twenty
resolves the major lineages at a resolution that can be reported individually.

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

| Tool | Version used | Step |
|------|--------------|------|
| Bifrost | *(fill in)* | 1, 3 |
| quicktree | *(fill in)* | 5 |
| Python | 3.x with numpy, pandas | 4 |
| ete3 | *(fill in)* | 6 |
| Biopython | *(fill in)* | validation |

Environment files are in `environment/`. Set tool paths in
`config/config.sh` or export them before running.

---

## Storage

The presence/absence table is **~55 GB** for this cohort and the colour file
**~3.3 GB**. Neither is in this repository; `.gitignore` excludes them. Budget
roughly 100 GB of working space for a full run.

The distance matrix (129 MB), the rooted tree (168 KB) and
`cluster_assignments.tsv` (98 KB) are the artefacts worth depositing with the
paper.

---

## Input files

Two files describe the cohort and are not produced by this pipeline:

- `assembly_list_5468.txt` — one assembly path per line, input to Bifrost
- `assembly_id_map_5468.tsv` — `path` → `isolate_id`, used to label the
  distance matrix

Assembly and QC upstream of these are not covered here. *(Add a pointer to
that pipeline, or a short description of the QC criteria, before release.)*

---

## Citation

*(Add the paper citation and any data accessions — BioProject numbers for the
public datasets, and the repository where the tree and cluster assignments are
deposited.)*
