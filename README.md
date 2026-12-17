# Genomic analysis of 5,468 *Escherichia coli* isolates from the Canadian One Health continuum

Code accompanying *(paper title)*.

Isolates were collected from human, food, animal and environmental sources in
Canada and analysed for population structure, antimicrobial resistance gene
content, plasmid association, prophage carriage and sector-associated genomic
variation.

| Sector | Isolates |
|--------|---------:|
| Human | 719 |
| Food | 2,666 |
| Animal | 1,660 |
| Environmental | 423 |
| **Total** | **5,468** |

---

## Modules

Each folder is a self-contained stage with its own README. They share
`config/config.sh` and the cohort definition in `shared/`.

| Folder | Covers | Methods |
|--------|--------|---------|
| [`01_tree_and_clusters/`](01_tree_and_clusters/) | Coloured de Bruijn graph, unitig presence/absence, pairwise Hamming distances, neighbour-joining tree, tree-height clustering (TC01–TC20), Figure 1 | §2.3 |
| [`02_amr_genes/`](02_amr_genes/) | AMR gene detection and allele-level summaries | §2.x |
| [`03_plasmids/`](03_plasmids/) | MOB-suite reconstruction, replicon typing, plasmid association of ARGs | §2.x |
| [`04_prophage/`](04_prophage/) | PHASTER prophage detection, cross-sector sharing, prophage × AMR co-occurrence | §2.x |
| [`05_gwas/`](05_gwas/) | Sector-associated unitigs, annotation against reference genomes | §2.5 |
| [`06_virulence/`](06_virulence/) | Virulence factor detection and categorisation | §2.x |
| [`07_source_ecology/`](07_source_ecology/) | Source composition per tree-height cluster, chi-square enrichment, Figure 2 | §2.x |

*(Fill in the Methods section numbers so a reader can go from a section of the
paper straight to the code that produced it.)*

Start with `01_tree_and_clusters/` — the cohort, the tree and the cluster
assignments it produces are inputs to everything downstream.

---

## Shared components

`shared/onehealth_loaders.py` defines the cohort and is the single source of
truth for which isolates are included and how sectors are assigned. Every
module should load isolates through it rather than reading metadata files
directly; several analyses previously diverged by pointing at stale copies of
the metadata.

`config/config.sh` holds paths and parameters. No script should contain an
absolute path of its own.

Output locations differ by module: `01_tree_and_clusters/` and
`07_source_ecology/` write under `tree_height_clusters/`, while the manuscript
figures are collected in `one_health_amr/figures/`. Figure 2 spans both, plus
`pyseer/publication_figures/`; its README lists all three.

---

## Data

The large intermediates are not in this repository and are excluded by
`.gitignore`:

| File | Size | Why not here |
|------|-----:|--------------|
| `unitig_query_5468.tsv` | ~55 GB | presence/absence table, regenerable from the graph |
| `all_5468_graph.bfg_colors` | 3.3 GB | graph colours |
| `unitigs_5468.fa` | 294 MB | regenerable from the GFA |
| `unitig_distances_5468.phylip` | 129 MB | deposit with the paper |

Small artefacts worth committing or depositing: the rooted tree (168 KB),
`cluster_assignments.tsv` (98 KB), and the supplementary tables.

*(Add BioProject accessions for the public datasets, and the repository and
accession where assemblies and derived artefacts are deposited.)*

---

## Reproducing

Each module runs independently given its inputs. For the tree:

```bash
source config/config.sh
./01_tree_and_clusters/run_all.sh
```

Expect roughly 100 GB of working space and several hours; the Bifrost query
and distance calculation dominate.

---

## Validation

`01_tree_and_clusters/validation/` holds scripts that check the published tree
against the published cluster assignments. They need only the rooted tree and
`cluster_assignments.tsv`, so they can be run without reproducing the
pipeline. See that module's README for expected results.

---

## Code availability

*(Choose one before release.)*

- **At submission** — "All code is available at https://github.com/grdi-amr/ecoli-onehealth-canada."
- **At acceptance with a DOI** — create a GitHub release, link the repository
  to Zenodo, and cite the minted DOI here. Journals increasingly prefer this,
  since a DOI is immutable where a branch is not.

---

## Citation

*(Paper citation.)*
