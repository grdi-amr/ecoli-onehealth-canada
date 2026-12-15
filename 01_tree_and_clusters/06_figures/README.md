# Figures

Copy in from the analysis directory:

- `build_tree_data_5468.py` — converts the tree to the JSON the figure reads.
  Its rooting and relabelling duties now live in `04_tree/root_and_relabel.py`;
  strip them from this copy so the step happens once.
- `build_tree_height_tree.py` — draws Figure 1 (circular tree, source ring,
  cluster ring, branches coloured by cluster).

Before committing, replace the hard-coded BASE path with a read from
`config/config.sh` or an argument.
