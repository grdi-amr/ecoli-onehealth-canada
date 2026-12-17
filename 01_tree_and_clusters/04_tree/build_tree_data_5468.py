#!/usr/bin/env python3
"""
Convert unitig_tree_5468.nwk → tree_data_5468.json

Compact hierarchical JSON:
  leaf:     {"n": id, "l": branch_len, "s": sector, "r": region, "t": ST, "1": -1, "2": -1}
  internal: {"l": branch_len, "c": [child, ...]}

Sector codes:  H=Human  F=Food  A=Animal  E=Environmental
Region codes:  Ce=Central  We=West  Ea=East  Pr=Prairies  ""=unknown
"""
import os, json, pathlib, sys
import pandas as pd
from Bio import Phylo

sys.setrecursionlimit(50000)

BASE     = pathlib.Path(os.environ.get("ECOLI_BASE", os.path.expanduser("~/ecoli_analysis")))
WORK_DIR = pathlib.Path(os.environ.get("ECOLI_WORK_DIR", BASE / "bifrost_snp_5468"))
TREE_NWK = WORK_DIR / "unitig_tree_5468.nwk"
META_CSV = BASE / "pyseer/publication_figures/supp_table_S1_metadata_5468.csv"
CSNIP    = BASE / "human_cipars/human_csnip_metadata.csv"
STEC     = BASE / "food_water_stec/metadata.csv"
OUT_JSON = BASE / "tree_height_clusters/tree_data_5468.json"
OUT_NWK  = WORK_DIR / "unitig_tree_5468_rooted.nwk"

SECTOR_CODE = {"Human": "H", "Food": "F", "Animal": "A", "Environmental": "E"}
REGION_CODE = {
    "West": "We", "East": "Ea", "Central": "Ce", "Prairies": "Pr",
    "West Coast": "We", "Atlantic": "Ea",
}

# ── 1. Build metadata maps ────────────────────────────────────────────────────
meta = pd.read_csv(META_CSV, dtype=str)
meta_map = meta.set_index("Isolate ID")[["Sector", "Region", "MLST ST"]].to_dict("index")

csnip_df = pd.read_csv(CSNIP, dtype=str)
srr2nml  = {}
for _, row in csnip_df.iterrows():
    srr2nml[row["srr_run"]] = row["nmlpid"]

stec_df = pd.read_csv(STEC, dtype=str)
acc2nml = {}
for _, row in stec_df.iterrows():
    acc = row["srr_accession"] if pd.notna(row["srr_accession"]) and row["srr_accession"] else row["wgs_accession"]
    acc2nml[acc] = row["isolate_id"]

def get_meta(stem):
    nml = srr2nml.get(stem) or acc2nml.get(stem) or stem
    m   = meta_map.get(nml, {})
    sec = SECTOR_CODE.get(m.get("Sector", ""), "?")
    reg = REGION_CODE.get(m.get("Region", ""), "")
    st  = m.get("MLST ST", "Un")
    if not st or str(st) in ("nan", "None", "", "NaN"):
        st = "Un"
    else:
        st = str(st)
        if st not in ("Un", "Ot") and not st.startswith("ST"):
            st = f"ST{st}"
    return sec, reg, st

# ── 2. Load and midpoint-root tree ───────────────────────────────────────────
print(f"Loading {TREE_NWK} …")
tree = Phylo.read(str(TREE_NWK), "newick")
for tip in tree.get_terminals():
    tip.name = os.path.basename(tip.name).replace(".fa", "")
print(f"  {tree.count_terminals()} tips")
print("Midpoint rooting …")
tree.root_at_midpoint()

# ── 3. Iterative tree → compact JSON (avoids recursion limit) ─────────────────
print("Building JSON …")

def build_json_iterative(root):
    # Each stack entry: (clade, parent_list_or_None, index_in_parent)
    # We use a post-order approach: push clade; when popped, build node and
    # attach to parent.
    result_holder = [None]
    # Stack items: (clade, dest_list, dest_idx)
    # We'll do a two-pass: first build all nodes bottom-up.
    # Simpler: use an explicit stack with node references.
    node_stack = [(root, None, None)]  # (clade, parent_dict_ref, child_key)
    # Build iteratively using a parent pointer approach
    # Each node gets a dict; children filled after processing children
    node_dicts = {}  # id(clade) -> dict

    # First pass: post-order traversal to build dicts
    order = []
    visit_stack = [root]
    while visit_stack:
        clade = visit_stack.pop()
        order.append(clade)
        for ch in clade.clades:
            visit_stack.append(ch)

    # Process in reverse (post-order)
    for clade in reversed(order):
        bl = round(clade.branch_length, 8) if clade.branch_length else 0.0
        if clade.is_terminal():
            s, r, t = get_meta(clade.name)
            node_dicts[id(clade)] = {"n": clade.name, "l": bl, "s": s, "r": r, "t": t, "1": -1, "2": -1}
        else:
            node_dicts[id(clade)] = {"l": bl, "c": [node_dicts[id(ch)] for ch in clade.clades]}

    return node_dicts[id(root)]

data = build_json_iterative(tree.root)

# Count leaves
def count(n):
    if "n" in n: return 1
    return sum(count(c) for c in n.get("c", []))

n = count(data)
print(f"  {n} leaves")

with open(OUT_JSON, "w") as f:
    json.dump(data, f, separators=(",", ":"))
print(f"Written → {OUT_JSON}  ({OUT_JSON.stat().st_size // 1024} KB)")

print(f"Writing midpoint-rooted newick → {OUT_NWK} …")
Phylo.write(tree, str(OUT_NWK), "newick")
print("Done.")
