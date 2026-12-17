#!/usr/bin/env python3
"""
Source composition analysis by tree-height cluster.

Figures:
  1. Stacked bar – absolute counts per cluster, coloured by source
  2. Stacked bar – proportions per cluster (100% stacked)
  3. Heatmap – % source per cluster
  4. Source purity / enrichment – dominant source % + chi-square residuals
  5. Cluster size vs source diversity (Shannon H)

Tables:
  source_by_cluster.tsv      raw counts
  source_proportions.tsv     row-normalised proportions
  source_enrichment.tsv      dominant source, purity %, chi-sq residuals
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
from scipy.stats import chi2_contingency
from pathlib import Path

ap = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--base", default=os.environ.get(
    "ECOLI_BASE", os.path.expanduser("~/ecoli_analysis")),
    help="analysis data root (default: $ECOLI_BASE)")
ap.add_argument("--clusters", default=None,
                help="cluster_assignments.tsv (default: <base>/tree_height_clusters/)")
ap.add_argument("--out", default=None,
                help="where the tables and figures are written (default: "
                     "<base>/tree_height_clusters). Point this at a scratch "
                     "directory to regenerate the tables without overwriting "
                     "the published ones, then diff the two.")
ap.add_argument("--target-k", type=int, default=int(os.environ.get("TARGET_K", 20)),
                help="number of tree-height clusters (default: $TARGET_K or 20)")
args = ap.parse_args()

BASE = Path(args.base)
if not BASE.is_dir():
    raise SystemExit(f"ERROR: analysis data root does not exist:\n  {BASE}\n"
                     "Set ECOLI_BASE or pass --base.")
OUT  = Path(args.out) if args.out else BASE / "tree_height_clusters"
OUT.mkdir(parents=True, exist_ok=True)

CLUSTERS_TSV = (Path(args.clusters) if args.clusters
                else BASE / "tree_height_clusters" / "cluster_assignments.tsv")
# Renamed when CIPARS became CSNIP; the old human_cipars_metadata.csv is gone.
HUMAN_META = BASE / "human_cipars" / "human_csnip_metadata.csv"
S1_META    = BASE / "pyseer" / "publication_figures" / "supp_table_S1_metadata_5468.csv"
WGS_META   = BASE / "wgs_escherichia_metadata.csv"
# Likewise renamed from PRJNA287560.txt. Tab-separated; one FWSEC id per row
# alongside its GCA/GCF and SRR accessions.
STEC_TABLE = BASE / "PRJNA287560_stec.txt"


def require(path, what):
    """Exit with a readable message rather than a bare traceback."""
    if not Path(path).exists():
        sys.exit(f"ERROR: {what} not found:\n  {path}\n"
                 f"Set ECOLI_BASE (currently {BASE}) or pass --base.")
    return path


SEC_COLOR = {
    "Food":          "#E69F00",
    "Animal":        "#009E73",
    "Human":         "#0072B2",
    "Environmental": "#56B4E9",
    "Unknown":       "#cccccc",
}
SEC_ORDER = ["Food", "Animal", "Human", "Environmental", "Unknown"]

CLU_PALETTE = [
    "#4e79a7","#f28e2b","#e15759","#76b7b2","#59a14f",
    "#edc948","#b07aa1","#ff9da7","#9c755f","#bab0ac",
    "#1f77b4","#aec7e8","#ffbb78","#2ca02c","#98df8a",
    "#d62728","#ff9896","#9467bd","#c5b0d5","#8c564b",
]

# ── 1. Load and merge data ────────────────────────────────────────────────────
print("Loading data...")
clu   = pd.read_csv(require(CLUSTERS_TSV, "cluster assignments"),
                    sep='\t').dropna(subset=['isolate_id'])
hum   = pd.read_csv(require(HUMAN_META, "human CSNIP metadata"), dtype=str)
meta  = pd.read_csv(require(S1_META, "Supplementary Table S1 metadata"), dtype=str)
wgs   = pd.read_csv(require(WGS_META, "WGS Escherichia metadata"), dtype=str)

# SRR → nmlpid (CIPARS human) — tree uses SRR IDs; metadata CSV uses NML PIDs
srr_to_nml = dict(zip(hum['srr_run'], hum['nmlpid']))

# alternative_isolate_id → canonical user_isolate_id (resolves EC2014AMR* → E-MBS* etc.)
alt_to_canonical = {}
for _, row in wgs.iterrows():
    if pd.notna(row['alternative_isolate_ids']):
        for alt in str(row['alternative_isolate_ids']).split(';'):
            alt = alt.strip()
            if alt:
                alt_to_canonical[alt] = row['user_isolate_id']

meta_ids = set(meta['Isolate ID'])

def resolve_id(x):
    x = srr_to_nml.get(x, x)           # SRR → nmlpid
    if x in meta_ids:                   # already in corrected metadata, stop
        return x
    x = alt_to_canonical.get(x, x)     # alt ID → canonical (fallback only)
    return x

clu['iso_mapped'] = clu['isolate_id'].apply(resolve_id)

# Corrected metadata CSV uses 'Isolate ID' and 'Sector' (capital)
meta_lookup = meta.rename(columns={'Isolate ID': 'isolate_id', 'Sector': 'sector'})
merged = clu.merge(meta_lookup[['isolate_id','sector']].drop_duplicates('isolate_id'),
                   left_on='iso_mapped', right_on='isolate_id', how='left')
merged['sector'] = merged['sector'].fillna('Unknown')

# STEC: tree uses GCA/SRR IDs, metadata uses FWSEC IDs — build mapping
import re as _re
stec_gca2fwsec = {}
with open(require(STEC_TABLE, "STEC accession table")) as _f:
    for _line in _f:
        _parts = _re.split(r"\t", _line.strip())
        _fwsec = next((p for p in _parts if p.startswith("FWSEC")), None)
        _gcas  = [p for p in _parts if _re.match(r"^GC[AF]_\d+", p)]
        _srrs  = [p for p in _parts if p.startswith("SRR")]
        if _fwsec:
            for _acc in _gcas + _srrs:
                _base = _acc.split(".")[0]
                stec_gca2fwsec[_base] = _fwsec
                if _base.startswith("GCF_"):
                    stec_gca2fwsec["GCA_"+_base[4:]] = _fwsec
                elif _base.startswith("GCA_"):
                    stec_gca2fwsec["GCF_"+_base[4:]] = _fwsec

# Apply STEC mapping to iso_mapped column
mask_stec_unresolved = clu["isolate_id"].isin(stec_gca2fwsec)
n_stec = mask_stec_unresolved.sum()
clu.loc[mask_stec_unresolved, "iso_mapped"] =     clu.loc[mask_stec_unresolved, "isolate_id"].map(stec_gca2fwsec)
print(f"  STEC GCA/SRR → FWSEC mapping: {n_stec} samples remapped")

# Re-merge after STEC remapping
merged = clu.merge(meta_lookup[["isolate_id","sector"]].drop_duplicates("isolate_id"),
                   left_on="iso_mapped", right_on="isolate_id", how="left")
merged["sector"] = merged["sector"].fillna("Unknown")
print(f"  After STEC remapping - Human: {(merged.sector=='Human').sum()}")

n_matched = merged['sector'].ne('Unknown').sum()
print(f"  Matched to metadata: {n_matched}/{len(merged)}")
print(f"  Source breakdown:\n{merged['sector'].value_counts().to_string()}")

# ── 2. Contingency table ──────────────────────────────────────────────────────
clusters = [f"TC{i:02d}" for i in range(1, args.target_k + 1)]
counts   = (merged.groupby(['tree_cluster_id','sector'])
                  .size().unstack(fill_value=0)
                  .reindex(index=clusters, fill_value=0))
for sec in SEC_ORDER:
    if sec not in counts.columns:
        counts[sec] = 0
counts = counts[SEC_ORDER]

props = counts.div(counts.sum(axis=1), axis=0)

counts.to_csv(OUT / "source_by_cluster.tsv", sep='\t')
props.round(4).to_csv(OUT / "source_proportions.tsv", sep='\t')
print(f"\nSaved: source_by_cluster.tsv, source_proportions.tsv")

# ── 3. Chi-square residuals ───────────────────────────────────────────────────
ct = counts.drop(columns=['Unknown'], errors='ignore')
ct = ct.loc[ct.sum(axis=1) > 0]
chi2, p, dof, expected = chi2_contingency(ct.values)
resid = (ct.values - expected) / np.sqrt(expected)   # Pearson standardised residuals
resid_df = pd.DataFrame(resid, index=ct.index, columns=ct.columns)
print(f"\nChi-square test (all clusters × sources): χ²={chi2:.1f}, df={dof}, p={'<0.001' if p<0.001 else f'{p:.4f}'}")

enrich_rows = []
for cid in clusters:
    n   = counts.loc[cid].sum()
    dom = counts.loc[cid].drop('Unknown', errors='ignore').idxmax()
    pct = round(counts.loc[cid, dom] / n * 100, 1) if n else 0
    row = {'cluster_id': cid, 'n_isolates': n, 'dominant_source': dom,
           'dominant_pct': pct}
    for sec in [c for c in ct.columns if c != 'Unknown']:
        row[f'resid_{sec}'] = round(resid_df.loc[cid, sec], 2) if cid in resid_df.index else 0
    enrich_rows.append(row)

enrich_df = pd.DataFrame(enrich_rows)
enrich_df.to_csv(OUT / "source_enrichment.tsv", sep='\t', index=False)
print(f"Saved: source_enrichment.tsv")

# ── FIG 1: Stacked bar – absolute counts ─────────────────────────────────────
fig, ax = plt.subplots(figsize=(14, 5))
bottom = np.zeros(len(clusters))
for sec in SEC_ORDER:
    vals = [counts.loc[c, sec] if c in counts.index else 0 for c in clusters]
    ax.bar(clusters, vals, bottom=bottom, color=SEC_COLOR[sec], label=sec, width=0.75)
    bottom += np.array(vals)
ax.set_ylim(0, bottom.max() * 1.12)
ax.set_xlabel("Tree-height cluster", fontsize=11)
ax.set_ylabel("Number of isolates", fontsize=11)
ax.set_title("Source composition per tree-height cluster (k=20)", fontsize=12)
ax.tick_params(axis='x', rotation=45)
ax.legend(fontsize=9, loc='upper right', title="Source")
plt.tight_layout()
fig.savefig(OUT / "source_stacked_counts.pdf", dpi=150)
fig.savefig(OUT / "source_stacked_counts.png", dpi=150)
plt.close()

# ── FIG 2: Stacked bar – proportions ─────────────────────────────────────────
fig, ax = plt.subplots(figsize=(14, 5))
bottom = np.zeros(len(clusters))
for sec in SEC_ORDER:
    vals = [props.loc[c, sec] * 100 if c in props.index else 0 for c in clusters]
    ax.bar(clusters, vals, bottom=bottom, color=SEC_COLOR[sec], label=sec, width=0.75)
    bottom += np.array(vals)
ax.set_ylim(0, 115)
ax.set_xlabel("Tree-height cluster", fontsize=11)
ax.set_ylabel("Proportion (%)", fontsize=11)
ax.set_title("Source proportions per tree-height cluster (k=20) – 100% stacked", fontsize=12)
ax.tick_params(axis='x', rotation=45)
ax.legend(fontsize=9, loc='upper right', title="Source")
# Annotate dominant source on each bar
for i, cid in enumerate(clusters):
    dom = enrich_df.loc[enrich_df['cluster_id']==cid, 'dominant_source'].values[0]
    pct = enrich_df.loc[enrich_df['cluster_id']==cid, 'dominant_pct'].values[0]
    ax.text(i, 102, f"{pct:.0f}%", ha='center', va='bottom', fontsize=6.5,
            color=SEC_COLOR.get(dom,'#333'))
plt.tight_layout()
fig.savefig(OUT / "source_stacked_props.pdf", dpi=150)
fig.savefig(OUT / "source_stacked_props.png", dpi=150)
plt.close()

# ── FIG 3: Heatmap – % source per cluster ────────────────────────────────────
heat_data = props[['Food','Animal','Human','Environmental']] * 100
fig, ax = plt.subplots(figsize=(8, 7))
im = ax.imshow(heat_data.values, aspect='auto', cmap='YlOrRd', vmin=0, vmax=100)
ax.set_xticks(range(4))
ax.set_xticklabels(['Food','Animal','Human','Environmental'], fontsize=10)
ax.set_yticks(range(len(clusters)))
ax.set_yticklabels(clusters, fontsize=8)
# Annotate cells
for i, cid in enumerate(clusters):
    for j, sec in enumerate(['Food','Animal','Human','Environmental']):
        v = heat_data.loc[cid, sec] if cid in heat_data.index else 0
        ax.text(j, i, f"{v:.0f}", ha='center', va='center',
                fontsize=7.5, color='white' if v > 55 else '#333')
plt.colorbar(im, ax=ax, label='% of cluster', fraction=0.03, pad=0.04)
ax.set_title("Source composition heatmap\n(% of each cluster, tree-height k=20)", fontsize=11)
plt.tight_layout()
fig.savefig(OUT / "source_heatmap.pdf", dpi=150)
fig.savefig(OUT / "source_heatmap.png", dpi=150)
plt.close()

# ── FIG 4: Standardised chi-square residuals ─────────────────────────────────
# Positive = enriched, negative = depleted
resid_plot = resid_df.reindex(clusters).fillna(0)[['Food','Animal','Human','Environmental']]
vmax = max(abs(resid_plot.values).max(), 3)
fig, ax = plt.subplots(figsize=(8, 7))
im = ax.imshow(resid_plot.values, aspect='auto',
               cmap='RdBu_r', vmin=-vmax, vmax=vmax)
ax.set_xticks(range(4))
ax.set_xticklabels(['Food','Animal','Human','Environmental'], fontsize=10)
ax.set_yticks(range(len(clusters)))
ax.set_yticklabels(clusters, fontsize=8)
for i, cid in enumerate(clusters):
    for j, sec in enumerate(['Food','Animal','Human','Environmental']):
        v = resid_plot.loc[cid, sec] if cid in resid_plot.index else 0
        ax.text(j, i, f"{v:.1f}", ha='center', va='center',
                fontsize=7, color='white' if abs(v) > vmax*0.6 else '#333')
plt.colorbar(im, ax=ax, label='Standardised residual', fraction=0.03, pad=0.04)
ax.set_title(
    f"Chi-square standardised residuals per cluster × source\n"
    f"(+ve = enriched, −ve = depleted; overall χ²={chi2:.0f}, p<0.001)",
    fontsize=10)
plt.tight_layout()
fig.savefig(OUT / "source_chisq_residuals.pdf", dpi=150)
fig.savefig(OUT / "source_chisq_residuals.png", dpi=150)
plt.close()

# ── FIG 5: Source purity (dominant source %) per cluster ─────────────────────
fig, ax = plt.subplots(figsize=(12, 4))
bar_colors = [SEC_COLOR.get(r['dominant_source'], '#ccc') for _, r in enrich_df.iterrows()]
bars = ax.bar(enrich_df['cluster_id'], enrich_df['dominant_pct'],
              color=bar_colors, edgecolor='grey', lw=0.4, width=0.75)
ax.axhline(50, color='black', lw=0.8, linestyle='--', alpha=0.5, label='50% (majority)')
ax.set_ylim(0, 115)
ax.set_xlabel("Tree-height cluster", fontsize=11)
ax.set_ylabel("Dominant source (%)", fontsize=11)
ax.set_title("Source purity per tree-height cluster\n(bar coloured by dominant source)", fontsize=11)
ax.tick_params(axis='x', rotation=45)
# Annotate dominant source label
for bar, (_, row) in zip(bars, enrich_df.iterrows()):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1.5,
            row['dominant_source'][:3], ha='center', va='bottom', fontsize=6.5)
handles = [mpatches.Patch(color=v, label=k) for k, v in SEC_COLOR.items() if k != 'Unknown']
ax.legend(handles=handles, fontsize=8, title='Dominant\nsource', title_fontsize=7, loc='upper right')
plt.tight_layout()
fig.savefig(OUT / "source_purity.pdf", dpi=150)
fig.savefig(OUT / "source_purity.png", dpi=150)
plt.close()

print(f"\nAll tables and figures saved to: {OUT}")
print("\nEnrichment summary:")
print(enrich_df[['cluster_id','n_isolates','dominant_source','dominant_pct']].to_string(index=False))
