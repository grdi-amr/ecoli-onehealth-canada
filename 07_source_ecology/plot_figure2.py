#!/usr/bin/env python3
"""
Figure 2 — publication quality (Microbial Genomics / mSphere style)
Panel A: 100% stacked source-proportion bar chart (TC01–TC20)
Panel B: Chi-square standardised residuals heatmap
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import chi2_contingency
from pathlib import Path

DATA = Path('/Drives/O/USERS/gwajnber/ecoli_analysis/tree_height_clusters')
FIG  = Path('/Drives/O/USERS/gwajnber/ecoli_analysis/one_health_amr/figures')
FIG.mkdir(exist_ok=True)

# ── Palette & order ────────────────────────────────────────────────────────────
SEC_COLOR = {
    'Food':          '#E69F00',
    'Animal':        '#009E73',
    'Human':         '#0072B2',
    'Environmental': '#56B4E9',
}
SEC_ORDER = ['Food', 'Animal', 'Human', 'Environmental']
CLUSTERS  = [f'TC{i:02d}' for i in range(1, 21)]

# ── Load data ──────────────────────────────────────────────────────────────────
props  = pd.read_csv(DATA / 'source_proportions.tsv', sep='\t', index_col=0)
counts = pd.read_csv(DATA / 'source_by_cluster.tsv',  sep='\t', index_col=0)
enrich = pd.read_csv(DATA / 'source_enrichment.tsv',  sep='\t')

for sec in SEC_ORDER:
    if sec not in props.columns:  props[sec] = 0.0
    if sec not in counts.columns: counts[sec] = 0

# ── Authoritative isolate counts from Supplementary Table S9 ──────────────────
s9 = pd.read_csv(
    '/Drives/O/USERS/gwajnber/ecoli_analysis/pyseer/publication_figures/'
    'Supplementary_Table_S9_TC_Cluster_STs.tsv',
    sep='\t', index_col=0
)
totals = s9['N isolates'].reindex(CLUSTERS).fillna(0).astype(int)

# ── Chi-square residuals ───────────────────────────────────────────────────────
ct = counts[SEC_ORDER].loc[counts.sum(axis=1) > 0]
chi2_val, _, _, expected = chi2_contingency(ct.values)
resid = (ct.values - expected) / np.sqrt(expected)
resid_df    = pd.DataFrame(resid, index=ct.index, columns=ct.columns)
resid_plot  = resid_df.reindex(CLUSTERS).fillna(0)[SEC_ORDER]

# ── Global style ───────────────────────────────────────────────────────────────
plt.rcParams.update({
    'font.family':       'sans-serif',
    'font.sans-serif':   ['Arial', 'Helvetica', 'DejaVu Sans'],
    'axes.spines.top':   False,
    'axes.spines.right': False,
    'figure.facecolor':  'white',
    'axes.facecolor':    'white',
    'xtick.direction':   'out',
    'ytick.direction':   'out',
})

# ── Figure & gridspec ──────────────────────────────────────────────────────────
# Two rows (A, B) × two columns (plot | legend/colorbar strip)
# Column 0 is identical width for both panels → identical panel widths
fig = plt.figure(figsize=(8.5, 13.5), facecolor='white')

gs = gridspec.GridSpec(
    2, 2,
    width_ratios=[8.0, 1.5],
    height_ratios=[3.8, 7.0],
    hspace=0.50,
    wspace=0.06,
)

ax_a     = fig.add_subplot(gs[0, 0])   # Panel A — stacked bars
ax_a_leg = fig.add_subplot(gs[0, 1])   # Panel A — legend strip
ax_b     = fig.add_subplot(gs[1, 0])   # Panel B — heatmap
ax_b_cb  = fig.add_subplot(gs[1, 1])   # Panel B — colorbar strip

# ══════════════════════════════════════════════════════════════════════════════
# PANEL A
# ══════════════════════════════════════════════════════════════════════════════
bottom = np.zeros(len(CLUSTERS))
for sec in SEC_ORDER:
    vals = [props.loc[c, sec] * 100 if c in props.index else 0 for c in CLUSTERS]
    ax_a.bar(
        range(len(CLUSTERS)), vals, bottom=bottom,
        color=SEC_COLOR[sec], label=sec,
        width=0.78, linewidth=0, zorder=2,
    )
    bottom += np.array(vals)

# Horizontal guide lines
for y in [25, 50, 75]:
    ax_a.axhline(y, color='#E0E0E0', lw=0.7, zorder=1)

ax_a.set_xlim(-0.6, len(CLUSTERS) - 0.4)
ax_a.set_ylim(0, 100)
ax_a.set_xticks(range(len(CLUSTERS)))
# Single-line labels with steeper rotation to avoid overlap
ax_a.set_xticklabels([f'{c} (n={totals[c]})' for c in CLUSTERS],
                     rotation=60, ha='right', fontsize=8.0)
ax_a.set_yticks([0, 25, 50, 75, 100])
ax_a.set_yticklabels(['0', '25', '50', '75', '100'], fontsize=10)
ax_a.set_xlabel('Tree-height genomic cluster', fontsize=12, labelpad=5)
ax_a.set_ylabel('Proportion (%)', fontsize=12, labelpad=5)
ax_a.spines['left'].set_color('#BBBBBB')
ax_a.spines['bottom'].set_color('#BBBBBB')
ax_a.tick_params(axis='both', color='#BBBBBB')

# Panel label A
ax_a.text(-0.09, 1.15, 'A', transform=ax_a.transAxes,
          fontsize=18, fontweight='bold', va='top', ha='right')

# ── Legend in the right strip ─────────────────────────────────────────────────
ax_a_leg.axis('off')
patches = [mpatches.Patch(facecolor=SEC_COLOR[s], label=s, linewidth=0)
           for s in SEC_ORDER]
leg = ax_a_leg.legend(
    handles=patches,
    title='Source', title_fontsize=11,
    fontsize=10.5,
    loc='upper left', bbox_to_anchor=(-0.15, 1.0),
    borderaxespad=0,
    frameon=True, framealpha=0.9, edgecolor='#CCCCCC',
    handlelength=1.2, handleheight=1.0, handletextpad=0.6,
)
leg.get_title().set_fontweight('bold')

# ══════════════════════════════════════════════════════════════════════════════
# PANEL B
# ══════════════════════════════════════════════════════════════════════════════
vmax = np.ceil(abs(resid_plot.values).max())  # e.g. 13
norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)

im = ax_b.imshow(
    resid_plot.values,
    aspect='auto',
    cmap='RdBu_r',
    norm=norm,
    interpolation='nearest',
)

# White grid lines between cells
ax_b.set_xticks(np.arange(-0.5, len(SEC_ORDER), 1), minor=True)
ax_b.set_yticks(np.arange(-0.5, len(CLUSTERS), 1), minor=True)
ax_b.grid(which='minor', color='white', linewidth=1.8, zorder=3)
ax_b.tick_params(which='minor', length=0)

# Cell value annotations
for i, cid in enumerate(CLUSTERS):
    for j, sec in enumerate(SEC_ORDER):
        v = resid_plot.loc[cid, sec] if cid in resid_plot.index else 0
        if np.isfinite(v):
            intensity = abs(v) / vmax
            txt_col = 'white' if intensity > 0.60 else '#1a1a1a'
            ax_b.text(
                j, i, f'{v:.1f}',
                ha='center', va='center',
                fontsize=8, color=txt_col, fontweight='bold',
                zorder=4,
            )

# X-axis: sector names, coloured
ax_b.set_xticks(range(len(SEC_ORDER)))
ax_b.set_xticklabels(SEC_ORDER, fontsize=11)
for tick, sec in zip(ax_b.get_xticklabels(), SEC_ORDER):
    tick.set_color(SEC_COLOR[sec])
    tick.set_fontweight('bold')
ax_b.xaxis.tick_top()
ax_b.xaxis.set_label_position('top')

# Y-axis: cluster names with correct isolate counts from S9
ax_b.set_yticks(range(len(CLUSTERS)))
ax_b.set_yticklabels([f'{c} (n={totals[c]})' for c in CLUSTERS], fontsize=9.5)
ax_b.tick_params(which='major', length=0)
ax_b.spines[:].set_visible(False)

# Panel label B
ax_b.text(-0.09, 1.06, 'B', transform=ax_b.transAxes,
          fontsize=18, fontweight='bold', va='top', ha='right')

# ── Colorbar in the right strip ───────────────────────────────────────────────
cbar = fig.colorbar(im, cax=ax_b_cb, orientation='vertical')
cbar.set_label('Standardized residual', fontsize=10, labelpad=8)
cbar.ax.tick_params(labelsize=8.5)
# Ticks at round numbers
tick_vals = np.arange(-12, 13, 3)
tick_vals = tick_vals[(tick_vals >= -vmax) & (tick_vals <= vmax)]
cbar.set_ticks(tick_vals)

# ── Save ───────────────────────────────────────────────────────────────────────
stem = FIG / 'figure2_source_ecology'
fig.savefig(f'{stem}.pdf', format='pdf', bbox_inches='tight', facecolor='white')
print(f'Saved: {stem}.pdf')
fig.savefig(f'{stem}.svg', format='svg', bbox_inches='tight', facecolor='white')
print(f'Saved: {stem}.svg')
fig.savefig(f'{stem}.png', format='png', dpi=600, bbox_inches='tight', facecolor='white')
print(f'Saved: {stem}.png')
plt.close()
print('Done.')
