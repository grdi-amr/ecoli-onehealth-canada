#!/usr/bin/env python3
"""
Build itol_tree_height_tree.html — circular NJ tree with tree-height-derived
clusters (TC01–TC20).  Publication-quality version with SVG/PNG export.
"""
import os
import json, pathlib, pandas as pd

BASE         = pathlib.Path(os.environ.get("ECOLI_BASE", os.path.expanduser("~/ecoli_analysis")))
TREE_JSON    = BASE / "tree_height_clusters/tree_data_5468.json"
CLUSTERS_TSV = BASE / "tree_height_clusters/cluster_assignments.tsv"
META_CSV     = BASE / "pyseer/publication_figures/supp_table_S1_metadata_5468.csv"
OUTPUT_HTML  = BASE / "tree_height_clusters/itol_tree_height_tree.html"

# ── 1. Load tree ──────────────────────────────────────────────────────────────
tree = json.load(open(TREE_JSON))

# ── 1b. Patch sector codes from S1 metadata ───────────────────────────────────
# tree_data_5468.json was built with correct sectors but patch again for safety.
# CSNIP (SRR* IDs, 495) and STEC (SRR7947*/GCA*/GCF*, 56) leaves are not in
# the NML-ID-keyed metadata CSV — they are left untouched (already set correctly).
_meta    = pd.read_csv(META_CSV)
_id2sec  = _meta.set_index('Isolate ID')['Sector'].to_dict()
_CODE    = {'Human': 'H', 'Food': 'F', 'Animal': 'A', 'Environmental': 'E'}

def _patch_sectors(node):
    if 'n' in node:
        corrected = _id2sec.get(node['n'])
        if corrected:
            node['s'] = _CODE[corrected]
    for child in node.get('c', []):
        _patch_sectors(child)

_patch_sectors(tree)

# Verify patched counts
from collections import Counter
def _leaves(node, acc=[]):
    if 'n' in node: acc.append(node)
    for c in node.get('c',[]): _leaves(c, acc)
    return acc
_sec_counts = Counter(l['s'] for l in _leaves(tree))
print(f"Patched sector codes: {dict(_sec_counts)}")

def count_leaves(node):
    if "n" in node: return 1
    return sum(count_leaves(c) for c in node.get("c", []))

# (moved below section 2b - needs isolate_to_cluster)
# ── 2. Build isolate → cluster map ───────────────────────────────────────────
df = pd.read_csv(CLUSTERS_TSV, sep='\t')
isolate_to_cluster = dict(zip(df['isolate_id'].astype(str), df['tree_cluster_id'].astype(str)))
n_isolates   = len(isolate_to_cluster)
cluster_ids  = sorted(df['tree_cluster_id'].unique().tolist())
n_clusters   = len(cluster_ids)
print(f"Clusters: {n_clusters}, isolates assigned: {n_isolates}")


# --- 2b. Annotate nodes with cluster (pure clades only) ---------------------
# All 20 tree-height clusters are monophyletic (verified with
# check_tree_cluster_fit.py: clade_size == n, 0 intruders, for every cluster),
# so a node gets a cluster id only when every leaf beneath it belongs to that
# one cluster. Nodes on the backbone above the cluster roots get None and stay
# grey in the figure.
_n_tagged = [0]
def _annot_cluster(node):
    if 'n' in node:
        c = isolate_to_cluster.get(str(node['n']))
        node['k'] = c
        if c:
            _n_tagged[0] += 1
        return {c}
    kids = set()
    for ch in node.get('c', []):
        kids |= _annot_cluster(ch)
    node['k'] = next(iter(kids)) if len(kids) == 1 else None
    return kids

_annot_cluster(tree)
print(f"Annotated tree nodes with cluster ids ({_n_tagged[0]} leaves tagged)")

tree_json_str = json.dumps(tree, separators=(",", ":"))

# ── 3. Colour palette ────────────────────────────────────────────────────────
# Okabe-Ito for the clusters large enough to be interpreted individually;
# a single neutral grey for the rest. The previous palette was matplotlib
# tab20: ten hues each paired with a pale variant, so TC08/TC18 were both grey
# and TC01/TC12 both blue, which made the 20-entry legend unreadable at print
# size and gave no usable colour to the twelve clusters with <20 isolates.
PALETTE = [
    "#0072B2",  # blue
    "#E69F00",  # orange
    "#009E73",  # bluish green
    "#D55E00",  # vermillion
    "#CC79A7",  # reddish purple
    "#56B4E9",  # sky blue
    "#F0E442",  # yellow
    "#8C564B",  # brown
    "#332288",  # indigo     (Tol)
    "#44AA99",  # teal       (Tol)
    "#882255",  # wine       (Tol)
    "#999933",  # olive      (Tol)
    "#AA4499",  # purple     (Tol)
]
SMALL_CLUSTER_GREY = "#BBBBBB"
MIN_CLUSTER_SIZE   = 10

_cluster_sizes = df['tree_cluster_id'].astype(str).value_counts().to_dict()
color_for = {}
_pi = 0
for cid in cluster_ids:
    if _cluster_sizes.get(cid, 0) >= MIN_CLUSTER_SIZE and _pi < len(PALETTE):
        color_for[cid] = PALETTE[_pi]
        _pi += 1
    else:
        color_for[cid] = SMALL_CLUSTER_GREY
print(f"Palette: {_pi} clusters coloured (>= {MIN_CLUSTER_SIZE} isolates), "
      f"{len(cluster_ids) - _pi} shown in grey")


cluster_map_js   = "{" + ",".join(f'"{k}":"{v}"' for k,v in isolate_to_cluster.items()) + "}"
# --- legend: one grey entry for the small clusters --------------------------
_tc_coloured = [c for c in cluster_ids if color_for[c] != SMALL_CLUSTER_GREY]
_tc_grey     = [c for c in cluster_ids if color_for[c] == SMALL_CLUSTER_GREY]

color_for_legend = dict(color_for)
if len(_tc_grey) > 1:
    _grey_label = f"{_tc_grey[0]}\u2013{_tc_grey[-1]}"      # en dash
    tc_legend_ids = _tc_coloured + [_grey_label]
    color_for_legend[_grey_label] = SMALL_CLUSTER_GREY
else:
    tc_legend_ids = list(cluster_ids)

_grey_note = ""
if _tc_grey:
    _grey_span = _tc_grey[0] if len(_tc_grey) == 1 else f"{_tc_grey[0]}-{_tc_grey[-1]}"
    _grey_note = f"Grey: {_grey_span}"
    if all(_cluster_sizes[c] < MIN_CLUSTER_SIZE for c in _tc_grey):
        _grey_note += f" (&lt;{MIN_CLUSTER_SIZE} isolates each)"

tc_legend_js = "[" + ",".join(f'"{c}"' for c in tc_legend_ids) + "]"
print(f"Legend: {len(_tc_coloured)} coloured clusters"
      + (f" + 1 grey entry for {_tc_grey[0]}-{_tc_grey[-1]}" if len(_tc_grey) > 1 else ""))

cluster_color_js = "{" + ",".join(f'"{cid}":"{col}"' for cid,col in color_for_legend.items()) + "}"
cluster_label_js = "{" + ",".join(f'"{cid}":"{cid}"' for cid in cluster_ids) + "}"


# --- phylogroups (Clermont, via EzClermont) ---------------------------------
PHYLO_TSV = BASE / "phylogroups" / "phylo_phylogroups.tsv"
if not PHYLO_TSV.exists():
    raise SystemExit(
        f"phylogroup table not found: {PHYLO_TSV}\n"
        "Run 07_phylogroups/run_ezclermont.sh and collect_phylogroups.py first."
    )

_phy_df = pd.read_csv(PHYLO_TSV, sep="\t", dtype=str)
phylo_for = dict(zip(_phy_df["isolate_id"].astype(str),
                     _phy_df["phylogroup"].astype(str)))
print(f"Phylogroups: {len(phylo_for)} isolates, "
      f"{len(set(phylo_for.values()))} distinct groups")

PHYLO_PALETTE = {
    "A":               "#4477AA",
    "B1":              "#EE6677",
    "B2":              "#228833",
    "C":               "#CCBB44",
    "D":               "#66CCEE",
    "E":               "#AA3377",
    "F":               "#EE8866",
    "G":               "#BBCC33",
    "U":               "#DDDDDD",
    "U/cryptic":       "#999999",
    "cryptic":         "#555555",
    "EC_control_fail": "#000000",
}
_PHY_ORDER = list(PHYLO_PALETTE)
phylo_ids = sorted(set(phylo_for.values()),
                   key=lambda g: (_PHY_ORDER.index(g)
                                  if g in _PHY_ORDER else len(_PHY_ORDER), g))
phylo_color = {g: PHYLO_PALETTE.get(g, "#cccccc") for g in phylo_ids}

phylo_map_js   = "{" + ",".join(f'"{k}":"{v}"' for k, v in phylo_for.items()) + "}"
phylo_color_js = "{" + ",".join(f'"{g}":"{c}"' for g, c in phylo_color.items()) + "}"
_PHY_LEGEND_OMIT = {"U/cryptic", "EC_control_fail"}  # 2 and 1 isolates
phylo_ids_js   = "[" + ",".join(f'"{g}"' for g in phylo_ids
                                if g not in _PHY_LEGEND_OMIT) + "]"

html = f"""\
<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>E. coli One Health – Tree-Height Clusters</title>
<script src="https://d3js.org/d3.v7.min.js"></script>
<style>
/* ── Base ── */
* {{ box-sizing: border-box; margin: 0; padding: 0; }}
body {{
  background: #fff;
  font-family: Arial, Helvetica, sans-serif;
  display: flex; flex-direction: column; align-items: center;
  min-height: 100vh;
}}

/* ── SVG canvas — fills window; slightly taller to hold inline legend ── */
#chart {{
  display: block;
  /* viewBox is 1000×1130; maintain that aspect ratio */
  width:  min(100vw, calc(100vh * 1000 / 1130));
  aspect-ratio: 1000 / 1130;
  cursor: default;
}}

/* ── Branches ── */
.link {{ fill: none; }}
.link.dimmed {{ opacity: 0.05; }}

/* ── Hit targets ── */
.tip-dot {{ stroke: none; cursor: pointer; }}
.tip-dot.dimmed {{ opacity: 0.06; }}
.tip-ring {{ fill: transparent; cursor: pointer; }}
.tip-ring.dimmed {{ opacity: 0.06; }}
.ring-visible-group.dimmed {{ opacity: 0.08; }}

/* ── Tooltip ── */
#tooltip {{
  position: fixed; pointer-events: none;
  background: rgba(255,255,255,0.97); border: 1px solid #bbb;
  border-radius: 4px; padding: 8px 12px; font-size: 11px;
  max-width: 240px; box-shadow: 0 2px 8px rgba(0,0,0,0.15);
  display: none; z-index: 100; line-height: 1.6;
}}
#tooltip h3 {{ font-size: 12px; margin-bottom: 4px; color: #111; }}
#tooltip .row {{ display: flex; gap: 6px; margin: 1px 0; }}
#tooltip .sw {{ display: inline-block; width: 8px; height: 8px; border-radius: 2px; flex-shrink: 0; margin-top: 3px; }}
#tooltip .divider {{ border-top: 1px solid #eee; margin: 3px 0; }}

/* ── Title block ── */
#title-block {{
  font-size: 12px; color: #555; text-align: center;
  padding: 10px 20px 4px;
}}
#title-block strong {{ font-size: 18px; color: #111; display: block; margin-bottom: 3px; }}
#hint {{ font-size: 10px; color: #bbb; margin-top: 2px; }}
.pub-mode #hint {{ display: none; }}

/* ── Export / toggle bar ── */
#ctrl-bar {{
  display: flex; gap: 8px; padding: 5px 0 4px;
  flex-wrap: wrap; justify-content: center;
}}
#ctrl-bar button {{
  font-size: 10px; font-family: Arial, Helvetica, sans-serif;
  padding: 3px 11px; border: 1px solid #ccc; border-radius: 3px;
  background: #f8f8f8; cursor: pointer; color: #333;
}}
#ctrl-bar button:hover {{ background: #e4e4e4; }}
#pub-toggle {{ border-color: #4e79a7 !important; color: #4e79a7 !important; background: #eef3f9 !important; }}

/* ── Legend — horizontal strip below tree ── */
#legend {{
  display: flex; flex-direction: row; flex-wrap: wrap;
  gap: 14px; align-items: flex-start; justify-content: center;
  padding: 8px 20px 12px; font-size: 10px;
  border-top: 1px solid #eee; width: 100%;
  max-width: 900px;
}}
#legend .leg-section {{ display: flex; flex-direction: column; gap: 1px; }}
#legend .leg-section h4 {{
  font-size: 9px; text-transform: uppercase; letter-spacing: 0.6px;
  color: #999; margin-bottom: 3px;
}}
#legend .clu-grid {{
  display: grid;
  grid-template-columns: repeat(5, auto);
  gap: 1px 10px;
}}
.leg-row {{ display: flex; align-items: center; gap: 4px; white-space: nowrap; }}
.leg-sw {{ display: inline-block; width: 10px; height: 10px; border-radius: 2px; flex-shrink: 0; }}

/* ── Publication-mode legend overrides ── */
.pub-mode #legend {{
  gap: 0; padding: 6px 0 10px; border-top: none;
  flex-direction: column; align-items: center;
}}
.pub-mode #legend .leg-src-section {{
  display: flex; flex-direction: column; align-items: center; gap: 2px;
}}
.pub-mode #legend .leg-src-section h4 {{
  font-size: 11px; font-weight: bold; text-transform: none;
  letter-spacing: 0; color: #111; margin-bottom: 4px;
}}
.pub-mode #legend .src-row-list {{
  display: flex; flex-direction: row; gap: 12px; flex-wrap: wrap;
  justify-content: center;
}}
.pub-mode #legend .leg-row {{ font-size: 10px; color: #111; gap: 5px; }}
.pub-mode #legend .leg-sw {{ width: 11px; height: 11px; border-radius: 2px; }}
.pub-mode .clu-legend-section {{ display: block; }}

/* ── Ring labels ── */
#ring-labels text {{ font-size: 7px; fill: #bbb; }}
</style>
</head>
<body>
<div id="title-block">
  <strong>E. coli One Health – Tree-Height Clusters</strong>
  5,468 isolates (4,749 non-human + 719 human) &middot; NJ tree from Bifrost unitig distances &middot; tree-height k&thinsp;=&thinsp;{n_clusters} clusters
  <br><span id="hint">Hover tip for details &middot; Click to highlight clade</span>
</div>
<div id="ctrl-bar">
  <button onclick="exportSVG()">&#8615; SVG</button>
  <button onclick="exportPNG(300)">&#8615; PNG 300 dpi</button>
  <button onclick="exportPNG(600)">&#8615; PNG 600 dpi</button>
  <button id="pub-toggle" onclick="togglePubMode()">Publication mode: ON</button>
</div>
<svg id="chart" viewBox="0 0 1000 1130" preserveAspectRatio="xMidYMid meet"></svg>
<div id="legend"></div>
<div id="tooltip"></div>

<script>
// ── PUBLICATION MODE ──────────────────────────────────────────────────────────
// true  → thicker branches, no hover hints, publication styling
// false → lighter interactive styling
const PUBLICATION_MODE = true;

// ── DATA ─────────────────────────────────────────────────────────────────────
const CLUSTER_MAP = {cluster_map_js};
const CLU_COLOR   = {cluster_color_js};
const CLU_LABEL   = {cluster_label_js};

const PHYLO_MAP   = {phylo_map_js};
const PHYLO_COLOR = {phylo_color_js};
const SRC_COLOR = {{F:"#E69F00",A:"#009E73",E:"#56B4E9",H:"#0072B2","?":"#cccccc"}};
const SRC_LABEL = {{F:"Food",A:"Animal",E:"Environmental",H:"Human","?":"Unknown"}};

// ── LAYOUT (logical 1000×1000 canvas; CSS scales it) ─────────────────────────
const W = 1000, H = 1000, CX = 500, CY = 500;
// Tree radius + two annotation rings occupy ~87% of half-canvas (435/500)
const R_TREE = 378;   // NJ tree leaves reach here
const R_SRC  = 390;   // source ring inner edge      (12 px)
const R_PHY  = 404;   // phylogroup ring inner edge  (12 px)
const R_CLU  = 418;   // cluster ring inner edge     (16 px)
const R_LBL  = 436;   // cluster ring outer edge

const svg = d3.select("#chart");
const g   = svg.append("g").attr("transform", `translate(${{CX}},${{CY}})`);

// ── TREE ─────────────────────────────────────────────────────────────────────
const TREE = {tree_json_str};

function toHierarchy(node) {{
  if (node.n !== undefined) {{
    return {{ name: node.n, n: node.n, branchLength: node.l,
              s: node.s, r: node.r, t: node.t, k: node.k,
              "1": node["1"], "2": node["2"] }};
  }}
  return {{ name: "", branchLength: node.l, k: node.k, children: (node.c || []).map(toHierarchy) }};
}}

const root = d3.hierarchy(toHierarchy(TREE));
d3.cluster().size([2 * Math.PI, R_TREE]).separation(() => 1)(root);
root.each(d => {{
  d.px = Math.sin(d.x) * d.y;
  d.py = -Math.cos(d.x) * d.y;
}});

// ── DRAW BRANCHES ─────────────────────────────────────────────────────────────
// Styles are set as SVG presentation attributes (not CSS classes) so they
// are preserved verbatim when the SVG is serialized for export.
const linkGen = d3.linkRadial().angle(d => d.x).radius(d => d.y);
g.append("g").attr("class","links")
  .selectAll("path").data(root.links()).join("path")
    .attr("class","link").attr("d", linkGen)
    .attr("fill","none")
    .attr("stroke", d => CLU_COLOR[d.target.data.k] || "#c0c0c0")
    .attr("stroke-width", d => d.target.data.k ? "1.2" : "0.3")
    .attr("stroke-opacity", d => d.target.data.k ? "1.0" : "0.35");

const leaves   = root.leaves();
const tipAngle = (2 * Math.PI) / leaves.length;
const GAP      = 0.002;
const halfSpan = tipAngle / 2;

// ── ARC HELPERS ───────────────────────────────────────────────────────────────
function arcPath(ri, ro, midAngle, span) {{
  return d3.arc()({{ innerRadius: ri, outerRadius: ro,
    startAngle: midAngle - span + GAP/2, endAngle: midAngle + span - GAP/2 }});
}}

function runsOf(arr, keyFn) {{
  const runs = [];
  if (!arr.length) return runs;
  let runKey = keyFn(arr[0]);
  let runStart = arr[0].x - halfSpan;
  let runLeaves = [arr[0]];
  for (let i = 1; i < arr.length; i++) {{
    const k = keyFn(arr[i]);
    if (k !== runKey) {{
      runs.push({{ val: runKey, sa: runStart, ea: arr[i-1].x + halfSpan, leaves: runLeaves }});
      runKey = k; runStart = arr[i].x - halfSpan; runLeaves = [arr[i]];
    }} else {{ runLeaves.push(arr[i]); }}
  }}
  runs.push({{ val: runKey, sa: runStart, ea: arr[arr.length-1].x + halfSpan, leaves: runLeaves }});
  return runs;
}}

function drawRingRuns(parentG, cssClass, ri, ro, arr, keyFn, colorFn) {{
  const runs = runsOf(arr, keyFn);
  parentG.append("g").attr("class", cssClass + "-visible ring-visible-group")
    .selectAll("path").data(runs).join("path")
      .attr("d", d => d3.arc()({{ innerRadius: ri, outerRadius: ro,
        startAngle: d.sa + GAP/2, endAngle: d.ea - GAP/2 }}))
      .attr("fill", d => colorFn(d.val)).attr("stroke","none");
}}

// ── SOURCE RING (inner) ────────────────────────────────────────────────────────
drawRingRuns(g, "src-ring", R_SRC, R_PHY - 2, leaves, d => d.data.s, s => SRC_COLOR[s] || "#ccc");
g.append("g").attr("class","src-ring-events")
  .selectAll("path").data(leaves).join("path")
    .attr("class", d => `tip-ring tip-src tip-${{d.data.n}}`)
    .attr("d", d => arcPath(R_SRC, R_PHY - 2, d.x, halfSpan))
    .attr("fill","transparent").attr("stroke","none")
    .on("mousemove", (e,d) => showTip(e, d.data))
    .on("mouseleave", hideTip)
    .on("click", (e,d) => highlightClade(d));

// --- PHYLOGROUP RING (middle, Clermont) ------------------------------------
drawRingRuns(g, "phy-ring", R_PHY, R_CLU - 2, leaves,
  d => PHYLO_MAP[d.data.n] || "__none__",
  p => p === "__none__" ? "#e8e8e8" : (PHYLO_COLOR[p] || "#cccccc"));
g.append("g").attr("class","phy-ring-events")
  .selectAll("path").data(leaves).join("path")
    .attr("class", d => `tip-ring tip-phy tip-${{d.data.n}}`)
    .attr("d", d => arcPath(R_PHY, R_CLU - 2, d.x, halfSpan))
    .attr("fill","transparent").attr("stroke","none")
    .on("mousemove", (e,d) => showTip(e, d.data))
    .on("mouseleave", hideTip)
    .on("click", (e,d) => highlightClade(d));

// ── CLUSTER RING (outer, TC01–TC20) ───────────────────────────────────────────
drawRingRuns(g, "clu-ring", R_CLU, R_LBL - 2, leaves,
  d => CLUSTER_MAP[d.data.n] || "__none__",
  c => c === "__none__" ? "#e8e8e8" : CLU_COLOR[c]);
g.append("g").attr("class","clu-ring-events")
  .selectAll("path").data(leaves).join("path")
    .attr("class", d => `tip-ring tip-clu tip-${{d.data.n}}`)
    .attr("d", d => arcPath(R_CLU, R_LBL - 2, d.x, halfSpan))
    .attr("fill","transparent").attr("stroke","none")
    .on("mousemove", (e,d) => showTip(e, d.data))
    .on("mouseleave", hideTip)
    .on("click", (e,d) => highlightClade(d));

// Ring label group kept for structure; track title suppressed per publication requirements
const rlg = svg.append("g").attr("id","ring-labels");

// ── CLADE HIGHLIGHT ───────────────────────────────────────────────────────────
let activeNode = null;
function getDescendantLeaves(node) {{
  if (!node.children) return new Set([node.data.n]);
  const s = new Set();
  node.eachBefore(d => {{ if (!d.children) s.add(d.data.n); }});
  return s;
}}
function highlightClade(leafNode) {{
  if (activeNode === leafNode) {{
    activeNode = null;
    g.selectAll(".link,.tip-ring,.ring-visible-group").classed("dimmed", false);
    return;
  }}
  activeNode = leafNode;
  let anc = leafNode;
  while (anc.parent && anc.leaves().length < leaves.length * 0.03) anc = anc.parent;
  const keep = getDescendantLeaves(anc);
  const cladeNodes = new Set(anc.descendants());
  g.selectAll(".link").classed("dimmed", d => !cladeNodes.has(d.target));
  g.selectAll(".tip-ring").classed("dimmed", d => !keep.has(d.data.n));
  g.selectAll(".ring-visible-group").classed("dimmed", true);
}}

// ── TOOLTIP ───────────────────────────────────────────────────────────────────
const tip = document.getElementById("tooltip");
function showTip(event, d) {{
  const cid  = CLUSTER_MAP[d.n] || "—";
  const cCol = CLUSTER_MAP[d.n] ? CLU_COLOR[CLUSTER_MAP[d.n]] : "#ccc";
  const phy  = PHYLO_MAP[d.n] || "—";
  const pCol = PHYLO_MAP[d.n] ? (PHYLO_COLOR[PHYLO_MAP[d.n]] || "#ccc") : "#ccc";
  const src  = SRC_LABEL[d.s] || d.s;
  const st   = d.t === "Ot" ? "Other ST" : d.t === "Un" ? "Unknown ST" : d.t;
  tip.innerHTML = `
    <h3>${{d.n || "—"}}</h3>
    <div class="divider"></div>
    <div class="row"><span class="sw" style="background:${{SRC_COLOR[d.s]||'#ccc'}}"></span><span>${{src}}</span></div>
    <div class="row"><span class="sw" style="background:${{cCol}}"></span><span>${{cid}}</span></div>
    <div class="row"><span class="sw" style="background:${{pCol}}"></span><span>${{phy}}</span></div>
    <div class="row"><span style="color:#888;font-size:10px">ST: ${{st}}</span></div>
  `;
  tip.style.display = "block";
  posTip(event);
}}
function posTip(e) {{
  let tx = e.clientX + 14, ty = e.clientY + 14;
  if (tx + 270 > innerWidth)  tx = e.clientX - 270 - 14;
  if (ty + 160 > innerHeight) ty = e.clientY - 160 - 14;
  tip.style.left = tx + "px"; tip.style.top = ty + "px";
}}
function hideTip() {{ tip.style.display = "none"; }}
svg.on("mousemove", e => {{ if (tip.style.display !== "none") posTip(e); }});

// ── HTML LEGEND (interactive mode only) ──────────────────────────────────────
const leg  = document.getElementById("legend");
const clus  = {json.dumps(tc_legend_ids)};
const srcRows = Object.entries(SRC_LABEL)
  .filter(([k]) => k !== "?")
  .map(([k, v]) =>
    `<div class="leg-row"><span class="leg-sw" style="background:${{SRC_COLOR[k]}}"></span><span>${{v}}</span></div>`)
  .join("");

const cluRows = clus.map(cid =>
  `<div class="leg-row"><span class="leg-sw" style="background:${{CLU_COLOR[cid]}}"></span><span>${{cid}}</span></div>`)
  .join("");

leg.innerHTML = `
  <div class="leg-section leg-src-section">
    <h4>Source</h4>
    <div class="src-row-list">${{srcRows}}</div>
  </div>
  <div class="leg-section clu-legend-section">
    <h4>Cluster (tree-height k&thinsp;=&thinsp;{n_clusters})</h4>
    <div class="clu-grid">${{cluRows}}</div>
    <div style="margin-top:4px;color:#bbb;font-size:9px">{_grey_note}</div>
  </div>
`;

// ── SVG LEGEND (embedded inside SVG — travels with every export) ──────────────
// Drawn once; shown/hidden via the SVG 'display' attribute, not CSS,
// so it survives being cloned into an export context without the body class.
const PUB_SOURCES = [["H","Human"],["A","Animal"],["F","Food"],["E","Environmental"]];
const SW = 11, TX_GAP = 5, ITEM_GAP = 20;
// Approximate rendered widths (swatch + gap + label) at 10 px Arial
const approxW = {{H: 11+5+46, A: 11+5+43, F: 11+5+30, E: 11+5+90}};
const totalItemW = PUB_SOURCES.reduce((s,[k]) => s + approxW[k], 0)
                 + (PUB_SOURCES.length - 1) * ITEM_GAP;

// width of one legend item, calibrated against the Source row's approxW
const ITEM_GAP_SM = 16;
const estW = t => SW + TX_GAP + Math.round(String(t).length * 6.4) + 6;
const packStart = (items, gap) =>
  CX - (items.reduce((s, t) => s + estW(t), 0) + (items.length - 1) * gap) / 2;
const svgLegG = svg.append("g").attr("id","svg-legend").attr("display","none");

svgLegG.append("text")
  .attr("x", CX).attr("y", 957)
  .attr("text-anchor","middle")
  .attr("font-family","Arial, Helvetica, sans-serif")
  .attr("font-size","11").attr("font-weight","bold")
  .attr("fill","#111").text("Source");

let ix = CX - totalItemW / 2;
PUB_SOURCES.forEach(([k, v]) => {{
  const ig = svgLegG.append("g").attr("transform", `translate(${{ix}}, 973)`);
  ig.append("rect").attr("width", SW).attr("height", SW).attr("rx", 2)
    .attr("fill", SRC_COLOR[k]);
  ig.append("text")
    .attr("x", SW + TX_GAP).attr("y", SW - 1)
    .attr("font-family","Arial, Helvetica, sans-serif")
    .attr("font-size","10").attr("fill","#111").text(v);
  ix += approxW[k] + ITEM_GAP;
}});








// TC CLUSTER LEGEND (below Source legend)
const TC_IDS = {tc_legend_js};
const TC_COL_COUNT = 14;
const TC_ITEM_W = 58;
const TC_ROW_Y = 1045;

svgLegG.append("text")
  .attr("x", CX)
  .attr("y", TC_ROW_Y)
  .attr("text-anchor","middle")
  .attr("font-family","Arial, Helvetica, sans-serif")
  .attr("font-size","11").attr("font-weight","bold")
  .attr("fill","#111").text("Cluster");

TC_IDS.forEach((cid, i) => {{
  const row = Math.floor(i / TC_COL_COUNT);
  const col = i % TC_COL_COUNT;
  const tx = CX - (TC_COL_COUNT * TC_ITEM_W) / 2 + col * TC_ITEM_W;
  const ty = TC_ROW_Y + 14 + row * 18;
  const tg = svgLegG.append("g").attr("transform", `translate(${{tx}},${{ty}})`);
  tg.append("rect").attr("width", SW).attr("height", SW).attr("rx", 2)
    .attr("fill", CLU_COLOR[cid] || "#ccc");
  tg.append("text")
    .attr("x", SW + TX_GAP).attr("y", SW - 1)
    .attr("font-family","Arial, Helvetica, sans-serif")
    .attr("font-size","10").attr("fill","#111").text(cid);
}});


// --- PHYLOGROUP LEGEND (below the cluster legend) --------------------------
const PHY_IDS = {phylo_ids_js};
const PHY_ITEM_W  = 58;
const PHY_COL_CNT = 10;
const PHY_ROW_Y   = 1001;

svgLegG.append("text")
  .attr("x", CX)
  .attr("y", PHY_ROW_Y)
  .attr("text-anchor","middle")
  .attr("font-family","Arial, Helvetica, sans-serif")
  .attr("font-size","11").attr("font-weight","bold")
  .attr("fill","#111").text("Phylogroup");

let phx = packStart(PHY_IDS, ITEM_GAP_SM);
PHY_IDS.forEach(pid => {{
  const pg = svgLegG.append("g")
    .attr("transform", `translate(${{phx}},${{PHY_ROW_Y + 16}})`);
  pg.append("rect").attr("width", SW).attr("height", SW).attr("rx", 2)
    .attr("fill", PHYLO_COLOR[pid] || "#ccc");
  pg.append("text")
    .attr("x", SW + TX_GAP).attr("y", SW - 1)
    .attr("font-family","Arial, Helvetica, sans-serif")
    .attr("font-size","10").attr("fill","#111").text(pid);
  phx += estW(pid) + ITEM_GAP_SM;
}});
// ── LEGEND VISIBILITY (controls both HTML legend and SVG legend) ──────────────
function updateLegendVisibility() {{
  const pubOn = document.body.classList.contains("pub-mode");
  leg.style.display = "flex";
  svgLegG.attr("display", pubOn ? "block" : "none");
}}

// ── SVG EXPORT ────────────────────────────────────────────────────────────────
function exportSVG() {{
  const svgEl = document.getElementById("chart");
  const clone = svgEl.cloneNode(true);
  clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  const blob = new Blob([new XMLSerializer().serializeToString(clone)],
    {{ type: "image/svg+xml;charset=utf-8" }});
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = "ecoli_one_health_tree.svg";
  a.click();
  URL.revokeObjectURL(a.href);
}}

// ── PNG EXPORT (rasterise SVG via canvas) ─────────────────────────────────────
// viewBox is 1000×1130; scale to requested dpi (baseline 96 dpi)
const VB_W = 1000, VB_H = 1130;
function exportPNG(dpi = 300) {{
  const scale = dpi / 96;
  const pw = Math.round(VB_W * scale), ph = Math.round(VB_H * scale);

  const svgEl = document.getElementById("chart");
  const clone = svgEl.cloneNode(true);
  clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  clone.setAttribute("width",  pw);
  clone.setAttribute("height", ph);

  const svgStr = new XMLSerializer().serializeToString(clone);
  const blob   = new Blob([svgStr], {{ type: "image/svg+xml;charset=utf-8" }});
  const url    = URL.createObjectURL(blob);
  const img    = new Image();
  img.onload = () => {{
    const canvas = document.createElement("canvas");
    canvas.width = pw; canvas.height = ph;
    const ctx = canvas.getContext("2d");
    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, pw, ph);
    ctx.drawImage(img, 0, 0, pw, ph);
    const a = document.createElement("a");
    a.href     = canvas.toDataURL("image/png");
    a.download = `ecoli_one_health_tree_${{dpi}}dpi.png`;
    a.click();
    URL.revokeObjectURL(url);
  }};
  img.src = url;
}}

// ── PUBLICATION MODE TOGGLE ───────────────────────────────────────────────────
function togglePubMode() {{
  const on = document.body.classList.toggle("pub-mode");
  document.getElementById("pub-toggle").textContent =
    "Publication mode: " + (on ? "ON" : "OFF");
  updateLegendVisibility();
}}

// Apply initial mode
if (PUBLICATION_MODE) document.body.classList.add("pub-mode");
document.getElementById("pub-toggle").textContent =
  "Publication mode: " + (PUBLICATION_MODE ? "ON" : "OFF");
updateLegendVisibility();
</script>
</body>
</html>"""

OUTPUT_HTML.write_text(html, encoding="utf-8")
print(f"Written {OUTPUT_HTML}  ({OUTPUT_HTML.stat().st_size // 1024} KB, {n_isolates:,} isolates, {n_clusters} clusters)")
