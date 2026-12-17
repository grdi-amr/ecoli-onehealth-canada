"""
Shared AMR loader for One Health figures (n = 5,468).

    from onehealth_loaders import load_amr, has_gene, norm_gene
    iso = load_amr()   # one row per isolate: isolate_id, sector, source_set, genes

`genes` is a frozenset of NORMALISED gene names (lower-case, leading "bla"
stripped), so ResFinder "ctx-m-15" and RGI "CTX-M-15" are the same key.

Sources:
  Food / Animal / Environmental + ESBL/AMC human : ecoli_combined_amr_normalized.xlsx (ResFinder)
  CSNIP human (487)                              : human_cipars/output.json (MOB-RGI)
  FWSEC STEC human (56)                          : food_water_stec/results/<acc>/RGI
  Canward bloodstream human (133)                : PRJNA1303168/results/<SRR>/RGI

RGI filter: Perfect hits kept; Strict hits kept only at >= 90 % identity
(matches ResFinder default). Removes chromosomal E. coli ampC cross-hits
(CMY-181/189 at ~76 %).

STEC ID mapping: folders are named by accession (GCF_ for 11 complete refs,
SRR for drafts, some GCA_ = GCF_ twin). PRJNA287560_stec.txt (paper Table 1)
has the FWSEC ID in col 1 plus the accession on the same row.
"""
import json, os, re, collections
import pandas as pd

BASE            = os.environ.get("ECOLI_BASE", os.path.expanduser("~/ecoli_analysis"))
AMR_XLSX        = f"{BASE}/one_health_amr/ecoli_combined_amr_normalized.xlsx"
HUMAN_JSON      = f"{BASE}/human_cipars/output.json"
CSNIP_META      = f"{BASE}/human_cipars/human_csnip_metadata.csv"
META_CSV        = f"{BASE}/pyseer/publication_figures/supp_table_S1_metadata_5468.csv"
STEC_RESULTS    = f"{BASE}/food_water_stec/results"
STEC_MAP        = f"{BASE}/PRJNA287560_stec.txt"
CANWARD_RESULTS = f"{BASE}/PRJNA1303168/results"

SECTOR_ORDER = ["Human", "Food", "Animal", "Environmental"]
EXPECTED     = {"Human": 719, "Food": 2666, "Animal": 1660, "Environmental": 423}

MIN_ID   = 90.0
_ID_KEYS = ("perc_identity", "best_identities", "Best_Identities")
FILTER_STATS = {"kept_strict": 0, "dropped_low_id": 0, "no_id_field": 0}


def norm_gene(name):
    n = str(name).strip().lower()
    return re.sub(r"^bla", "", n)


def has_gene(genes, key):
    """Exact normalised name, allowing one trailing allele letter (tem-1 ~ tem-1b)."""
    pat = re.compile(re.escape(norm_gene(key)) + r"[a-z]?")
    return any(pat.fullmatch(g) for g in genes)


def keep_hit(cut, h):
    if cut == "Perfect":
        return True
    if cut != "Strict":
        return False
    for k in _ID_KEYS:
        if k in h:
            try:
                ok = float(h[k]) >= MIN_ID
            except (TypeError, ValueError):
                continue
            FILTER_STATS["kept_strict" if ok else "dropped_low_id"] += 1
            return ok
    FILTER_STATS["no_id_field"] += 1
    return True


def _rgi_json_genes(path):
    if not os.path.exists(path):
        return None
    with open(path) as f:
        d = json.load(f)
    genes = set()
    for orf in d.values():
        if not isinstance(orf, dict):
            continue
        for hit in orf.values():
            if isinstance(hit, dict) and keep_hit(hit.get("type_match"), hit):
                n = hit.get("ARO_name", "")
                if n:
                    genes.add(norm_gene(n))
    return genes


def _acc_keys(t):
    t = t.split(".")[0]
    keys = {t}
    if re.match(r"^GC[AF]_\d+$", t):
        keys |= {"GCA_" + t[4:], "GCF_" + t[4:]}
    return keys


def _build_accession_map(path, ids):
    m = {}
    with open(path) as f:
        for line in f:
            toks = [t.strip('"\'') for t in re.split(r"[\t,;\s]+", line.strip()) if t]
            hits = [t for t in toks if t in ids]
            if hits:
                for t in toks:
                    for k in _acc_keys(t):
                        m.setdefault(k, hits[0])
    return m


def _load_rgi_dir(results_dir, ids, id2sec, source_set, name_map=None, verbose=True):
    rows, skipped, no_rgi = [], [], []
    for s in sorted(os.listdir(results_dir)):
        if not os.path.isdir(os.path.join(results_dir, s)):
            continue
        mid = name_map.get(s.split(".")[0], s) if name_map else s
        if mid not in ids:
            skipped.append(s)
            continue
        g = _rgi_json_genes(os.path.join(results_dir, s, "RGI", "rgi_results.json"))
        if g is None:
            no_rgi.append(s)
            continue
        rows.append((mid, id2sec[mid], source_set, frozenset(g)))
    if verbose:
        print(f"  {source_set:14s}: {len(rows):5d} loaded | {len(skipped)} not in metadata "
              f"| {len(no_rgi)} missing RGI")
    return rows


def load_amr(verbose=True):
    meta   = pd.read_csv(META_CSV, dtype=str)
    ids    = set(meta["Isolate ID"])
    id2sec = meta.set_index("Isolate ID")["Sector"].to_dict()
    rows   = []
    if verbose:
        print(f"Metadata: {len(meta)} isolates\nLoading AMR sources …")

    # CSNIP
    with open(HUMAN_JSON) as f:
        human_raw = json.load(f)
    cm        = pd.read_csv(CSNIP_META, dtype=str)
    srr2nml   = cm.set_index("srr_run")["nmlpid"].to_dict()
    csnip_ids = set(cm["srr_run"].dropna()) | set(cm["nmlpid"].dropna())
    n0 = len(rows)
    for srr, data in human_raw.items():
        nml = srr2nml.get(srr)
        mid = srr if srr in ids else (nml if nml in ids else None)
        if mid is None:
            continue
        g = {norm_gene(h["best_hit_aro"]) for h in data.get("mob_rgi_results", [])
             if keep_hit(h.get("cut_off"), h)}
        rows.append((mid, id2sec[mid], "CSNIP_RGI", frozenset(g)))
    if verbose:
        print(f"  {'CSNIP_RGI':14s}: {len(rows) - n0:5d} loaded")

    # STEC + Canward
    stec_map = _build_accession_map(STEC_MAP, ids)
    rows += _load_rgi_dir(STEC_RESULTS, ids, id2sec, "STEC_RGI", stec_map, verbose)
    rows += _load_rgi_dir(CANWARD_RESULTS, ids, id2sec, "Canward_RGI", None, verbose)

    # ResFinder xlsx
    xl = pd.read_excel(AMR_XLSX, header=1)
    gcols = xl.columns[20:].tolist()
    xl = xl[xl["user_isolate_id"].isin(ids) & ~xl["user_isolate_id"].isin(csnip_ids)]
    mat = xl[gcols].apply(pd.to_numeric, errors="coerce").fillna(0).values > 0
    gnorm = [norm_gene(c) for c in gcols]
    n0 = len(rows)
    for iid, present in zip(xl["user_isolate_id"], mat):
        sec = id2sec[iid]
        if sec in SECTOR_ORDER:
            rows.append((iid, sec, "xlsx_ResFinder",
                         frozenset(g for g, p in zip(gnorm, present) if p)))
    if verbose:
        print(f"  {'xlsx_ResFinder':14s}: {len(rows) - n0:5d} loaded")

    iso = (pd.DataFrame(rows, columns=["isolate_id", "sector", "source_set", "genes"])
             .drop_duplicates("isolate_id", keep="first").reset_index(drop=True))

    if verbose:
        print(f"\nRGI identity filter (>= {MIN_ID:.0f}%): {FILTER_STATS}")
        print(f"\n{'Sector':15s}{'got':>8s}{'expected':>10s}")
    ok = True
    for s in SECTOR_ORDER:
        got = int((iso["sector"] == s).sum())
        ok &= got == EXPECTED[s]
        if verbose:
            print(f"{s:15s}{got:8d}{EXPECTED[s]:10d}{'' if got == EXPECTED[s] else '   <-- MISMATCH'}")
    if not ok:
        print("WARNING: sector totals differ from expected.")
    return iso


def prevalence(iso, match_fn):
    """match_fn(genes_set) -> bool. Returns {sector: pct}."""
    out = {}
    for s in SECTOR_ORDER:
        sub = iso.loc[iso["sector"] == s, "genes"]
        out[s] = 100.0 * sum(match_fn(g) for g in sub) / len(sub) if len(sub) else 0.0
    return out


def sector_counts(iso):
    return {s: int((iso["sector"] == s).sum()) for s in SECTOR_ORDER}


# ══════════════════════════════════════════════════════════════════════════════
# Shared helpers for plasmid / virulence loaders
# ══════════════════════════════════════════════════════════════════════════════
PLASMID_XLSX = f"{BASE}/one_health_amr/ecoli_combined_plasmid_amr_normalized.xlsx"
VIR_XLSX     = f"{BASE}/one_health_amr/ecoli_combined_virulence_normalized.xlsx"
CSNIP_MOB    = f"{BASE}/human_cipars/results/Mob_rgi_contig_results.csv"


def _meta():
    meta = pd.read_csv(META_CSV, dtype=str)
    return meta, set(meta["Isolate ID"]), meta.set_index("Isolate ID")["Sector"].to_dict()


def _csnip_ids(ids):
    """[(srr, metadata_id)] for CSNIP isolates in the 5,468 set, and all CSNIP IDs."""
    cm      = pd.read_csv(CSNIP_META, dtype=str)
    srr2nml = cm.set_index("srr_run")["nmlpid"].to_dict()
    with open(HUMAN_JSON) as f:
        srrs = list(json.load(f))
    pairs = []
    for srr in srrs:
        nml = srr2nml.get(srr)
        mid = srr if srr in ids else (nml if nml in ids else None)
        if mid:
            pairs.append((srr, mid))
    return pairs, set(cm["srr_run"].dropna()) | set(cm["nmlpid"].dropna())


def _sample_dirs(results_dir, ids, name_map=None):
    """Yield (folder, metadata_id) for result folders that belong to the 5,468 set."""
    for s in sorted(os.listdir(results_dir)):
        if not os.path.isdir(os.path.join(results_dir, s)):
            continue
        mid = name_map.get(s.split(".")[0], s) if name_map else s
        if mid in ids:
            yield s, mid


def _finish(rows, meta, label, verbose):
    iso = (pd.DataFrame(rows, columns=["isolate_id", "sector", "source_set", "genes"])
             .drop_duplicates("isolate_id", keep="first").reset_index(drop=True))
    iso = iso[iso["sector"].isin(SECTOR_ORDER)].reset_index(drop=True)
    if verbose:
        print(f"\n[{label}] isolates by source × sector:")
        print(pd.crosstab(iso["source_set"], iso["sector"], margins=True).to_string())
        print(f"\n{'Sector':15s}{'got':>8s}{'expected':>10s}")
        for s in SECTOR_ORDER:
            got = int((iso["sector"] == s).sum())
            print(f"{s:15s}{got:8d}{EXPECTED[s]:10d}"
                  f"{'' if got == EXPECTED[s] else '   <-- MISMATCH'}")
        miss = meta[~meta["Isolate ID"].isin(iso["isolate_id"])]
        if len(miss):
            print(f"  {len(miss)} metadata isolates not covered: "
                  f"{miss['Sector'].value_counts().to_dict()}  e.g. {miss['Isolate ID'].head(5).tolist()}")
    return iso


# ══════════════════════════════════════════════════════════════════════════════
# Plasmid replicons — StarAMR PlasmidFinder, isolate level, all plasmids
# ══════════════════════════════════════════════════════════════════════════════
#   Non-human + ESBL/AMC : xlsx 'plasmid_finder_replicons' (isolate-level StarAMR;
#                          same string repeated on every row → union per isolate)
#   CSNIP                : human_cipars/mik_out/Assembly/Annotation/StarAMR/<SRR>/
#   STEC SRR             : food_water_stec/mik_out/Assembly/Annotation/StarAMR/<SRR>/
#   STEC GCA/GCF (8)     : food_water_stec/results/<acc>/STARAMR/out/plasmidfinder.tsv
#   Canward              : PRJNA1303168/mik_out/Assembly/Annotation/StarAMR/<SRR>/
# Replicon names keep only the family: "IncFIB(AP001918)" → "IncFIB".
MIK_STARAMR = {
    "CSNIP":   f"{BASE}/human_cipars/mik_out/Assembly/Annotation/StarAMR",
    "STEC":    f"{BASE}/food_water_stec/mik_out/Assembly/Annotation/StarAMR",
    "Canward": f"{BASE}/PRJNA1303168/mik_out/Assembly/Annotation/StarAMR",
}

# PlasmidFinder canonical family names: strip allele suffix and normalise synonyms
_REP_ALIAS = {
    "IncI1":          "IncI1-I",
    "IncI-gamma/K1":  "IncI1-I",
    "IncI1-I(Alpha)": "IncI1-I",
    "IncA/C2":        "IncC",
    "IncA/C":         "IncC",
    "IncHI2A":        "IncHI2",
    "IncHI1A":        "IncHI1B",
    "IncL":           "IncL/M",
}


def split_reps(val):
    if pd.isna(val):
        return set()
    out = set()
    for r in re.split(r"[;,]", str(val)):
        r = r.strip().split("(")[0].strip()
        if r and r not in ("-", "nan", "None", "None found"):
            out.add(_REP_ALIAS.get(r, r))
    return out


def _pf_tsv_reps(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    if "Plasmid" not in df.columns:
        return set()
    reps = set()
    for v in df["Plasmid"].dropna():
        reps |= split_reps(v)
    return reps


def _mik_pf_file(root, sample):
    d = os.path.join(root, sample)
    if not os.path.isdir(d):
        return None
    hits = [f for f in os.listdir(d) if f.endswith(".plasmidfinder.staramr.annotation.tsv")]
    return os.path.join(d, hits[0]) if hits else None


def load_plasmids(verbose=True):
    meta, ids, id2sec = _meta()
    rows, missing = [], collections.Counter()

    # CSNIP: mikrokondo StarAMR; fall back to xlsx for any sample without a folder
    pairs, csnip_all = _csnip_ids(ids)
    pl_xlsx = pd.read_excel(PLASMID_XLSX, dtype={"isolate_id": str},
                            usecols=["isolate_id", "plasmid_finder_replicons"])
    pl_xlsx = pl_xlsx[pl_xlsx["isolate_id"].isin(ids)]
    xlsx_reps = {}
    for iid, g in pl_xlsx.groupby("isolate_id"):
        reps = set()
        for v in g["plasmid_finder_replicons"].dropna():
            reps |= split_reps(v)
        xlsx_reps[iid] = reps

    for srr, mid in pairs:
        p = _mik_pf_file(MIK_STARAMR["CSNIP"], srr)
        if p:
            rows.append((mid, id2sec[mid], "CSNIP_StarAMR", frozenset(_pf_tsv_reps(p))))
        elif mid in xlsx_reps:
            rows.append((mid, id2sec[mid], "CSNIP_xlsx_fallback", frozenset(xlsx_reps[mid])))
        else:
            missing["CSNIP_no_data"] += 1

    # STEC: mikrokondo for SRR samples, vmr STARAMR for GCA/GCF assemblies
    stec_map = _build_accession_map(STEC_MAP, ids)
    for s, mid in _sample_dirs(STEC_RESULTS, ids, stec_map):
        p = _mik_pf_file(MIK_STARAMR["STEC"], s)
        if p is None:
            p2 = os.path.join(STEC_RESULTS, s, "STARAMR", "out", "plasmidfinder.tsv")
            p = p2 if os.path.exists(p2) else None
        if p:
            rows.append((mid, id2sec[mid], "STEC_StarAMR", frozenset(_pf_tsv_reps(p))))
        else:
            missing["STEC"] += 1

    # Canward: mikrokondo folder name = SRR = metadata ID
    for s in sorted(os.listdir(MIK_STARAMR["Canward"])):
        if s not in ids:
            continue
        p = _mik_pf_file(MIK_STARAMR["Canward"], s)
        if p:
            rows.append((s, id2sec[s], "Canward_StarAMR", frozenset(_pf_tsv_reps(p))))
        else:
            missing["Canward"] += 1

    # Everyone else: xlsx isolate-level StarAMR replicons (already loaded above for fallback)
    for iid, reps in xlsx_reps.items():
        if iid in csnip_all:
            continue
        rows.append((iid, id2sec[iid], "xlsx_StarAMR", frozenset(reps)))

    if missing and verbose:
        print(f"  samples without a PlasmidFinder file: {dict(missing)}")
    return _finish(rows, meta, "PLASMIDS", verbose)


# ══════════════════════════════════════════════════════════════════════════════
# Virulence genes
# ══════════════════════════════════════════════════════════════════════════════
# The xlsx is the reference method. If it contains core VFDB genes (entA/fepA)
# it is VFDB-based, and STEC/Canward are read from ABRICATE VFDB; otherwise from
# VirulenceFinder data.json. CSNIP isolates missing from the xlsx fall back to the
# VFDB hits in output.json (VFDB mode only).

def _walk_genes(o):
    """Collect gene names from any VFDB/VirulenceFinder JSON-like structure.
    Handles:
      - CSNIP virulence_vf: list of {'vf_gene': 'iss', 'vf_protein_function': ...}
      - vmr VirulenceFinder data.json: nested dicts with 'virulence_gene' or 'name'
      - VFDB Abricate: list of dicts with 'gene' key (handled in caller)
    """
    out = set()
    def walk(x):
        if isinstance(x, dict):
            for k in ("vf_gene", "virulence_gene", "gene"):
                if isinstance(x.get(k), str) and x[k].strip():
                    out.add(x[k].strip().lower())
            if "ref_database" in x and isinstance(x.get("name"), str):
                out.add(x["name"].strip().lower())
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
    walk(o)
    return out


def _vf_json_genes(path):
    with open(path) as f:
        return _walk_genes(json.load(f))


def _vfdb_tsv_genes(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    col = [c for c in df.columns if c.strip("#").strip().upper() == "GENE"]
    return {g.lower() for g in df[col[0]].dropna()} if col else set()


def load_virulence(verbose=True):
    """
    The xlsx non-human rows are VFDB + VirulenceFinder combined; its human rows are
    VFDB only. So every human isolate with pipeline output gets VFDB ∪ VirulenceFinder:
      CSNIP   : xlsx ∪ output.json 'abricate' (VFDB) ∪ 'virulence_vf' (VirulenceFinder)
      STEC    : ABRICATE/amr.vfdb.results.tsv ∪ VIRULENCEFINDER/out/data.json
      Canward : same as STEC
    ESBL/AMC human (xlsx only) cannot be supplemented; reported separately.
    """
    meta, ids, id2sec = _meta()
    vr    = pd.read_excel(VIR_XLSX, header=1)
    gcols = list(vr.columns[25:])
    gl    = [str(c).strip().lower() for c in gcols]
    vr    = vr[vr["user_isolate_id"].isin(ids)]
    mat   = vr[gcols].apply(pd.to_numeric, errors="coerce").fillna(0).values > 0

    genes = {iid: {g for g, p in zip(gl, pres) if p}
             for iid, pres in zip(vr["user_isolate_id"], mat)}
    src   = {iid: "xlsx" for iid in genes}

    # CSNIP
    pairs, _ = _csnip_ids(ids)
    with open(HUMAN_JSON) as f:
        hj = json.load(f)
    for srr, mid in pairs:
        extra = _walk_genes(hj[srr].get("abricate", [])) | _walk_genes(hj[srr].get("virulence_vf", {}))
        genes.setdefault(mid, set()).update(extra)
        src[mid] = "CSNIP_VFDB+VF"

    # STEC + Canward
    stec_map = _build_accession_map(STEC_MAP, ids)
    for rdir, name, nmap in [(STEC_RESULTS, "STEC", stec_map), (CANWARD_RESULTS, "Canward", None)]:
        missing = collections.Counter()
        for s, mid in _sample_dirs(rdir, ids, nmap):
            g = set()
            p1 = os.path.join(rdir, s, "ABRICATE", "amr.vfdb.results.tsv")
            p2 = os.path.join(rdir, s, "VIRULENCEFINDER", "out", "data.json")
            if os.path.exists(p1):
                g |= _vfdb_tsv_genes(p1)
            else:
                missing["VFDB"] += 1
            if os.path.exists(p2):
                g |= _vf_json_genes(p2)
            else:
                missing["VirulenceFinder"] += 1
            genes.setdefault(mid, set()).update(g)
            src[mid] = f"{name}_VFDB+VF"
        if missing and verbose:
            print(f"  {name}: samples missing output → {dict(missing)}")

    rows = [(iid, id2sec[iid], src[iid], frozenset(g)) for iid, g in genes.items()]
    return _finish(rows, meta, "VIRULENCE", verbose)
