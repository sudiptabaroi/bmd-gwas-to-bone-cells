#!/usr/bin/env python3
"""Step 5. Score the same cells with the gene lists of many other traits, one trait at a time.

Built to run overnight: every trait is saved as soon as it finishes, a trait that fails is logged and
skipped, and running the script again continues where it stopped.
Scores are NOT printed. Traits must be sorted into related / unrelated groups by name before anyone looks.

Also runs two versions of our own bone density list without the best-known bone genes / osteoblast markers.
"""
import argparse, glob, io as sio, os, re, sys, time, traceback, warnings, zipfile
import numpy as np
import pandas as pd
import scanpy as sc
import scdrs
from scipy import io

warnings.filterwarnings("ignore")
ap = argparse.ArgumentParser()
ap.add_argument("--gs", required=True, help="downloaded gene list file (.gs or .zip) or a folder holding it")
ap.add_argument("--cells", default="work/cells"); ap.add_argument("--genes", default="results/gene_ranking.tsv")
ap.add_argument("--out", default="results/panel"); ap.add_argument("--dataset", default="GSE253355")
ap.add_argument("--n-ctrl", type=int, default=1000)
ap.add_argument("--check", action="store_true", help="fast full test on two traits; saves nothing")
a = ap.parse_args()

KNOWN_BONE = """COL1A1 COL1A2 RUNX2 SP7 BGLAP IBSP SPP1 ALPL SPARC SATB2 DLX5 POSTN SOST DKK1 DMP1 PHEX MEPE FGF23
TNFRSF11B TNFSF11 TNFRSF11A LRP5 LRP6 ESR1 SFRP4 WNT16 BMP2 PTH1R""".split()
N_MARKERS = 100   # osteoblast marker genes left out in the harder test


def say(*x):
    print(time.strftime("%H:%M:%S"), *x, flush=True)


# ---- Find and read the trait gene lists -----------------------------------------------------
def read_gs(path):
    found = {}
    files = [path] if os.path.isfile(path) else glob.glob(os.path.join(path, "**", "*"), recursive=True)
    for f in files:
        if f.endswith(".gs"):
            found[os.path.basename(f)] = open(f).read()
        elif zipfile.is_zipfile(f):
            z = zipfile.ZipFile(f)
            for n in z.namelist():
                if n.endswith(".gs") and "__MACOSX" not in n:
                    found[os.path.basename(n)] = z.read(n).decode()
    if not found and os.path.isfile(path) and not zipfile.is_zipfile(path):
        found[os.path.basename(path)] = open(path).read()
    if not found:
        sys.exit(f"No .gs gene list found in {path}")
    out = {}
    for n, text in found.items():
        d = pd.read_csv(sio.StringIO(text), sep="\t", dtype=str)
        if d.shape[1] < 2:
            continue
        t = {}
        for name, genes in zip(d.iloc[:, 0], d.iloc[:, 1]):
            g = [x.strip() for x in str(genes).split(",") if x.strip()]
            w = [float(x.rsplit(":", 1)[1]) if ":" in x else 1.0 for x in g]
            t[str(name)] = ([x.rsplit(":", 1)[0] for x in g], w)
        out[n] = t
    # Several versions may be supplied: prefer z score weights, then 1,000 genes, then most traits
    best = max(out, key=lambda n: ("zscore" in n.lower(), "1000" in n, len(out[n])))
    say(f"gene list files: {', '.join(f'{n} ({len(t)} traits)' for n, t in out.items())}"); say(f"using: {best}")
    return out[best]


panel = read_gs(a.gs)
os.makedirs(a.out, exist_ok=True)
pd.DataFrame({"trait": list(panel), "genes": [len(v[0]) for v in panel.values()]}).to_csv(
    f"{a.out}/_trait_names.tsv", sep="\t", index=False)

# ---- Cells: prepared exactly as in step 4 ---------------------------------------------------
say("loading cells")
X = io.mmread(f"{a.cells}/counts.mtx").T.tocsr().astype(np.float32)
obs = pd.read_csv(f"{a.cells}/cells.tsv", sep="\t", dtype=str).set_index("cell")
ad = sc.AnnData(X, obs=obs, var=pd.DataFrame(index=[l.rstrip("\n") for l in open(f"{a.cells}/genes.txt")]))
ad.var_names_make_unique(); ad = ad[ad.obs.dataset == a.dataset].copy()
sc.pp.filter_genes(ad, min_cells=10)
ad.obs["n_genes"] = np.asarray((ad.X > 0).sum(1)).ravel()
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)

# Osteoblast markers: largest average expression difference from all other cells
ob = ad.obs.celltype.str.contains("steoblast") & ~ad.obs.celltype.str.contains("Pre")
diff = np.asarray(ad.X[ob.to_numpy()].mean(0) - ad.X[~ob.to_numpy()].mean(0)).ravel()
markers = pd.Series(diff, ad.var_names).nlargest(N_MARKERS).index.tolist()

donor = pd.get_dummies(ad.obs["sample"], prefix="d", drop_first=True, dtype=float)
cov = pd.concat([pd.Series(1.0, ad.obs_names, name="const"), ad.obs["n_genes"].astype(float), donor], axis=1)
scdrs.preprocess(ad, cov=cov, n_mean_bin=20, n_var_bin=20, copy=False)
present = set(ad.var_names); say(f"{ad.n_obs} cells, {ad.n_vars} genes ready")

# ---- Our own bone density lists, scored by the same code --------------------------------------
g = pd.read_csv(a.genes, sep="\t"); g = g[~g.IN_MHC & g.SYMBOL.notna()].drop_duplicates("SYMBOL")
g["FLOOR"] = np.isclose(g.P, 5e-10, rtol=1e-3, atol=0)
A = g[g.SIGNIFICANT]; B = g.sort_values(["FLOOR", "ZSTAT"], ascending=False).head(1000)
as_list = lambda d: (d.SYMBOL.tolist(), d.ZSTAT.tolist())
ours = {"OURS_BMD_list_A": as_list(A), "OURS_BMD_list_B": as_list(B)}
for k, d in (("A", A), ("B", B)):
    ours[f"OURS_BMD_list_{k}_no_known_bone_genes"] = as_list(d[~d.SYMBOL.isin(KNOWN_BONE)])
    ours[f"OURS_BMD_list_{k}_no_osteoblast_markers"] = as_list(d[~d.SYMBOL.isin(set(markers) | set(KNOWN_BONE))])
pd.DataFrame({"gene": markers}).to_csv(f"{a.out}/_osteoblast_markers_removed.tsv", sep="\t", index=False)
jobs = {**ours, **panel}
cell_index = {ct: np.flatnonzero((ad.obs.celltype == ct).to_numpy()) for ct in sorted(ad.obs.celltype.unique())}


def score(name, genes, weights, n_ctrl):
    d = pd.Series(weights, index=genes, dtype=float); d = d[~d.index.duplicated() & d.index.isin(present)]
    d = d[np.isfinite(d) & (d > 0)].clip(upper=10)
    if len(d) < 50:
        raise ValueError(f"only {len(d)} of its genes are in the cells")
    s = scdrs.score_cell(ad, d.index.tolist(), gene_weight=d.tolist(), ctrl_match_key="mean_var", n_ctrl=n_ctrl,
                         weight_opt="vs", return_ctrl_raw_score=False, return_ctrl_norm_score=True,
                         random_seed=1, verbose=False).loc[ad.obs_names]
    real = s["norm_score"].to_numpy(); ctrl = s.filter(like="ctrl_norm_score").to_numpy(); rows = []
    for ct, i in cell_index.items():
        q, c = np.quantile(real[i], 0.95), np.quantile(ctrl[i], 0.95, axis=0)
        m, cm = real[i].mean(), ctrl[i].mean(0)
        rows.append((name, ct, len(i), len(d), n_ctrl, ((c >= q).sum() + 1) / (n_ctrl + 1), (q - c.mean()) / c.std(),
                     (m - cm.mean()) / cm.std(), m))
    return pd.DataFrame(rows, columns=["trait", "celltype", "n_cell", "n_genes", "n_ctrl", "assoc_mcp", "assoc_mcz",
                                       "mean_z", "mean_score"])


if a.check:
    for name in ["OURS_BMD_list_B", next(iter(panel))]:
        score(name, *jobs[name], 20); say(f"test passed: {name}")
    n = {k: len(set(v[0]) & present) for k, v in jobs.items()}
    low = [k for k, v in n.items() if v < 50]
    say(f"{len(jobs)} gene lists ready; genes found per list: {min(n.values())} to {max(n.values())}")
    if low: say("lists that will be skipped (too few genes):", ", ".join(low))
    if len(low) > len(jobs) / 2: sys.exit("CHECK FAILED: most lists do not match the gene names in your cells")
    say("CHECK PASSED"); sys.exit(0)

done = failed = 0; t0 = time.time()
for k, (name, (genes, w)) in enumerate(jobs.items(), 1):
    f = f"{a.out}/{re.sub(r'[^A-Za-z0-9._-]+', '_', name)}.tsv"
    if os.path.exists(f):
        continue
    try:
        r = score(name, genes, w, a.n_ctrl)
        r.to_csv(f + ".part", sep="\t", index=False, float_format="%.6g"); os.replace(f + ".part", f)  # never half a file
        done += 1; say(f"{k}/{len(jobs)} saved {name} (average {(time.time() - t0) / done / 60:.1f} min each)")
    except Exception as e:
        failed += 1; say(f"{k}/{len(jobs)} SKIPPED {name}: {type(e).__name__}: {e}")
        with open(f"{a.out}/_errors.txt", "a") as h:
            h.write(f"== {name}\n{traceback.format_exc()}\n")
have = len(glob.glob(f"{a.out}/[!_]*.tsv"))
say(f"FINISHED: {have} of {len(jobs)} lists scored, {failed} skipped")
