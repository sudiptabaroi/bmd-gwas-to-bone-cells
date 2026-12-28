#!/usr/bin/env python3
"""Step 4. Which cell types use the bone density genes more than expected by chance? (scDRS)

Two gene lists, both fixed BEFORE any cell result was seen:
  A (main) : every significant gene outside the MHC
  B (check): 1,000 genes outside the MHC, with the genes stuck at MAGMA's P value floor placed first
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scdrs
from scipy import io, stats
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--cells", default="work/cells")
ap.add_argument("--genes", default="results/gene_ranking.tsv")
ap.add_argument("--out", default="results")
ap.add_argument("--figures", default="figures")
ap.add_argument("--dataset", default="GSE253355")   # GSE169396 has too few cells to use here
ap.add_argument("--n-ctrl", type=int, default=1000)
a = ap.parse_args()
MIN_CELLS = 20          # a donor counts for a cell type only with at least this many cells
FLOOR = 5e-10           # MAGMA reports exactly this P for some very strong genes: read it as "at least this strong"
os.makedirs(a.out, exist_ok=True); os.makedirs(a.figures, exist_ok=True)

# ---- Gene lists ---------------------------------------------------------------------------
g = pd.read_csv(a.genes, sep="\t")
g = g[~g.IN_MHC & g.SYMBOL.notna()].drop_duplicates("SYMBOL")
g["AT_FLOOR"] = np.isclose(g.P, FLOOR, rtol=1e-3, atol=0)
sig = g[g.SIGNIFICANT]
listB = g.sort_values(["AT_FLOOR", "ZSTAT"], ascending=False).head(1000)
lists = {"A": ("All significant genes", sig), "B": ("1,000 genes, tied genes first", listB)}

# ---- Cells --------------------------------------------------------------------------------
X = io.mmread(f"{a.cells}/counts.mtx").T.tocsr().astype(np.float32)
obs = pd.read_csv(f"{a.cells}/cells.tsv", sep="\t", dtype=str).set_index("cell")
ad = sc.AnnData(X, obs=obs, var=pd.DataFrame(index=[l.rstrip("\n") for l in open(f"{a.cells}/genes.txt")]))
ad.var_names_make_unique()
ad = ad[ad.obs.dataset == a.dataset].copy()
sc.pp.filter_genes(ad, min_cells=10)
ad.obs["n_genes"] = np.asarray((ad.X > 0).sum(1)).ravel()
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
print(f"{ad.n_obs} cells, {ad.n_vars} genes, {ad.obs['sample'].nunique()} donors")

# Remove differences caused by sequencing depth and by donor, so they cannot look like biology
donor = pd.get_dummies(ad.obs["sample"], prefix="d", drop_first=True, dtype=float)
cov = pd.concat([pd.Series(1.0, ad.obs_names, name="const"), ad.obs["n_genes"].astype(float), donor], axis=1)
scdrs.preprocess(ad, cov=cov, n_mean_bin=20, n_var_bin=20, copy=False)


def celltype_test(s, celltype):
    """The scDRS cell type test: compare the 95th percentile of the group's scores with the same
    percentile for each set of random, expression-matched control genes."""
    ctrl = s.filter(like="ctrl_norm_score").to_numpy()
    out = []
    for ct in sorted(celltype.unique()):
        i = (celltype == ct).to_numpy()
        q, c = np.quantile(s.norm_score.to_numpy()[i], 0.95), np.quantile(ctrl[i], 0.95, axis=0)
        out.append((ct, int(i.sum()), ((c >= q).sum() + 1) / (len(c) + 1), (q - c.mean()) / c.std()))
    return pd.DataFrame(out, columns=["celltype", "n_cell", "assoc_mcp", "assoc_mcz"])


rows, donors = [], []
for k, (label, d) in lists.items():
    d = d[d.SYMBOL.isin(ad.var_names)]
    print(f"list {k}: {len(d)} genes found in the cells ({int(d.AT_FLOOR.sum())} at the P value floor)")
    s = scdrs.score_cell(ad, d.SYMBOL.tolist(), gene_weight=d.ZSTAT.clip(0, 10).tolist(), ctrl_match_key="mean_var",
                         n_ctrl=a.n_ctrl, weight_opt="vs", return_ctrl_raw_score=False,
                         return_ctrl_norm_score=True, random_seed=1, verbose=False).loc[ad.obs_names]
    r = celltype_test(s, ad.obs.celltype)
    r.insert(0, "gene_list", k)
    r["fdr"] = multipletests(r.assoc_mcp.astype(float), method="fdr_bh")[1]
    # Donor check. This shows only whether donors AGREE; it is not evidence of a link to bone density
    # (it can look strong even with unrelated genes). The evidence is assoc_mcp / fdr above.
    # Within each donor, is this cell type's mean score above the mean of all other cell types?
    z = ad.obs[["sample", "celltype"]].assign(score=s["norm_score"])
    m = z.groupby(["sample", "celltype"]).score.agg(["mean", "size"]).reset_index()
    m = m[m["size"] >= MIN_CELLS]
    for ct in r.celltype:
        diff = []
        for smp, q in m.groupby("sample"):
            if ct in set(q.celltype) and len(q) > 1:
                v = q.loc[q.celltype == ct, "mean"].iloc[0] - q.loc[q.celltype != ct, "mean"].mean()
                diff.append(v); donors.append((k, ct, smp, v))
        diff = np.array(diff); i = r.celltype == ct
        r.loc[i, "donors_tested"] = len(diff); r.loc[i, "donors_higher"] = int((diff > 0).sum())
        r.loc[i, "mean_difference"] = diff.mean() if len(diff) else np.nan
    rows.append(r)
    s[["norm_score", "pval"]].assign(celltype=ad.obs.celltype, sample=ad.obs["sample"]).to_csv(
        f"work/cell_scores_{k}.tsv.gz" if os.path.isdir("work") else f"{a.out}/cell_scores_{k}.tsv.gz", sep="\t")
res = pd.concat(rows).sort_values(["gene_list", "assoc_mcz"], ascending=[True, False])
res.to_csv(f"{a.out}/celltype_scores.tsv", sep="\t", index=False, float_format="%.4g")
don = pd.DataFrame(donors, columns=["gene_list", "celltype", "sample", "difference"])
don.to_csv(f"{a.out}/donor_differences.tsv", sep="\t", index=False, float_format="%.4g")
print("\n" + res.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
w = res.pivot(index="celltype", columns="gene_list", values="assoc_mcz")
print(f"\nagreement of lists A and B across cell types: rank correlation {stats.spearmanr(w.A, w.B)[0]:.2f}")

both = res[res.fdr < 0.05].groupby("celltype").gene_list.nunique()
both = both[both == 2].index.tolist()
print("cell types passing FDR < 5% with BOTH lists:", ", ".join(both) if both else "none")

# ---- Figure -------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 11, "axes.titlelocation": "left",
                     "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})
order = w.A.sort_values().index; y = np.arange(len(order)); n = res[res.gene_list == "A"].set_index("celltype").n_cell
fig, axs = plt.subplots(1, 2, figsize=(9.2, 0.42 * len(order) + 2), sharey=True, layout="constrained")
for k, c, mk, dy in (("A", "#0072B2", "o", 0.12), ("B", "#D55E00", "D", -0.12)):
    q = res[res.gene_list == k].set_index("celltype").loc[order]; on = (q.fdr < 0.05).to_numpy()
    axs[0].scatter(q.assoc_mcz[on], y[on] + dy, c=c, marker=mk, s=42, zorder=3, label=f"List {k}")
    axs[0].scatter(q.assoc_mcz[~on], y[~on] + dy, fc="white", ec=c, marker=mk, s=42, zorder=3)
axs[0].axvline(0, color="0.6", lw=1); axs[0].set_yticks(y, [f"{t} ({int(n[t]):,})" for t in order])
axs[0].set(xlabel="Association with bone density genes\n(z score against random gene sets)", title="Cell type test (filled: FDR < 5%)")
axs[0].grid(axis="y", color="0.92"); axs[0].set_axisbelow(True)
q = don[don.gene_list == "A"]
for i, t in enumerate(order):
    v = np.sort(q[q.celltype == t].difference); 
    axs[1].scatter(v, i + np.linspace(-0.16, 0.16, len(v)) if len(v) > 1 else np.full(len(v), i), s=16, c="0.55", lw=0)
    if len(v) >= 3:
        h = stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
        axs[1].errorbar(v.mean(), i - 0.3, xerr=h, fmt="o", c="#0072B2", ms=4.5, capsize=2.5, lw=1.3)
axs[1].axvline(0, color="0.6", lw=1); axs[1].grid(axis="y", color="0.92"); axs[1].set_axisbelow(True)
axs[1].set(xlabel="Score difference from\nthe donor's other cell types", title="Do donors agree? List A (blue: mean, 95% CI)")
fig.legend(loc="outside lower center", ncols=2); fig.savefig(f"{a.figures}/3_celltype_scores.png"); plt.close(fig)
