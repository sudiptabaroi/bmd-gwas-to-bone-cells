#!/usr/bin/env python3
"""Step 6. Is the osteoblast result specific to bone density? Compare it with 74 other gene lists.

The groups in trait_groups.tsv and the three rules below were written BEFORE any of these scores were seen.
For the Osteoblast and Osteoblast/Early Osteocyte cells:
  RULE 1  our bone density list (B, 1,000 genes) scores higher than all 8 blood cell traits
  RULE 2  our bone density list ranks in the top 5 when placed among the 73 non-bone traits
  RULE 3  the bone density link still passes (P < 0.05) without the best-known bone genes, for lists A and B
Reported without a rule: the harder test that also removes the top 100 osteoblast marker genes.
"""
import argparse, glob, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--panel", default="results/panel"); ap.add_argument("--groups", default="trait_groups.tsv")
ap.add_argument("--out", default="results"); ap.add_argument("--figures", default="figures")
a = ap.parse_args(); os.makedirs(a.figures, exist_ok=True)
FOCUS = ["Osteoblast", "Osteoblast/Early Osteocyte"]; OURS = "OURS_BMD_list_B"; THEIRS = "UKB_460K.bmd_HEEL_TSCOREz"

d = pd.concat(pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{a.panel}/[!_]*.tsv")))
g = pd.read_csv(a.groups, sep="\t").set_index("trait").group
missing = set(g.index) - set(d.trait)
if missing: raise SystemExit(f"traits without a score: {sorted(missing)}")
z = d.pivot(index="trait", columns="celltype", values="assoc_mcz"); p = d.pivot(index="trait", columns="celltype", values="assoc_mcp")
others = g.index[g != "bone"]; blood = g.index[g == "blood"]; unrel = g.index[g.isin(["blood", "other_unrelated"])]
z.join(g).to_csv(f"{a.out}/trait_panel_z.tsv", sep="\t", float_format="%.4g")

rows = []
for ct in z.columns:
    o = z.loc[others, ct]
    rows.append(dict(celltype=ct, ours_z=z.loc[OURS, ct], authors_list_z=z.loc[THEIRS, ct],
                     rank_of_ours=int((o > z.loc[OURS, ct]).sum()) + 1, out_of=len(o) + 1,
                     blood_median_z=z.loc[blood, ct].median(), blood_max_z=z.loc[blood, ct].max(),
                     blood_passing=int((p.loc[blood, ct] < 0.05).sum()), all_median_z=o.median(),
                     share_of_traits_passing=(p.loc[others, ct] < 0.05).mean()))
s = pd.DataFrame(rows); s.to_csv(f"{a.out}/specificity_by_celltype.tsv", sep="\t", index=False, float_format="%.3g")
print("BONE DENSITY AGAINST 73 OTHER TRAITS\n" + s.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
s = s.set_index("celltype")
for ct in FOCUS:
    o = z.loc[others, ct].sort_values(ascending=False)
    print(f"\n== {ct}: 12 highest of the 73 other traits (ours: {z.loc[OURS, ct]:.2f})")
    print("\n".join(f"  {v:6.2f}  {g[t]:<16} {t}" for t, v in o.head(12).items()))
    print("   unrelated traits: " + ", ".join(f"{t.split('.')[-1].split('_', 1)[-1]} {v:.1f}" for t, v in z.loc[unrel, ct].sort_values(ascending=False).items()))
print("\nLEAVING GENES OUT (z score, P)")
for k in "AB":
    for v in ("", "_no_known_bone_genes", "_no_osteoblast_markers"):
        t = f"OURS_BMD_list_{k}{v}"; n = int(d[d.trait == t].n_genes.iloc[0])
        print(f"  {t:<40} {n:5d} genes  " + "   ".join(f"{ct}: {z.loc[t, ct]:.2f}, P={p.loc[t, ct]:.3f}" for ct in FOCUS))
print("\nRULES SET IN ADVANCE")
for ct in FOCUS:
    r = [("1 above all blood traits", z.loc[OURS, ct] > z.loc[blood, ct].max()), ("2 in the top 5", s.loc[ct, "rank_of_ours"] <= 5),
         ("3 holds without known bone genes", all(p.loc[f"OURS_BMD_list_{k}_no_known_bone_genes", ct] < 0.05 for k in "AB"))]
    print(f"  {ct}: " + "; ".join(f"rule {n}: {'PASS' if ok else 'FAIL'}" for n, ok in r))

# ---- Figure -----------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 11, "axes.titlelocation": "left", "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 200, "savefig.bbox": "tight"})
order = z.loc[OURS].sort_values().index; rng = np.random.default_rng(0)
fig, ax = plt.subplots(figsize=(8.2, 5), layout="constrained")
rest = [t for t in others if t not in unrel]
for i, ct in enumerate(order):
    for ts, c, m, sz, dy, lab in ((rest, "0.72", "o", 14, 0.0, f"Other traits ({len(rest)})"), (unrel, "#0072B2", "s", 20, 0.0, f"Unrelated: blood, liver, pigment ({len(unrel)})")):
        ax.scatter(z.loc[ts, ct], i + rng.uniform(-0.2, 0.2, len(ts)), c=c, marker=m, s=sz, lw=0, alpha=0.85, label=lab if i == 0 else None)
    ax.scatter(z.loc[THEIRS, ct], i, fc="white", ec="#D55E00", marker="D", s=62, lw=1.6, zorder=4, label="Bone density, scDRS authors' list" if i == 0 else None)
    ax.scatter(z.loc[OURS, ct], i, c="#D55E00", marker="D", s=46, zorder=5, label="Bone density, our list B" if i == 0 else None)
ax.axvline(0, color="0.6", lw=1); ax.set_yticks(range(len(order)), order)
ax.set(xlabel="Association with the trait's genes (z score against random gene sets)", title="Bone density compared with 73 other traits, in the same cells")
fig.legend(loc="outside lower center", ncols=2); fig.savefig(f"{a.figures}/4_trait_panel.png"); plt.close(fig)
