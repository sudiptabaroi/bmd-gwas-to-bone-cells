#!/usr/bin/env python3
"""Step 7. Quality control figure and labelled Manhattan plot. Run after steps 1 and 2."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

MIN_INFO, MIN_MAF, GW, N_LABEL = 0.8, 0.01, 5e-8, 12
plt.rcParams.update({"font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 11, "xtick.labelsize": 9, "ytick.labelsize": 9.5,
                     "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
                     "savefig.dpi": 200, "savefig.bbox": "tight"})
KEEP, DROP = "#0072B2", "#D9A27C"

# ---- Quality control ------------------------------------------------------------------------
c = pd.read_csv("results/gwas_qc_counts.tsv", sep="\t").variants.tolist()
raw = pd.read_csv("data/ebmd_gwas.txt.gz", sep="\t", usecols=["EAF", "INFO"], dtype="float32")
maf = np.minimum(raw.EAF, 1 - raw.EAF)
names = ["In the published file", "On chromosomes 1-22", f"Well imputed (INFO ≥ {MIN_INFO})", f"Common (MAF ≥ {MIN_MAF:.0%})", "Single-letter variant, unique ID,\nusable P value"]
left = [c[0], c[1], c[2], c[3], c[-1]]; lost = [0] + [a - b for a, b in zip(left, left[1:])]
fig = plt.figure(figsize=(9.6, 6), layout="constrained"); gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1])
ax = fig.add_subplot(gs[0, :]); y = np.arange(5)[::-1]
ax.barh(y, np.array(left) / 1e6, color=KEEP, height=0.6, label="Kept"); ax.barh(y, np.array(lost) / 1e6, left=np.array(left) / 1e6, color=DROP, height=0.6, label="Removed at this step")
for yy, l, m in zip(y, left, lost):
    ax.text((l + m) / 1e6 + 0.15, yy, f"{l:,} kept" + (f"  (−{m:,})" if m else ""), va="center", fontsize=9)
ax.set_yticks(y, names); ax.set(xlabel="Variants (millions)", title="a  Variants left after each filter", xlim=(0, 18.5)); ax.legend(loc="lower right", fontsize=9)
for pos, v, cut, lab, title, bins in ((gs[1, 0], raw.INFO, MIN_INFO, "Imputation quality (INFO)", "b  Imputation quality, all variants", np.linspace(0.3, 1.0, 36)),
                                      (gs[1, 1], maf, MIN_MAF, "Minor allele frequency (log scale)", "c  Allele frequency, all variants", np.geomspace(5e-4, 0.5, 40))):
    a = fig.add_subplot(pos); h, e = np.histogram(v.clip(bins[0], bins[-1]), bins)
    a.bar(e[:-1], h / 1e6, np.diff(e), align="edge", color=[KEEP if x >= cut * 0.999 else DROP for x in e[:-1]], lw=0)
    a.axvline(cut, color="black", lw=1.2, ls="--"); a.set(xlabel=lab, ylabel="Variants (millions)", title=title)
    if "Minor" in lab:
        a.set_xscale("log"); a.set_xticks([0.001, 0.01, 0.1, 0.5], ["0.1%", "1%", "10%", "50%"]); a.minorticks_off()
        a.annotate("Cutoff 1%", (cut, 0.93), xycoords=("data", "axes fraction"), xytext=(5, 0), textcoords="offset points", fontsize=9)
    else:
        a.annotate("Cutoff 0.8", (cut, 0.93), xycoords=("data", "axes fraction"), xytext=(-5, 0), textcoords="offset points", ha="right", fontsize=9)
fig.savefig("figures/5_gwas_quality_control.png"); plt.close(fig)

# ---- Manhattan plot -------------------------------------------------------------------------
d = pd.read_csv("work/ebmd_clean.tsv.gz", sep="\t", usecols=["CHR", "BP", "P"]); d["L"] = -np.log10(d.P.clip(lower=1e-300))
lead = pd.read_csv("results/lead_regions.tsv", sep="\t"); lead["L"] = -np.log10(lead.P.clip(lower=1e-300))
loc = pd.read_csv("data/magma/NCBI37.3.gene.loc", sep="\t", header=None, usecols=[1, 2, 3, 5], names=["CHR", "S", "E", "GENE"], dtype={"CHR": str})


def nearest(r):
    q = loc[loc.CHR == str(r.CHR)]
    return q.GENE.iloc[int(np.argmin(np.maximum(0, np.maximum(q.S - r.BP, r.BP - q.E))))]


top = lead.assign(Z=(lead.BETA / lead.SE).abs()).sort_values(["L", "Z"], ascending=False).head(N_LABEL).copy(); top["GENE"] = [nearest(r) for r in top.itertuples()]
size = d.groupby("CHR").BP.max(); off = size.cumsum().shift(fill_value=0); q = d[d.P < 1e-3]
fig, ax = plt.subplots(figsize=(10, 4.9), layout="constrained")
ax.scatter(q.BP + q.CHR.map(off), q.L, s=3, lw=0, rasterized=True, c=np.where(q.CHR % 2, "#5B6B7B", "#A9B4BF"))
ax.scatter(lead.BP + lead.CHR.map(off), lead.L, s=10, lw=0, c="#D55E00", zorder=3, label=f"Strongest SNP in each of the {len(lead)} significant regions")
ax.axhline(-np.log10(GW), color="black", lw=1, ls="--", label="Significance cutoff (P = 5×10⁻⁸)")
ax.set_yscale("symlog", linthresh=10, linscale=1.5); T = [5, 10, 20, 50, 100, 300]; ax.set_yticks(T, [str(t) if t < 300 else "≥300" for t in T]); ax.minorticks_off(); ax.set_ylim(3, 1500)
top["x"] = top.BP + top.CHR.map(off); top = top.sort_values("x"); W = off.iloc[-1] + size.iloc[-1]
tx = top.x.to_numpy(float).copy(); gap = W * 0.078                                   # spread the names so that they do not overlap
for _ in range(300):
    for i in range(len(tx) - 1):
        if tx[i + 1] - tx[i] < gap:
            m = (tx[i] + tx[i + 1]) / 2; tx[i], tx[i + 1] = m - gap / 2, m + gap / 2
    tx = np.clip(tx, W * 0.03, W * 0.97)
for x, r in zip(tx, top.itertuples()):
    ax.annotate(r.GENE, (r.x, r.L), xytext=(x, 720), ha="center", va="bottom", fontsize=8.5, style="italic", arrowprops=dict(arrowstyle="-", color="0.5", lw=0.7, shrinkB=2))
ax.set_xlim(-2e7, W + 2e7); ax.set_xticks([off[k] + size[k] / 2 for k in size.index], [str(k) if k < 13 or k % 2 == 0 else "" for k in size.index])
ax.set(xlabel="Chromosome", ylabel="−log10(P), log scale above 10"); ax.set_title(f"Heel bone density GWAS, 426,824 people (names: gene nearest to the {N_LABEL} strongest regions)", pad=8)
fig.legend(loc="outside lower center", ncols=2); fig.savefig("figures/2_bmd_manhattan.png"); plt.close(fig)
print(top.sort_values("L", ascending=False)[["RSID", "CHR", "BP", "P", "GENE"]].to_string(index=False))
