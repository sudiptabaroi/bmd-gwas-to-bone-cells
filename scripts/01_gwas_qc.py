#!/usr/bin/env python3
"""Step 1. Check the public heel bone density GWAS and find its main regions.

Input : data/ebmd_gwas.txt.gz  (Morris et al. 2019, GWAS Catalog GCST006979, GRCh37)
Output: work/ebmd_clean.tsv.gz, work/magma_input.tsv, results/*.tsv, figures/1_*.png, figures/2_*.png
"""
import os
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

IN = sys.argv[1] if len(sys.argv) > 1 else "data/ebmd_gwas.txt.gz"
# The authors recommend P.NI for bone density. It comes from a mixed model that also accounts
# for relatedness. The plain P column is NOT the recommended one.
PCOL = "P.NI"
MIN_INFO, MIN_MAF = 0.8, 0.01     # keep well-imputed, reasonably common variants
GW, GAP = 5e-8, 1_000_000         # significance; hits closer than 1 Mb are one region
for d in ("work", "results", "figures"):
    os.makedirs(d, exist_ok=True)
t0 = time.time()

d = pd.read_csv(IN, sep="\t", usecols=["RSID", "CHR", "BP", "EA", "NEA", "EAF", "INFO", "BETA", "SE", PCOL],
                dtype={"RSID": str, "CHR": str, "EA": "category", "NEA": "category", "EAF": "float32",
                       "INFO": "float32"}).rename(columns={PCOL: "P"})
steps = [("variants in the file", len(d))]


def keep(mask, name):
    global d
    d = d[mask]
    steps.append((name, len(d)))


keep(d.CHR.isin([str(c) for c in range(1, 23)]), "on chromosomes 1-22")
d = d.assign(CHR=d.CHR.astype(int))
keep(d.INFO >= MIN_INFO, f"imputation quality INFO >= {MIN_INFO}")
keep(np.minimum(d.EAF, 1 - d.EAF) >= MIN_MAF, f"minor allele frequency >= {MIN_MAF:.0%}")
keep(d.EA.astype(str).str.fullmatch("[ACGT]") & d.NEA.astype(str).str.fullmatch("[ACGT]"), "single-letter variants (SNPs)")
keep(d.RSID.str.startswith("rs", na=False) & ~d.RSID.duplicated(keep=False), "one unique rsID")
keep(d.P.notna() & (d.P <= 1) & (d.SE > 0), "usable P value")
steps = pd.DataFrame(steps, columns=["step", "variants"])
steps.to_csv("results/gwas_qc_counts.tsv", sep="\t", index=False)
print(steps.to_string(index=False))

n_zero = int((d.P <= 0).sum())
d["LOGP"] = -np.log10(d.P.clip(lower=1e-300))   # a P too small to store is written as 0
lam = np.median(stats.chi2.isf(d.P.clip(lower=1e-300), 1)) / stats.chi2.ppf(0.5, 1)

# ---- Regions: significant SNPs less than 1 Mb apart are chained into one region ----------
hits = d[d.P < GW].sort_values(["CHR", "BP"])
new = (hits.CHR != hits.CHR.shift()) | (hits.BP - hits.BP.shift() > GAP)
hits = hits.assign(REGION=new.cumsum(), Z=(hits.BETA / hits.SE).abs())
span = hits.groupby("REGION").BP.agg(["min", "max", "size"])
lead = hits.sort_values(["LOGP", "Z"], ascending=False).drop_duplicates("REGION").set_index("REGION").join(span)
lead = lead.rename(columns={"min": "START", "max": "END", "size": "N_SIGNIFICANT"}).sort_values("LOGP", ascending=False)
lead[["RSID", "CHR", "BP", "EA", "NEA", "EAF", "BETA", "SE", "P", "START", "END", "N_SIGNIFICANT"]] \
    .to_csv("results/lead_regions.tsv", sep="\t", index=False, float_format="%.4g")
summ = pd.DataFrame([("people", 426824), ("variants tested", len(d)), ("lambda_gc", round(lam, 3)),
                     ("significant SNPs", len(hits)), ("separate regions (1 Mb gap)", len(lead)),
                     ("P values stored as 0", n_zero)], columns=["measure", "value"])
summ.to_csv("results/gwas_summary.tsv", sep="\t", index=False)
print("\n" + summ.to_string(index=False, float_format=lambda x: f"{x:g}"))
print("\nTop 10 regions\n" + lead.head(10)[["RSID", "CHR", "BP", "EA", "BETA", "P"]].to_string(index=False))

# ---- Files for the next steps -------------------------------------------------------------
d[["RSID", "CHR", "BP", "EA", "NEA", "EAF", "BETA", "SE", "P"]].to_csv(
    "work/ebmd_clean.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "compresslevel": 1})
d[["RSID", "P"]].assign(P=d.P.clip(lower=1e-300)).rename(columns={"RSID": "SNP"}).to_csv(
    "work/magma_input.tsv", sep="\t", index=False)

# ---- Figures ------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11, "xtick.labelsize": 9,
                     "ytick.labelsize": 9, "legend.fontsize": 10, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
                     "savefig.dpi": 200, "savefig.bbox": "tight"})
YT = [0, 5, 10, 20, 50, 100, 300]


def yscale(ax, bottom):
    ax.set_yscale("symlog", linthresh=10, linscale=1.5)
    ax.set_yticks([y for y in YT if y >= bottom], [str(y) for y in YT if y >= bottom]); ax.minorticks_off()


fig, ax = plt.subplots(figsize=(5.2, 4.4), layout="constrained")
p = np.sort(d.P.clip(lower=1e-300).to_numpy()); n = len(p)
i = np.unique(np.concatenate([np.arange(min(3000, n)), np.geomspace(1, n, 4000).astype(int) - 1]))
ax.plot(-np.log10((i + 0.5) / n), -np.log10(p[i]), c="#0072B2", lw=2, label=f"Bone density GWAS: λ = {lam:.2f}")
ax.plot([0, 7], [0, 7], color="0.45", lw=1.4, ls="--", label="Expected by chance")
yscale(ax, 0); ax.set_ylim(0, 420); ax.set_xlim(0, 7.2)
ax.set(xlabel="Expected −log10(P)", ylabel="Observed −log10(P), log scale above 10",
       title="Observed P values against chance")
ax.legend(loc="upper left"); fig.savefig("figures/1_bmd_qq.png"); plt.close(fig)

size = d.groupby("CHR").BP.max(); off = size.cumsum().shift(fill_value=0)
q = d[d.P < 1e-3]
fig, ax = plt.subplots(figsize=(9, 4.1), layout="constrained")
ax.scatter(q.BP + q.CHR.map(off), q.LOGP, s=3, lw=0, rasterized=True, c=np.where(q.CHR % 2, "#5B6B7B", "#A9B4BF"))
ax.scatter(lead.BP + lead.CHR.map(off), lead.LOGP, s=9, lw=0, c="#D55E00", label=f"Top SNP of each region ({len(lead)})", zorder=3)
ax.axhline(-np.log10(GW), color="black", lw=0.9, ls="--", label="P = 5×10⁻⁸")
yscale(ax, 5); ax.set_ylim(3, 420); ax.set_xlim(-2e7, off.iloc[-1] + size.iloc[-1] + 2e7)
ax.set_xticks([off[c] + size[c] / 2 for c in size.index], [str(c) if c < 13 or c % 2 == 0 else "" for c in size.index])
ax.set(xlabel="Chromosome", ylabel="−log10(P), log scale above 10")
fig.legend(loc="outside upper right", ncols=2); ax.set_title("Heel bone density GWAS, 426,824 people", pad=6)
fig.savefig("figures/2_bmd_manhattan.png"); plt.close(fig)
print(f"\nfinished in {time.time() - t0:.0f} s")
