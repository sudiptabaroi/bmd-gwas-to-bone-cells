#!/usr/bin/env python3
"""Tidy the MAGMA output: add gene names, rank genes, and mark the significant ones."""
import pandas as pd
g = pd.read_csv("work/bmd.genes.out", sep=r"\s+")
loc = pd.read_csv("data/magma/NCBI37.3.gene.loc", sep="\t", header=None, usecols=[0, 5], names=["GENE", "SYMBOL"])
g = g.merge(loc, on="GENE", how="left", validate="1:1").sort_values(["ZSTAT", "P"], ascending=[False, True])
cut = 0.05 / len(g)                      # Bonferroni: one test per gene
g["SIGNIFICANT"] = g.P < cut
# The MHC on chromosome 6 has very long LD, so its genes share signals and are hard to tell apart
g["IN_MHC"] = (g.CHR == 6) & (g.STOP > 25_000_000) & (g.START < 34_000_000)
g.insert(0, "RANK", range(1, len(g) + 1))
g[["RANK", "SYMBOL", "GENE", "CHR", "START", "STOP", "NSNPS", "ZSTAT", "P", "SIGNIFICANT", "IN_MHC"]].to_csv(
    "results/gene_ranking.tsv", sep="\t", index=False, float_format="%.4g")
print(f"genes tested {len(g)}; cutoff P < {cut:.2g}; significant {g.SIGNIFICANT.sum()} "
      f"({g.SIGNIFICANT.mean():.0%}); of these in the MHC {(g.SIGNIFICANT & g.IN_MHC).sum()}")
print("\nTop 20 genes\n" + g.head(20)[["RANK", "SYMBOL", "CHR", "NSNPS", "ZSTAT", "P"]].to_string(index=False))
known = ["SOST", "LRP5", "TNFRSF11B", "TNFSF11", "TNFRSF11A", "SP7", "RUNX2", "ESR1", "SFRP4", "DKK1", "COL1A1", "ALB", "INS", "GFAP"]
k = g[g.SYMBOL.isin(known)].set_index("SYMBOL").reindex(known)[["RANK", "ZSTAT", "P", "SIGNIFICANT"]]
print("\nKnown bone genes, then three genes with no expected role in bone (ALB, INS, GFAP)\n" + k.to_string())
