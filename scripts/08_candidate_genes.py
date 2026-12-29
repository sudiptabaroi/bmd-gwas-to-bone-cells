#!/usr/bin/env python3
"""Step 8. Which bone density genes are expressed in osteoblast-lineage cells but barely studied in bone?

Combines three things already produced by the earlier steps:
  1. MAGMA gene scores            (results/gene_ranking.tsv, step 2)
  2. expression in each cell type (work/cells, step 3)
  3. published papers per gene    (NCBI gene2pubmed, counted here)

Papers are counted from NCBI's curated gene-to-paper links, not by searching the gene symbol as text,
so a symbol that is also an ordinary word (EN1, MSRA, SEPT5) cannot inflate the count.

Outputs: results/gene_literature.tsv, results/candidate_genes.tsv, figures/6_candidate_genes.png
"""
import argparse
import gzip
import os
import subprocess
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import io

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GENE2PUBMED = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz"
BONE_QUERY = (
    '"bone and bones"[MeSH] OR "bone development"[MeSH] OR "bone density"[MeSH] OR '
    '"bone resorption"[MeSH] OR "bone remodeling"[MeSH] OR "osteoblasts"[MeSH] OR '
    '"osteocytes"[MeSH] OR "osteoclasts"[MeSH] OR "osteogenesis"[MeSH] OR '
    '"bone diseases"[MeSH] OR "fractures, bone"[MeSH] OR osteoblast*[tiab] OR '
    'osteocyte*[tiab] OR osteoclast*[tiab] OR osteoporo*[tiab] OR osteopeni*[tiab] OR '
    '"bone mineral density"[tiab] OR "bone formation"[tiab] OR "bone resorption"[tiab] OR '
    '"bone loss"[tiab] OR osteogenic[tiab] OR "bone marrow stromal"[tiab] OR '
    '"skeletal development"[tiab] OR "skeletal phenotype"[tiab] OR "bone phenotype"[tiab]'
)
LINEAGE = ["Osteoblast", "Osteoblast/Early Osteocyte"]
MIN_PCT = 10.0      # a gene counts as expressed if this % of the cell type's cells carry it
BATCH = 150         # papers checked in one request; the server refuses a much longer one
FEW_PAPERS = 2      # "barely studied in bone" means at most this many curated bone papers
SHORTLIST = 25      # how many candidates to put on the shortlist, strongest association first

ap = argparse.ArgumentParser()
ap.add_argument("--cells", default="work/cells")
ap.add_argument("--genes", default="results/gene_ranking.tsv")
ap.add_argument("--cache", default="work/literature")
ap.add_argument("--dataset", default="GSE253355")
ap.add_argument("--refresh-literature", action="store_true", help="count papers again instead of reusing the saved table")
a = ap.parse_args()
os.makedirs(a.cache, exist_ok=True); os.makedirs("results", exist_ok=True); os.makedirs("figures", exist_ok=True)


def say(*x):
    print(time.strftime("%H:%M:%S"), *x, flush=True)


def post(endpoint, **fields):
    """One E-utilities request, sent with curl. NCBI refuses Python's default HTTP client."""
    cmd = ["curl", "-sS", "--fail", "--retry", "3", "--retry-delay", "3", "-m", "180", "-X", "POST",
           f"{EUTILS}/{endpoint}.fcgi", "--data", "tool=bmd-gwas-to-bone-cells"]
    for k, v in fields.items():
        cmd += ["--data-urlencode", f"{k}={v}"]
    for attempt in range(5):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0 and r.stdout.strip():
            return r.stdout
        if attempt == 4:
            raise RuntimeError(f"E-utilities request failed: {r.stderr.strip()[:300]}")
        say(f"  retrying ({r.stderr.strip()[:80]})"); time.sleep(5)


# ---- 1. MAGMA scores ---------------------------------------------------------------------------
g = pd.read_csv(a.genes, sep="\t")
g = g[~g.IN_MHC & g.SYMBOL.notna()].drop_duplicates("SYMBOL")
g["at_magma_floor"] = np.isclose(g.P, 5e-10, rtol=1e-3, atol=0)
sig = g[g.SIGNIFICANT].copy()
say(f"{len(sig)} significant genes outside the MHC")

# ---- 2. Papers per gene --------------------------------------------------------------------------
lit_path = "results/gene_literature.tsv"
if os.path.exists(lit_path) and not a.refresh_literature:
    lit = pd.read_csv(lit_path, sep="\t")
    say(f"using the saved paper counts ({lit_path}); --refresh-literature counts them again")
else:
    import json
    g2p = os.path.join(a.cache, "gene2pubmed.gz")
    if not os.path.exists(g2p):
        say("downloading NCBI gene-to-paper links (about 300 MB, once)")
        subprocess.run(["curl", "-sS", "--fail", "--retry", "3", "-o", g2p + ".part", GENE2PUBMED], check=True)
        os.replace(g2p + ".part", g2p)
    want = set(sig.GENE)
    papers = {}
    with gzip.open(g2p, "rt") as fh:
        next(fh)
        for line in fh:
            tax, gene, pmid = line.split("\t")
            if tax == "9606" and int(gene) in want:
                papers.setdefault(int(gene), set()).add(int(pmid))
    every = sorted(set().union(*papers.values()))
    say(f"{len(every):,} papers mention these genes; asking PubMed which of them are about bone")

    # Each paper is classified once, in batches small enough for one request.
    done_path = os.path.join(a.cache, "bone_papers.txt")
    bone = {int(x) for x in open(done_path)} if os.path.exists(done_path) else set()
    seen_path = os.path.join(a.cache, "papers_checked.txt")
    checked = {int(x) for x in open(seen_path)} if os.path.exists(seen_path) else set()
    todo = [p for p in every if p not in checked]
    if checked:
        say(f"  continuing: {len(checked):,} already checked, {len(todo):,} to go")
    t0 = time.time()
    with open(done_path, "a") as fb, open(seen_path, "a") as fs:
        for i in range(0, len(todo), BATCH):
            chunk = todo[i:i + BATCH]
            ids = " OR ".join(f"{p}[uid]" for p in chunk)
            r = json.loads(post("esearch", db="pubmed", term=f"({BONE_QUERY}) AND ({ids})",
                                retmax=str(BATCH), retmode="json"))["esearchresult"]
            hits = [int(x) for x in r.get("idlist", [])]
            bone.update(hits)
            fb.write("".join(f"{p}\n" for p in hits)); fs.write("".join(f"{p}\n" for p in chunk))
            fb.flush(); fs.flush()
            if (i // BATCH) % 100 == 0:
                frac = (i + len(chunk)) / max(len(todo), 1)
                say(f"  {i + len(chunk):,} of {len(todo):,} papers checked, {len(bone):,} about bone"
                    f" (about {(time.time() - t0) / max(frac, 1e-9) * (1 - frac) / 60:.0f} min left)")
            time.sleep(0.4)               # NCBI allows 3 requests a second
    lit = pd.DataFrame([(gene, len(ps), len(ps & bone)) for gene, ps in papers.items()],
                       columns=["GENE", "papers_total", "papers_bone"])
    lit.to_csv(lit_path, sep="\t", index=False)
    say(f"counted papers for {len(lit):,} genes and saved {lit_path}")

sig = sig.merge(lit, on="GENE", how="left")
sig[["papers_total", "papers_bone"]] = sig[["papers_total", "papers_bone"]].fillna(0).astype(int)
say(f"{(sig.papers_bone <= FEW_PAPERS).sum()} of them have {FEW_PAPERS} or fewer bone papers")

# ---- 3. Expression in each cell type -----------------------------------------------------------
X = io.mmread(f"{a.cells}/counts.mtx").T.tocsr().astype(np.float32)
obs = pd.read_csv(f"{a.cells}/cells.tsv", sep="\t", dtype=str).set_index("cell")
ad = sc.AnnData(X, obs=obs, var=pd.DataFrame(index=[l.rstrip("\n") for l in open(f"{a.cells}/genes.txt")]))
ad.var_names_make_unique(); ad = ad[ad.obs.dataset == a.dataset].copy()
detected = np.asarray((ad.X > 0).sum(0)).ravel()
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
say(f"{ad.n_obs} cells, {ad.n_vars} genes")

keep = sig.SYMBOL[sig.SYMBOL.isin(ad.var_names)]
sub = ad[:, keep.tolist()]
Xs = sub.X.tocsc() if hasattr(sub.X, "tocsc") else sub.X
ct = sub.obs.celltype.to_numpy()
lineage_mask = np.isin(ct, LINEAGE)
e = pd.DataFrame({"SYMBOL": keep.to_numpy()})
for name, m in [(c, ct == c) for c in sorted(set(ct))] + [("lineage", lineage_mask), ("other", ~lineage_mask)]:
    block = Xs[m]
    e[f"mean_{name}"] = np.asarray(block.mean(0)).ravel()
    e[f"pct_{name}"] = np.asarray((block > 0).sum(0)).ravel() / m.sum() * 100
e["expression_vs_other_cells"] = e.mean_lineage - e.mean_other
sig = sig.merge(e, on="SYMBOL", how="left")

# ---- 4. Candidates ------------------------------------------------------------------------------
sig["expressed_in_lineage"] = sig[[f"pct_{c}" for c in LINEAGE]].max(axis=1) >= MIN_PCT
sig["few_bone_papers"] = sig.papers_bone <= FEW_PAPERS
sig["candidate"] = sig.expressed_in_lineage & sig.few_bone_papers
sig = sig.sort_values(["candidate", "ZSTAT"], ascending=[False, False])
sig["shortlist"] = False
sig.loc[sig[sig.candidate].head(SHORTLIST).index, "shortlist"] = True
cols = (["SYMBOL", "GENE", "CHR", "START", "STOP", "RANK", "ZSTAT", "P", "at_magma_floor",
         "papers_total", "papers_bone"]
        + [f"{p}_{c}" for c in LINEAGE for p in ("pct", "mean")]
        + ["pct_lineage", "mean_lineage", "mean_other", "expression_vs_other_cells",
           "expressed_in_lineage", "few_bone_papers", "candidate", "shortlist"])
sig[cols].to_csv("results/candidate_genes.tsv", sep="\t", index=False, float_format="%.4g")
say(f"{int(sig.candidate.sum())} genes pass all three filters: significant, expressed in at least "
    f"{MIN_PCT:.0f}% of osteoblast-lineage cells, and {FEW_PAPERS} or fewer bone papers")
show = ["SYMBOL", "CHR", "RANK", "ZSTAT", "papers_total", "papers_bone", "pct_Osteoblast",
        "pct_Osteoblast/Early Osteocyte", "expression_vs_other_cells"]
print(f"\nShortlist: the {SHORTLIST} most strongly associated of them\n"
      + sig[sig.shortlist][show].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
print("\nFor comparison, well-studied bone genes in the same list")
known = sig[sig.SYMBOL.isin(["RUNX2", "ESR1", "LRP5", "SOST", "WNT16", "TNFRSF11A", "SP7", "COL1A1"])]
print(known[show].to_string(index=False, float_format=lambda v: f"{v:.3g}"))

# ---- 5. Figure ------------------------------------------------------------------------------------
plt.rcParams.update({"font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 11, "axes.titlelocation": "left",
                     "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 200, "savefig.bbox": "tight"})
d = sig[sig.SYMBOL.isin(ad.var_names)].copy()
rng = np.random.default_rng(0)
d["y"] = d.papers_bone + 1 + rng.uniform(-0.22, 0.22, len(d)) * (d.papers_bone <= 2)   # separate the 0/1/2 bands
fig, ax = plt.subplots(figsize=(9.4, 6), layout="constrained")
rest, cand = d[~d.candidate], d[d.candidate & ~d.shortlist]
short = d[d.shortlist]
known_set = {"RUNX2", "ESR1", "LRP5", "SOST", "WNT16", "COL1A1", "TNFRSF11A", "SP7"}
kn = d[d.SYMBOL.isin(known_set)]
ax.scatter(rest.ZSTAT, rest.y, s=9, c="0.82", lw=0, label=f"Other significant genes ({len(rest)})")
ax.scatter(cand.ZSTAT, cand.y, s=13, c="#9DC6E0", lw=0, label=f"Expressed in osteoblast lineage, ≤{FEW_PAPERS} bone papers ({len(cand) + len(short)})")
ax.scatter(short.ZSTAT, short.y, s=44, c="#0072B2", lw=0, zorder=5, label=f"Shortlist: the {len(short)} most strongly associated")
ax.scatter(kn.ZSTAT, kn.y, s=52, fc="none", ec="#D55E00", lw=1.6, zorder=6, label="Well-known bone genes, for comparison")
ax.set_yscale("log")
ax.set_yticks([1, 2, 3, 6, 11, 51, 201, 1001], ["0", "1", "2", "5", "10", "50", "200", "1000"]); ax.minorticks_off()
ax.set_ylim(0.6, max(2500, d.y.max() * 2))
ax.set_xlim(d.ZSTAT.min() - 0.3, d.ZSTAT.max() + 0.9)

def place(rows, base, step, colour):
    """Write the names in a column at the side, each joined to its dot by a thin line."""
    rows = rows.sort_values("ZSTAT", ascending=False)
    for i, r in enumerate(rows.itertuples()):
        ax.annotate(r.SYMBOL, (r.ZSTAT, r.y), xytext=(ax.get_xlim()[1] - 0.15, base * step ** i),
                    textcoords="data", ha="right", va="center", fontsize=8.5, style="italic", color=colour,
                    arrowprops=dict(arrowstyle="-", color=colour, lw=0.6, alpha=0.55, shrinkB=3))

place(short.nlargest(10, "ZSTAT"), 0.78, 1.33, "#0f4c75")
place(kn.nlargest(8, "ZSTAT"), 2600, 0.52, "#D55E00")
ax.set(xlabel="Association with bone density (MAGMA z score)", ylabel="Published bone papers for this gene",
       title="Strongly associated with bone density, expressed in osteoblasts, hardly studied in bone")
fig.legend(loc="outside lower center", ncols=2, fontsize=9)
fig.savefig("figures/6_candidate_genes.png"); plt.close(fig)
say("saved results/candidate_genes.tsv and figures/6_candidate_genes.png")
