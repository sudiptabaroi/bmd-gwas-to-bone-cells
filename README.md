# Which human bone cells use the genes linked to bone density?

A genome-wide association study (GWAS) shows which genes are linked to a trait, but not which cells they act in. This project combines a public heel bone density GWAS (426,824 people) with single-cell RNA-seq from human femoral heads (19,073 mesenchymal cells, 12 donors) to ask which cell types use those genes more than expected by chance.

## How it works

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 420}}}%%
flowchart TD
    A["<b>Bone density GWAS</b><br/>Published results from<br/>426,824 people"]
    B["<b>Quality control</b><br/>7,435,355 SNPs kept"]
    M["<b>MAGMA: SNPs to genes</b><br/>18,120 genes tested<br/>2,531 significant"]
    L["<b>Bone density genes</b><br/>List A: all significant*<br/>List B: 1,000 genes"]
    X["<b>Single-cell RNA-seq</b><br/>Femoral heads<br/>12 donors (GSE253355)"]
    Y["<b>Annotated cells</b><br/>19,073 mesenchymal cells<br/>8 cell types"]
    S["<b>scDRS: score every cell</b><br/>Are these genes expressed<br/>more than 1,000 random<br/>gene lists?"]
    T["<b>Check 1: is it specific?</b><br/>Score the same cells<br/>for 73 other traits"]
    K["<b>Check 2: which genes?</b><br/>Remove known bone and<br/>osteoblast marker genes"]
    R["<b>Answer</b><br/>Bone density ranks 1st of 74<br/>traits in osteoblasts and<br/>osteoblast/early osteocytes"]

    A --> B --> M --> L --> S
    X --> Y --> S
    S --> T --> R
    S --> K --> R

    classDef gwas fill:#DCEBF7,stroke:#0072B2,color:#111
    classDef cell fill:#FCE5D4,stroke:#D55E00,color:#111
    classDef step fill:#F2F2F2,stroke:#666,color:#111
    classDef result fill:#DDF1E8,stroke:#009E73,color:#111
    class A,B,M,L gwas
    class X,Y cell
    class S,T,K step
    class R result
```

Blue: GWAS. Orange: single-cell data. Grey: analysis and checks. Green: result.  
*Outside the MHC, a region whose genes cannot be told apart reliably.

## Answer

**Osteoblasts and the osteoblast/early osteocyte cluster express the genes linked to bone density more strongly than expected by chance.**

- **What was measured:** for each cell, the average expression of the genes linked to bone density, compared with 1,000 random gene lists of similar expression level.
- **How specific it is:** the same test was run with gene lists for 73 other traits and diseases (such as height, cholesterol and schizophrenia), published by the authors of the scDRS method. In both cell types, the bone density genes scored higher than the genes of all 73 other traits.
- **How many genes it depends on:** in osteoblasts, removing 33 of the 2,190 bone density genes was enough to lose the result. These 33 are well-known bone genes and osteoblast marker genes. In the osteoblast/early osteocyte cluster, the result remained after removing the same 33 genes, but this cluster has only 98 cells.

![Bone density against 73 other traits](figures/4_trait_panel.png)

*How to read it: each row is a cell type and each small mark is one trait. Marks further right mean the cells express that trait's genes more strongly than random genes. Bone density (orange) is furthest right only in the two osteoblast rows.*

| Cell type | z, all significant genes | z, 1,000 genes | Rank of bone density among 74 traits | Conclusion |
|---|---|---|---|---|
| Osteoblast/Early Osteocyte (98 cells) | 6.7 | 6.8 | **1** | Linked, and the most robust; few cells |
| Osteoblast (2,297) | 5.9 | 5.1 | **1** | Linked, but dependent on 33 of 2,190 genes |
| Pre-osteoblast (4,300) | 4.2 | 3.1 | 3 | Weaker link |
| Stromal/Osteo-CAR (4,170) | 5.3 | 2.6 | 32 | **Not specific:** 58% of all traits pass here |
| Smooth muscle, fibroblast groups, Adipo-CAR | | | 27-68 | No specific link |

## Checks, with rules set before the scores were seen

| Check | Osteoblast | Osteoblast/Early Osteocyte |
|---|---|---|
| Scores above all 8 blood cell traits (unrelated controls) | 5.1 vs 0.2 at most | 6.8 vs 1.1 at most |
| In the top 5 of 74 traits | 1st | 1st |
| Still passes without well-known bone genes (two gene lists) | P = 0.002, 0.03 | P = 0.001, 0.001 |
| *No rule set:* also without the top 100 osteoblast marker genes | **No** (P = 0.14, 0.24) | Yes (P = 0.003, 0.004) |

**What the last row means.** Removing the well-known bone genes and the top 100 osteoblast marker genes takes out 33 of the 2,190 genes in the full list, and 26 of the 932 in the shorter list. Osteoblasts then no longer score higher than chance. Part of that drop is expected, because the test removes the genes that make osteoblasts distinctive. The osteoblast/early osteocyte cluster still scores higher than chance, but it has only 98 cells, and only 2 donors had 20 or more of them.

**A useful positive control.** All 8 blood cell traits passed in Adipo-CAR cells, which support blood formation in the marrow. That was expected before the scores were seen.

![Cell type scores and donors](figures/3_celltype_scores.png)

*How to read it: List A is all significant bone density genes; List B is a 1,000-gene version. Left: filled marks pass the test (FDR < 5%). Right: each grey dot is one donor with at least 20 cells of that type. Dots right of zero mean the cell type scores higher than that donor's other cell types. This panel shows whether donors agree; it is not a test of the link to bone density.*

## Candidate genes for follow-up

A GWAS points at hundreds of genes, most of which nobody has studied in bone. Step 8 asks which of them
are worth a closer look: strongly associated with bone density, **and** expressed in osteoblast-lineage
cells, **and** barely present in the bone literature.

Papers are counted from NCBI's curated gene-to-paper links rather than by searching the gene symbol as
text, so symbols that are also ordinary words (`EN1`, `MSRA`, `SEPT5`) cannot inflate the count. A paper
counts as a bone paper if it matches a fixed query of bone MeSH terms and phrases, written into
`scripts/08_candidate_genes.py`.

Of 2,401 significant genes outside the MHC, 1,678 have two or fewer bone papers, and **912 of those are
expressed in at least 10% of osteoblasts or early osteocyte-like cells**.

![Candidate genes](figures/6_candidate_genes.png)

### The ten strongest

| Gene | MAGMA rank | Papers | Of those, bone | % of osteoblasts | % of early osteocytes |
|---|---|---|---|---|---|
| *TMEM135* | 4 | 22 | 2 | 40 | 59 |
| *TANC1* | 8 | 79 | 0 | 57 | 82 |
| *PLXDC2* | 12 | 47 | 1 | 28 | 15 |
| *BCAS3* | 14 | 75 | 1 | 59 | 76 |
| *MSRA* | 19 | 83 | 0 | 20 | 28 |
| *EYA2* | 24 | 88 | 1 | 55 | 44 |
| *ADGRD1* | 25 | 41 | 0 | 28 | 78 |
| *RHPN2* | 26 | 52 | 1 | 5 | 36 |
| *ACYP2* | 27 | 74 | 1 | 41 | 57 |
| *CMIP* | 28 | 68 | 0 | 10 | 20 |

The full table of all 2,401 genes is in `results/candidate_genes.tsv`.

### Does the screen behave sensibly?

Genes already known in bone give a reference point, and they fall into three useful groups.

| Gene | Bone papers | % of osteoblasts | What it shows |
|---|---|---|---|
| *RUNX2* | 1,341 | 98 | Well studied and strongly expressed, as expected |
| *COL1A1* | 382 | 85 | The same |
| *ESR1* | 376 of 5,980 | 74 | Most of its papers are not about bone, and the count separates them |
| *TNFRSF11A* | 1,127 | 0.2 | An osteoclast receptor, correctly absent from these cells |
| *SOST* | 812 | 3.6 | A mature osteocyte gene, barely captured in this dataset |
| *WNT16* | 35 | 0.2 | A real bone gene that this filter would miss |

The last two rows are the honest warning: the expression filter has false negatives. Genes that act in cell
types this dataset does not capture well, or that are hard to detect, drop out even when they matter.

### What this list is, and is not

- **A screen, not evidence.** These genes are starting points for an experiment, not findings.
- **Few papers is not the same as unknown.** A gene named only in a GWAS supplementary table gets no curated
  paper link. A looser text search finds a few extra mentions for some of these genes.
- **The gene may be the wrong one.** MAGMA assigns SNPs to genes by position, and the causal gene can sit
  further away.
- **A knockout may not match the human effect.** These variants shift bone density slightly, so removing the
  gene entirely can give a much larger or quite different phenotype.

## A software problem worth knowing about

MAGMA gave 228 strong genes exactly the same P value, 5e-10, although some contain SNPs with P below 1e-100. They landed at ranks 1,091-1,318, so the usual "top 1,000 genes" list would have dropped `COL1A1`, `SFRP4` and `TNFRSF11B`. The likely cause is a limit in a backup calculation. The main analysis therefore uses **all** significant genes, and the 1,000-gene check places the tied genes first. This was decided before scoring any cells.

## Data check

![Quality control of the GWAS variants](figures/5_gwas_quality_control.png)

*Quality control. Most variants were removed because they are rare (4.4 million) or were not imputed reliably (1.9 million). The people had already been checked by the original study.*

![Manhattan plot](figures/2_bmd_manhattan.png)

*Each grey dot is a SNP. Significant SNPs less than 1 Mb apart are grouped into one region, and the orange dot is the SNP with the smallest P value in that region. Names show the gene nearest to the 12 strongest regions; the nearest gene is not always the one responsible.*

- 7,435,355 SNPs after filtering; 523 significant regions by simple 1 Mb grouping (the original study reports 515 loci).
- Genomic inflation (lambda) is 2.0. This is plausible for a trait influenced by thousands of SNPs in a very large sample, but lambda alone cannot rule out bias. LD score regression would be the next test.
- 2,531 of 18,120 genes are significant, including all 11 known bone genes checked.

## Method

| Step | Script |
|---|---|
| GWAS quality control, regions, QQ plot. Uses `P.NI`, the P value its authors recommend for bone density | `01_gwas_qc.py` |
| SNPs to genes with MAGMA (gene plus 10 kb each side, 1000 Genomes European LD) | `02_magma.sh` |
| Quality control figure and labelled Manhattan plot | `07_gwas_figures.py` |
| Export raw counts and labels from Seurat | `03_export_cells.R` |
| Score cells with scDRS against 1,000 random matched gene sets, adjusting for donor and genes detected | `04_score_cells.py` |
| Score 74 published trait gene lists in the same cells | `05_trait_panel.py`, `overnight.sh` |
| Compare traits, using groups fixed in advance in `trait_groups.tsv` | `06_compare_traits.py` |
| Candidate genes: association, expression in osteoblasts and bone literature | `08_candidate_genes.py` |

The scoring step was tested on artificial cells: it found a signal planted in osteoblasts and reported nothing when none was planted.

## Limitations

- This shows association, not cause.
- **Only mesenchymal cells were tested.** Osteoclasts are absent and mature osteocytes nearly so, so their importance cannot be judged here.
- Donors were osteoarthritis patients having hip replacement, not healthy volunteers.
- MAGMA assigns SNPs to genes by position. The gene a SNP really controls may be further away.
- The MHC region is excluded because its genes cannot be separated, which also drops a few candidates such as `COL11A2`.
- The GWAS measured heel bone by ultrasound in people of British ancestry. Results may differ at the hip or spine, or in other populations.
- Osteoblast lineage enrichment for bone density has been reported before, including in these cells ([2026 preprint](https://www.medrxiv.org/content/10.64898/2026.09.09.26362574v1)). This is a reproduction with extra checks, not a first discovery.

## Run it

Needs Linux, conda, R with SeuratObject, about 16 GB of RAM and 10 GB of disk. The annotated Seurat object comes from [human-femoral-head-stromal-atlas](https://github.com/sudiptabaroi/human-femoral-head-stromal-atlas).

```bash
conda env create -f environment.yml && conda env create -f environment-cells.yml
mkdir -p data && curl -L -o data/ebmd_gwas.txt.gz https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006979/Biobank2-British-Bmd-As-C-Gwas-SumStats.txt.gz
conda activate gwas  && python scripts/01_gwas_qc.py && bash scripts/02_magma.sh && python scripts/07_gwas_figures.py   # about 1 hour
Rscript scripts/03_export_cells.R path/to/annotated_seurat.rds
conda activate cells && python scripts/04_score_cells.py                              # about 10 minutes
bash scripts/overnight.sh path/to/trait_gene_lists                                    # about 4 hours
python scripts/06_compare_traits.py
python scripts/08_candidate_genes.py                                                  # about 1 minute
```

## Data and tools

- **GWAS:** Morris et al., *Nature Genetics* 2019, GWAS Catalog [GCST006979](https://www.ebi.ac.uk/gwas/studies/GCST006979)
- **Cells:** [GSE253355](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253355), Bandyopadhyay et al., *Cell* 2024
- **Trait gene lists and scDRS:** Zhang et al., *Nature Genetics* 2022, [figshare 19312583](https://doi.org/10.6084/m9.figshare.19312583)
- **MAGMA:** de Leeuw et al., *PLoS Computational Biology* 2015
- Related: [gwas-from-genotypes-1000g](https://github.com/sudiptabaroi/gwas-from-genotypes-1000g), a GWAS from raw genotypes tested against a known answer
- Code written with assistance from Claude (Anthropic)
