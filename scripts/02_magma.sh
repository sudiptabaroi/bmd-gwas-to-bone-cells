#!/usr/bin/env bash
# Step 2. Turn SNP results into one score per gene with MAGMA.
# Downloads (first run only, about 515 MB) come from the MAGMA authors:
#   program and gene list: github.com/cadeleeuw/MAGMA     reference data: zenodo.org/records/24716621
set -euo pipefail
M=data/magma; JOBS=${JOBS:-$(nproc)}; WINDOW=10; N=426824
mkdir -p "$M" work results
get(){ # url  file  md5
  [ -f "$M/$2" ] && echo "$3  $M/$2" | md5sum -c --quiet >/dev/null 2>&1 && return
  echo "downloading $2"; curl -sSfL --retry 5 -C - -o "$M/$2" "$1" || { rm -f "$M/$2"; curl -sSfL --retry 5 -o "$M/$2" "$1"; }
  echo "$3  $M/$2" | md5sum -c --quiet
}
G=https://raw.githubusercontent.com/cadeleeuw/MAGMA/main
get "$G/program/magma_v1.10_static.zip"  magma.zip         e01c9ec24c7dd96d2f95477080bf7ad4
get "$G/auxiliary/NCBI37.3.gene.loc"     NCBI37.3.gene.loc 1d4965f002978f969511dd3a5145ab9e
get "https://zenodo.org/records/24716621/files/g1000_eur.zip?download=1" g1000_eur.zip b1d7683fad0b02a9b3e5c192b5e2a9c3
[ -x "$M/magma" ] || { python -m zipfile -e "$M/magma.zip" "$M"; chmod +x "$M/magma"; }
[ -f "$M/g1000_eur.bed" ] || python -m zipfile -e "$M/g1000_eur.zip" "$M"

# 2a. Which SNPs belong to which gene? The gene itself plus 10 kb on each side.
"$M/magma" --annotate window=$WINDOW,$WINDOW --snp-loc "$M/g1000_eur.bim" --gene-loc "$M/NCBI37.3.gene.loc" \
  --out work/genes > work/magma_annotate.txt

# 2b. Combine each gene's SNPs into one P value, allowing for LD. Split into parts to use every CPU core.
rm -f work/bmd.batch*
for i in $(seq 1 "$JOBS"); do
  "$M/magma" --bfile "$M/g1000_eur" --pval work/magma_input.tsv use=SNP,P N=$N \
    --gene-annot work/genes.genes.annot --batch "$i" "$JOBS" --out work/bmd > "work/magma_part$i.txt" &
done
wait
if [ "$JOBS" -gt 1 ]; then "$M/magma" --merge work/bmd --out work/bmd > work/magma_merge.txt; fi
python scripts/gene_table.py
