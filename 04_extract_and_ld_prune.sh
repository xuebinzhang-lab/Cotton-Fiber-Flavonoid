#!/usr/bin/env bash
set -euo pipefail

# Extract the final Panel-280 and generate the LD-pruned genotype dataset.

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PLINK="/home/data/liyuzhe/miniconda3/envs/gwas/bin/plink"
INPUT="${PROJECT}/inputs/Gh_383.maf0.05.int0.8"
KEEP="${PROJECT}/final_panel/panel280_keep.txt"
STRUCTURE="${PROJECT}/structure_analysis"

mkdir -p "${STRUCTURE}/admixture" "${STRUCTURE}/nj_tree" "${STRUCTURE}/plots"

"${PLINK}" --bfile "${INPUT}" --keep "${KEEP}" --make-bed \
  --out "${STRUCTURE}/panel280"

"${PLINK}" --bfile "${STRUCTURE}/panel280" \
  --indep-pairwise 100 25 0.2 \
  --out "${STRUCTURE}/panel280_LDpruned"

"${PLINK}" --bfile "${STRUCTURE}/panel280" \
  --extract "${STRUCTURE}/panel280_LDpruned.prune.in" \
  --make-bed \
  --out "${STRUCTURE}/admixture/panel280_LDpruned"
