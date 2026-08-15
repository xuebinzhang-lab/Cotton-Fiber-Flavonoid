#!/usr/bin/env bash
set -euo pipefail

# Calculate the first 20 genotype principal components from the LD-pruned set.

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PLINK="/home/data/liyuzhe/miniconda3/envs/gwas/bin/plink"
STRUCTURE="${PROJECT}/structure_analysis"

"${PLINK}" --bfile "${STRUCTURE}/admixture/panel280_LDpruned" \
  --pca 20 \
  --out "${STRUCTURE}/admixture/panel280_pca"
