#!/usr/bin/env bash
set -euo pipefail

# Calculate the PLINK 1-IBS distance matrix used to construct the NJ tree.

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PLINK="/home/data/liyuzhe/miniconda3/envs/gwas/bin/plink"
STRUCTURE="${PROJECT}/structure_analysis"

"${PLINK}" --bfile "${STRUCTURE}/admixture/panel280_LDpruned" \
  --distance square 1-ibs \
  --out "${STRUCTURE}/nj_tree/panel280_LDpruned_NJ"
