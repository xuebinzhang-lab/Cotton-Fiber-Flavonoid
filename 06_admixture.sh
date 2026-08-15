#!/usr/bin/env bash
set -euo pipefail

# Estimate ancestry proportions for K = 2, 3, and 4 using ADMIXTURE.

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ADMIXTURE="/home/data/shawn/miniconda3/envs/gwas/bin/admixture"
STRUCTURE="${PROJECT}/structure_analysis/admixture"

cd "${STRUCTURE}"
for K in 2 3 4; do
  "${ADMIXTURE}" --cv -j16 --seed=20260731 \
    panel280_LDpruned.bed "${K}" \
    | tee "panel280_LDpruned.${K}.log"
done
