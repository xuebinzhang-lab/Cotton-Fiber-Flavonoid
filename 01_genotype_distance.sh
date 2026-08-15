#!/usr/bin/env bash
set -euo pipefail

# Calculate the genotype distance matrix for the 383-accession input panel.

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PLINK="/home/data/liyuzhe/miniconda3/envs/gwas/bin/plink"
INPUT="${PROJECT}/inputs/Gh_383.maf0.05.int0.8"
DISTANCE="${PROJECT}/distance"

mkdir -p "${DISTANCE}"

"${PLINK}" --bfile "${INPUT}" \
  --distance square 1-ibs \
  --out "${DISTANCE}/geno383_1ibs"
