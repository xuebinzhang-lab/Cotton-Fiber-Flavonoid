# GhMATE27 haplotype variation promotes cotton fiber elongation by decreasing catechin accumulation

This repository contains the analysis code associated with the study **“GhMATE27 haplotype variation promotes cotton fiber elongation by decreasing catechin accumulation.”**

The analyses follow the scientific progression of the study: constructing a cotton diversity panel optimized for fiber-flavonoid research, evaluating its efficiency for genome-wide association studies (GWAS), and investigating how disruption of **GhMATE27** affects flavonoid metabolism during cotton fiber development.

## Overview

The repository is organized into three main parts.

### Part I. Construction and characterization of the Panel-280 diversity panel

The first part constructs a new upland cotton diversity panel using both phenotypic and genotypic diversity.

Fiber-flavonoid profiles from 383 cotton accessions were used to represent phenotypic diversity, while genome-wide marker data were used to represent genotypic diversity. Distances derived from the two data types were normalized and combined into a composite distance matrix. This matrix was supplied to [Core Hunter 3](https://www.corehunter.org/) to select a representative subset of 280 accessions, referred to as **Panel-280**.

Population structure of Panel-280 was subsequently characterized using:

- principal component analysis (PCA);
- ADMIXTURE analysis; and
- a neighbor-joining tree based on genome-wide genetic distances.

The corresponding scripts are:

| Script | Analysis |
| --- | --- |
| `01_genotype_distance.sh` | Calculate pairwise genotype distances for the 383 accessions |
| `02_prepare_composite_distance.py` | Integrate genotype and fiber-flavonoid distances |
| `03_build_panel280_corehunter3.R` | Select Panel-280 with Core Hunter 3 |
| `04_extract_and_ld_prune.sh` | Extract Panel-280 genotypes and perform LD pruning |
| `05_pca.sh` | Perform genotype PCA |
| `06_admixture.sh` | Estimate population structure with ADMIXTURE |
| `07_nj_tree.sh` | Calculate genetic distances for neighbor-joining analysis |
| `08_plot_pca_structure_nj.R` | Visualize PCA, ADMIXTURE, and the neighbor-joining tree |

### Part II. Benchmarking Panel-280 for fiber-flavonoid GWAS

The second part evaluates whether Panel-280 improves the efficiency of GWAS-based gene discovery for key loci controlling fiber-flavonoid variation in upland cotton.

The same eight fiber flavonoids were analyzed in Panel-280 and the original 383-accession population (**Panel-383**):

```text
Apigenin  Catechin  Hesperidin  Morin
Naringenin  Phloretin  Quercetin  Rutin
```

The benchmark includes phenotype preparation, mixed-model GWAS with EMMAX, GEC-derived significance thresholds, association-peak detection, and comparison of flavonoid diversity and association signals between Panel-280 and Panel-383. The results show that the optimized subpanel retains the relevant diversity while providing greater power and efficiency for identifying fiber-flavonoid-associated loci and candidate genes.

Agronomic-trait and GhMATE27 haplotype analyses are also included to connect natural allelic variation with cotton fiber phenotypes.

The corresponding scripts are:

| Script | Analysis |
| --- | --- |
| `09_make_flavonoid_phenotypes.py` | Prepare log2-transformed flavonoid phenotypes for EMMAX |
| `10_run_flavonoid_gwas.py` | Run GWAS for the eight fiber flavonoids |
| `11_parse_gec_thresholds.py` | Parse GEC-derived GWAS thresholds |
| `12_call_flavonoid_peaks.py` | Identify suggestive and significant association peaks |
| `13_compare_flavonoid_diversity.py` | Compare flavonoid diversity between Panel-280 and Panel-383 |
| `14_plot_flavonoid_gwas_summary.R` | Summarize and visualize the GWAS benchmark |
| `15_blup_haplotype_analysis.R` | Analyze agronomic-trait BLUPs, GWAS results, and haplotype effects |
| `16_haplotype_trait_plot.R` | Visualize phenotypic differences among GhMATE27 haplotypes |

### Part III. Transcriptomic effects of GhMATE27 disruption

The third part investigates the molecular consequences of **GhMATE27** disruption during ovule and fiber development.

RNA-seq data from wild type and two GhMATE27 mutant lines (`GhMATE27_L02` and `GhMATE27_L16`) were analyzed at three developmental stages: 2, 5, and 15 days post anthesis (DPA). Each genotype-by-stage group contains three biological replicates, giving a total of 27 samples.

The transcriptome workflow performs read alignment and transcript quantification, followed by differential-expression and gene set enrichment analyses. These analyses were used to examine how GhMATE27 mutation alters gene-expression programs related to flavonoid metabolism and ROS-associated processes during ovule and fiber development.

The corresponding files are:

| File | Analysis |
| --- | --- |
| `17_config.yaml` | Configuration for reference files, samples, resources, and assembly mode |
| `18_Snakefile` | HISAT2 alignment, SAMtools processing, and StringTie quantification |
| `19_deseq2.R` | Differential-expression analysis between mutant and wild-type samples |
| `20_gsea.R` | GO gene set enrichment analysis, including targeted flavonoid-related terms |

The RNA-seq workflow supports annotation-guided assembly, de novo assembly, or both. Its principal outputs include sorted BAM files, assembled transcripts, raw gene/transcript count matrices, and TPM/FPKM abundance matrices. DESeq2 results are written under `results/differential_expression/`, and GSEA results are written under `results/gsea/`.

## Repository structure

```text
01–08   Panel-280 construction and population-structure analysis
09–16   Fiber-flavonoid GWAS benchmark and GhMATE27 haplotype analysis
17–20   RNA-seq quantification, differential expression, and GSEA
```

Only analysis code and configuration templates are included in this repository. Raw sequencing reads, genotype datasets, phenotype tables, reference genomes, intermediate files, and most generated results are not distributed here.

## Reproducing the analyses

The scripts are numbered in their intended execution order. Before running them, update the absolute paths to local software, input data, reference files, and output directories.

The population and GWAS analyses require PLINK, ADMIXTURE, Core Hunter 3, EMMAX, GEC, Python, R, and the plotting functions in [MyToolkits](https://github.com/ShawnWx2019/MyToolkits).

For RNA-seq analysis, prepare a tab-separated sample sheet containing `sample`, `r1`, and `r2` columns, edit `17_config.yaml`, and update the executable paths in `18_Snakefile`. The Snakefile reads `config.yaml`, so create a local working copy before execution:

```bash
cp 17_config.yaml config.yaml

snakemake --snakefile 18_Snakefile --dry-run
snakemake --snakefile 18_Snakefile \
  --jobs 24 \
  --resources mem_mb=450000
```

Differential-expression and enrichment analyses can then be run after preparing the matrices and metadata expected by the R scripts:

```bash
export GHMATE27_PROJECT_ROOT=/absolute/path/to/this/repository
Rscript 19_deseq2.R
Rscript 20_gsea.R
```

## Citation

If you use the code or workflow from this repository, please cite:

> Yu K, Wang X, Jia K-P, He S, Zhang J, Yang W, Wang S, Gao W, Li H, Wang W, Long L, Hu D, Wang Y, Jia J, Guo J, Pan Z, Li K, Zhu Z, Feng K, Zhang D, Du X, Zhang X, Miao Y. *GhMATE27 haplotype variation promotes cotton fiber elongation by decreasing catechin accumulation*. Manuscript.

Publication details, including the journal, year, volume, pages, and DOI, will be added when available.
