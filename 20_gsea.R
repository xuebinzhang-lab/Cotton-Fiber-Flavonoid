suppressPackageStartupMessages({
  library(clusterProfiler)
  library(dplyr)
  library(tidyr)
})

project_root <- Sys.getenv("GHMATE27_PROJECT_ROOT", unset = normalizePath(getwd()))

dir_create <- function(...) {
  path <- file.path(...)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

read_tsv <- function(path) {
  data.table::fread(path, sep = "\t", data.table = FALSE, check.names = FALSE)
}

write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
}

assert_true <- function(value, message) {
  if (!isTRUE(value)) stop(message, call. = FALSE)
}

gsea_root <- dir_create(project_root, "results", "gsea")
contrasts <- read_tsv(file.path(project_root, "config", "contrasts.tsv"))
term2gene <- read_tsv(file.path(project_root, "data", "go_term2gene.tsv"))
term2name <- read_tsv(file.path(project_root, "data", "go_term2name.tsv"))

assert_true(identical(names(term2gene), c("term_id", "gene_id")),
            "go_term2gene.tsv must contain term_id and gene_id columns.")
assert_true(identical(names(term2name), c("term_id", "term_name")),
            "go_term2name.tsv must contain term_id and term_name columns.")
assert_true(!anyDuplicated(term2gene), "Duplicated term-to-gene pairs detected.")

all_gsea <- vector("list", nrow(contrasts))

for (i in seq_len(nrow(contrasts))) {
  contrast_row <- contrasts[i, , drop = FALSE]
  contrast_id <- contrast_row$contrast_id
  deg_path <- file.path(
    project_root, "results", "differential_expression", contrast_id,
    paste0(contrast_id, "_all_genes.tsv")
  )
  deg <- read_tsv(deg_path)

  ranked <- deg$log2FoldChange
  names(ranked) <- deg$gene_id
  ranked <- ranked[is.finite(ranked)]
  # Gene ID is an explicit secondary key so tied log2 fold changes are ordered
  # deterministically across operating systems and repeated runs.
  ranked <- ranked[order(-ranked, names(ranked))]

  set.seed(20260815)
  gsea_result <- GSEA(
    geneList = ranked,
    TERM2GENE = term2gene,
    TERM2NAME = term2name,
    minGSSize = 10,
    maxGSSize = 500,
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    eps = 1e-10,
    seed = TRUE,
    by = "fgsea",
    nPermSimple = 10000,
    verbose = FALSE
  )

  gsea_df <- as.data.frame(gsea_result)
  if (nrow(gsea_df) > 0L) {
    names(gsea_df)[names(gsea_df) == "ID"] <- "term_id"
    names(gsea_df)[names(gsea_df) == "Description"] <- "term_name"
    names(gsea_df)[names(gsea_df) == "pvalue"] <- "nominal_p"
    names(gsea_df)[names(gsea_df) == "p.adjust"] <- "FDR"
    gsea_df <- gsea_df |>
      dplyr::mutate(
        contrast_id = contrast_id,
        stage = contrast_row$stage,
        genotype = contrast_row$numerator,
        .before = 1
      )
  }
  all_gsea[[i]] <- gsea_df
  write_tsv(gsea_df, file.path(gsea_root, paste0(contrast_id, "_GO_GSEA.tsv")))
}

all_gsea <- dplyr::bind_rows(all_gsea)
write_tsv(all_gsea, file.path(gsea_root, "all_contrasts_GO_GSEA.tsv"))

target_terms <- read_tsv(file.path(project_root, "config", "target_go_terms.tsv"))
target_grid <- tidyr::crossing(
  contrasts[, c("contrast_id", "stage", "numerator")],
  target_terms
)
names(target_grid)[names(target_grid) == "numerator"] <- "genotype"

targeted <- target_grid |>
  dplyr::left_join(
    all_gsea |>
      dplyr::select(
        .data$contrast_id, .data$term_id, .data$setSize,
        .data$enrichmentScore, .data$NES, .data$nominal_p,
        .data$FDR, .data$rank, .data$leading_edge,
        .data$core_enrichment
      ),
    by = c("contrast_id", "term_id")
  ) |>
  dplyr::mutate(
    FDR_significant = !is.na(.data$FDR) & .data$FDR < 0.05,
    nominal_significance = dplyr::case_when(
      !is.na(.data$nominal_p) & .data$nominal_p < 0.01 ~ "**",
      !is.na(.data$nominal_p) & .data$nominal_p < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

write_tsv(targeted, file.path(gsea_root, "Figure5b_targeted_flavonoid_GO_GSEA.tsv"))
message("GO GSEA complete: ", nrow(all_gsea), " contrast-term results")
