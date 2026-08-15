suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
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

load_inputs <- function() {
  count_path <- file.path(project_root, "data", "gene_count_matrix.tsv")
  tpm_path <- file.path(project_root, "data", "gene_tpm_matrix.tsv")
  metadata_path <- file.path(project_root, "config", "sample_metadata.tsv")
  contrast_path <- file.path(project_root, "config", "contrasts.tsv")

  assert_true(file.exists(count_path), paste("Missing input:", count_path))
  assert_true(file.exists(tpm_path), paste("Missing input:", tpm_path))
  counts_df <- read_tsv(count_path)
  tpm_df <- read_tsv(tpm_path)
  metadata <- read_tsv(metadata_path)
  contrasts <- read_tsv(contrast_path)

  assert_true(names(counts_df)[1] == "gene_id",
              "The first count-matrix column must be gene_id.")
  assert_true(names(tpm_df)[1] == "gene_id",
              "The first TPM-matrix column must be gene_id.")
  assert_true(!anyDuplicated(counts_df$gene_id),
              "Duplicated gene_id values in count matrix.")
  assert_true(!anyDuplicated(tpm_df$gene_id),
              "Duplicated gene_id values in TPM matrix.")
  assert_true(!anyDuplicated(metadata$sample_id),
              "Duplicated sample_id values in metadata.")
  assert_true(nrow(metadata) == 27L, "Exactly 27 samples are required.")
  assert_true(identical(names(counts_df)[-1], metadata$sample_id),
              "Count-matrix columns must exactly match metadata sample_id order.")
  assert_true(identical(names(tpm_df)[-1], metadata$sample_id),
              "TPM-matrix columns must exactly match metadata sample_id order.")
  assert_true(identical(counts_df$gene_id, tpm_df$gene_id),
              "Count and TPM matrices must contain identical gene_id rows in identical order.")

  count_values <- as.matrix(counts_df[, -1, drop = FALSE])
  storage.mode(count_values) <- "numeric"
  assert_true(!anyNA(count_values),
              "Count matrix contains missing or non-numeric values.")
  assert_true(all(count_values >= 0), "Count matrix contains negative values.")
  assert_true(all(abs(count_values - round(count_values)) < 1e-8),
              "DESeq2 requires integer raw counts.")

  tpm_values <- as.matrix(tpm_df[, -1, drop = FALSE])
  storage.mode(tpm_values) <- "numeric"
  assert_true(!anyNA(tpm_values),
              "TPM matrix contains missing or non-numeric values.")
  assert_true(all(tpm_values >= 0), "TPM matrix contains negative values.")

  stage_levels <- c("2DPA", "5DPA", "15DPA")
  genotype_levels <- c("WT", "GhMATE27_L02", "GhMATE27_L16")
  expected_design <- expand.grid(
    genotype = genotype_levels,
    stage = stage_levels,
    stringsAsFactors = FALSE
  )
  observed_design <- metadata |>
    dplyr::count(.data$genotype, .data$stage, name = "n")
  design_check <- dplyr::left_join(
    expected_design, observed_design, by = c("genotype", "stage")
  )
  assert_true(all(design_check$n == 3L),
              "Each genotype-by-stage group must contain three biological replicates.")
  assert_true(length(setdiff(unique(metadata$stage), stage_levels)) == 0L,
              "Unknown stage in metadata.")
  assert_true(length(setdiff(unique(metadata$genotype), genotype_levels)) == 0L,
              "Unknown genotype in metadata.")

  count_values <- count_values[, metadata$sample_id, drop = FALSE]
  rownames(count_values) <- counts_df$gene_id
  storage.mode(count_values) <- "integer"
  tpm_values <- tpm_values[, metadata$sample_id, drop = FALSE]
  rownames(tpm_values) <- tpm_df$gene_id

  metadata$stage <- factor(metadata$stage, levels = stage_levels)
  metadata$genotype <- factor(metadata$genotype, levels = genotype_levels)
  rownames(metadata) <- metadata$sample_id

  list(counts = count_values, tpm = tpm_values,
       metadata = metadata, contrasts = contrasts)
}

inputs <- load_inputs()
deg_root <- dir_create(project_root, "results", "differential_expression")

lfc_threshold <- log2(1.5)
deg_summary <- vector("list", nrow(inputs$contrasts))
dds_models <- vector("list", nrow(inputs$contrasts))
names(dds_models) <- inputs$contrasts$contrast_id

for (i in seq_len(nrow(inputs$contrasts))) {
  contrast_row <- inputs$contrasts[i, , drop = FALSE]
  contrast_id <- contrast_row$contrast_id
  sample_metadata <- inputs$metadata |>
    dplyr::filter(
      .data$stage == contrast_row$stage,
      .data$genotype %in% c(contrast_row$denominator, contrast_row$numerator)
    ) |>
    droplevels()
  sample_metadata$condition <- factor(
    as.character(sample_metadata$genotype),
    levels = c(contrast_row$denominator, contrast_row$numerator)
  )

  dds <- DESeqDataSetFromMatrix(
    countData = inputs$counts[, sample_metadata$sample_id, drop = FALSE],
    colData = sample_metadata,
    design = ~ condition
  )
  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]
  dds <- DESeq(dds, quiet = TRUE)

  result <- results(
    dds,
    contrast = c("condition", contrast_row$numerator, contrast_row$denominator),
    alpha = 0.05
  )
  result <- as.data.frame(result)
  result$gene_id <- rownames(result)
  numerator_samples <- sample_metadata$sample_id[
    sample_metadata$genotype == contrast_row$numerator
  ]
  denominator_samples <- sample_metadata$sample_id[
    sample_metadata$genotype == contrast_row$denominator
  ]
  result$mutant_mean_TPM <- rowMeans(
    inputs$tpm[result$gene_id, numerator_samples, drop = FALSE]
  )
  result$WT_mean_TPM <- rowMeans(
    inputs$tpm[result$gene_id, denominator_samples, drop = FALSE]
  )
  result <- result[, c(
    "gene_id", "mutant_mean_TPM", "WT_mean_TPM", "baseMean",
    "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"
  )]
  result$regulation <- dplyr::case_when(
    !is.na(result$padj) & result$padj < 0.05 &
      result$log2FoldChange > lfc_threshold ~ "up",
    !is.na(result$padj) & result$padj < 0.05 &
      result$log2FoldChange < -lfc_threshold ~ "down",
    TRUE ~ "not_significant"
  )
  result <- result[order(result$padj, -abs(result$log2FoldChange), na.last = TRUE), ]

  contrast_dir <- dir_create(deg_root, contrast_id)
  write_tsv(result, file.path(contrast_dir, paste0(contrast_id, "_all_genes.tsv")))
  write_tsv(
    result[result$regulation != "not_significant", , drop = FALSE],
    file.path(contrast_dir, paste0(contrast_id, "_DEGs.tsv"))
  )
  normalized_counts <- as.data.frame(counts(dds, normalized = TRUE), check.names = FALSE)
  normalized_counts <- cbind(gene_id = rownames(normalized_counts), normalized_counts)
  write_tsv(
    normalized_counts,
    file.path(contrast_dir, paste0(contrast_id, "_normalized_counts.tsv"))
  )
  dds_models[[contrast_id]] <- dds

  deg_summary[[i]] <- data.frame(
    contrast_id = contrast_id,
    stage = contrast_row$stage,
    numerator = contrast_row$numerator,
    denominator = contrast_row$denominator,
    tested_genes = sum(!is.na(result$pvalue)),
    padj_available = sum(!is.na(result$padj)),
    up = sum(result$regulation == "up"),
    down = sum(result$regulation == "down"),
    total_DEGs = sum(result$regulation != "not_significant")
  )
}

deg_summary <- dplyr::bind_rows(deg_summary)
write_tsv(deg_summary, file.path(deg_root, "DEG_summary.tsv"))
saveRDS(dds_models, file.path(deg_root, "DESeq2_models.rds"))

message("DESeq2 complete: ", nrow(deg_summary), " contrasts")
