#!/usr/bin/env Rscript

# Build one 280-accession panel using only Core Hunter 3 and a precomputed
# genotype-metabolite composite distance matrix.

suppressPackageStartupMessages(library(corehunter))

args <- commandArgs(trailingOnly = TRUE)
seed <- if (length(args) >= 1) as.integer(args[[1]]) else 860634648L
all_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", all_args, value = TRUE)
script_dir <- if (length(file_arg)) dirname(sub("^--file=", "", file_arg[[1]])) else getwd()
project <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
distance_file <- file.path(project, "distance", "corehunter3_composite_distance.csv")
output_dir <- file.path(project, "final_panel")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(seed)
distance_data <- distances(file = distance_file)
core_data <- coreHunterData(distances = distance_data)
core_objective <- objective("EN", "PD", weight = 1)
core <- sampleCore(
  data = core_data,
  obj = core_objective,
  size = 280,
  mode = "fast",
  steps = 500,
  impr.steps = 100,
  verbose = FALSE
)

writeLines(core$sel, file.path(output_dir, "panel280_selected_ids.txt"))
write.table(
  data.frame(FID = core$sel, IID = core$sel),
  file.path(output_dir, "panel280_keep.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE,
)
writeLines(capture.output(print(core)), file.path(output_dir, "corehunter_result.txt"))
writeLines(c(
  paste0("seed\t", seed),
  paste0("selected_accessions\t", length(core$sel)),
  paste0("objective\tEN"),
  paste0("distance_measure\tPD"),
  paste0("EN_PD\t", format(core$EN$PD, digits = 16)),
  paste0("steps\t500"),
  paste0("improvement_steps\t100")
), file.path(output_dir, "panel280_metadata.tsv"))
