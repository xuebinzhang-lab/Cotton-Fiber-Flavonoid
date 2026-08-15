#!/usr/bin/env Rscript

# Plot PCA, ADMIXTURE ancestry proportions, and the neighbor-joining tree
# using MyToolkits. This workflow generates the NJ tree only.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(cowplot)
  library(ape)
  library(ggtree)
})

# Patch the ggtree/ggplot2 compatibility issue in older ggtree releases.
if (exists("empty", envir = asNamespace("ggtree"), inherits = FALSE) &&
    exists("is_waiver", envir = asNamespace("ggplot2"), inherits = FALSE)) {
  empty_compat <- function(x) {
    is.null(x) || nrow(x) == 0 || ncol(x) == 0 || ggplot2:::is_waiver(x)
  }
  assignInNamespace("empty", empty_compat, ns = "ggtree")
}

all_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", all_args, value = TRUE)
script_dir <- if (length(file_arg)) dirname(sub("^--file=", "", file_arg[[1]])) else getwd()
project <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
structure_dir <- file.path(project, "structure_analysis")
admixture_dir <- file.path(structure_dir, "admixture")
nj_dir <- file.path(structure_dir, "nj_tree")
plot_dir <- file.path(structure_dir, "plots")
toolkit_dir <- "/home/data/shawn/01.src/02.script/MyToolkits/R"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(toolkit_dir, "AllClasses.R"))
source(file.path(toolkit_dir, "theme_mytoolkits.R"))
source(file.path(toolkit_dir, "admixture_class.R"))
source(file.path(toolkit_dir, "pca_class.R"))
source(file.path(toolkit_dir, "tree_class.R"))

group_colors <- c(G1 = "#E64B35", G2 = "#4DBBD5", G3 = "#3C5488")
admix_fam <- file.path(admixture_dir, "panel280_LDpruned.fam")
admix_prefix <- file.path(admixture_dir, "panel280_LDpruned")

admix <- read_admixture(admix_fam, admix_prefix, k_range = 2:4)
admix <- order_admix_accid(admix, ordered_by_k = 3)
group_info <- admix@group_info %>%
  mutate(Group = recode(Group, Group1 = "G1", Group2 = "G2", Group3 = "G3"))

# Assign a stable base color to each ADMIXTURE component according to its
# dominant K=3 group, so G1, G2, and G3 retain consistent colors across K.
component_colors <- character()
fam <- read.table(admix_fam, header = FALSE, stringsAsFactors = FALSE)
sample_groups <- group_info$Group[match(fam$V1, group_info$Accession)]
for (k in 2:4) {
  q <- read.table(paste0(admix_prefix, ".", k, ".Q"), header = FALSE)
  means <- sapply(q, function(x) tapply(x, sample_groups, mean, na.rm = TRUE))
  dominant_group <- apply(as.matrix(means), 2, function(x) names(which.max(x)))
  names(dominant_group) <- paste0("K", k, "_", seq_len(ncol(q)))
  component_colors[names(dominant_group)] <- unname(group_colors[dominant_group])
}

p_admix <- plot_admixture(admix, colors = component_colors) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1), expand = FALSE) +
  theme_bw(base_size = 7) +
  theme(panel.spacing = unit(4, "mm"), panel.grid = element_blank())

pca <- read_plink_pca(
  file.path(admixture_dir, "panel280_pca.eigenvec"),
  file.path(admixture_dir, "panel280_pca.eigenval"),
  group_info = group_info
)
p_pca <- plot_pca_2d(pca, pc_x = 1, pc_y = 2, colors = group_colors, ellipse = TRUE) +
  theme_bw(base_size = 7) +
  theme(aspect.ratio = 1)

# Convert the PLINK square distance matrix to an NJ tree with ape.
distance_file <- file.path(nj_dir, "panel280_LDpruned_NJ.mdist")
distance_ids <- read.table(
  file.path(nj_dir, "panel280_LDpruned_NJ.mdist.id"),
  header = FALSE,
  stringsAsFactors = FALSE
)[[1]]
distance_matrix <- as.matrix(read.table(distance_file, header = FALSE))
distance_matrix[!is.finite(distance_matrix)] <- 0
distance_matrix <- (distance_matrix + t(distance_matrix)) / 2
diag(distance_matrix) <- 0
rownames(distance_matrix) <- distance_ids
colnames(distance_matrix) <- distance_ids
nj_tree <- ape::ladderize(ape::nj(as.dist(distance_matrix)))
nj_file <- file.path(nj_dir, "panel280_LDpruned_NJ.nwk")
ape::write.tree(nj_tree, file = nj_file)

tree <- read_phylo_tree(nj_file, group_info = group_info, ladderize = TRUE)
p_nj <- plot_phylo_tree(tree, layout = "equal_angle", colors = group_colors, linewidth = 0.7) +
  theme_void() +
  theme(legend.position = "none", panel.border = element_blank())

ggsave(file.path(plot_dir, "panel280_PCA_PC1_PC2.png"), p_pca, width = 72, height = 72, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(plot_dir, "panel280_admixture_K2_K4.png"), p_admix, width = 100, height = 42, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(plot_dir, "panel280_NJ_tree.png"), p_nj, width = 72, height = 72, units = "mm", dpi = 300, bg = "white")

combined <- cowplot::plot_grid(
  p_admix,
  cowplot::plot_grid(p_pca, p_nj, ncol = 2, labels = c("B", "C")),
  ncol = 1,
  labels = c("A", "")
)
ggsave(file.path(plot_dir, "panel280_population_structure.png"), combined, width = 150, height = 150, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(plot_dir, "panel280_population_structure.pdf"), combined, width = 150, height = 150, units = "mm")
