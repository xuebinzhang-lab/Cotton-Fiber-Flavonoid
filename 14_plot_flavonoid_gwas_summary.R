#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(ggplot2)
  library(tibble)
  library(readr)
  library(scales)
})

root <- "/home/data/shawn/10.Gh_383_GWAS"
final_dir <- file.path(root, "FINAL_panel280")
work_dir <- file.path(final_dir, "09_flavonoid_log2_gwas")
summary_dir <- file.path(work_dir, "summary")
div_dir <- file.path(work_dir, "diversity_simple")
toolkit <- "/home/data/shawn/01.src/02.script/MyToolkits/R"

dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(div_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(toolkit, "AllClasses.R"))
source(file.path(toolkit, "theme_mytoolkits.R"))
source(file.path(toolkit, "read_emmax_result.R"))
source(file.path(toolkit, "plot_emmax_manhattan.R"))
source(file.path(toolkit, "plot_emmax_qq.R"))
source(file.path(toolkit, "stat_descriptive.R"))
source(file.path(toolkit, "methods-DescriptiveStat.R"))

threshold_file <- file.path(final_dir, "00_config", "GEC_thresholds.tsv")
thresholds <- read.delim(threshold_file, check.names = FALSE)
suggestive_log10 <- thresholds$minus_log10_p[thresholds$threshold == "suggestive"]
suggestive_p <- thresholds$p[thresholds$threshold == "suggestive"]

read_flav <- function(path) {
  df <- read.delim(path, check.names = FALSE, row.names = 1)
  df[] <- lapply(df, function(x) as.numeric(gsub(",", "", gsub('"', "", as.character(x)))))
  df
}

# ------------------------------------------------------------------------------
# GWAS plots and summary
# ------------------------------------------------------------------------------

plot_gwas_one <- function(panel_name, trait) {
  panel_dir <- if (panel_name == "panel280") "280" else "383"
  trait_dir <- file.path(work_dir, panel_dir, trait)
  ps_file <- file.path(trait_dir, sprintf("%s_%s_log2.ps", panel_name, trait))
  if (!file.exists(ps_file)) stop("Missing GWAS result: ", ps_file)

  gwas <- read_emmax_result(ps_file)
  out_prefix <- file.path(trait_dir, sprintf("%s_%s_log2", panel_name, trait))

  top50 <- gwas %>%
    mutate(minus_log10_p = -log10(P)) %>%
    arrange(P) %>%
    slice_head(n = 50)
  write.csv(top50, paste0(out_prefix, "_top50.csv"), row.names = FALSE)

  manhattan_file <- paste0(out_prefix, "_manhattan.png")
  qq_file <- paste0(out_prefix, "_qq.png")
  if (!file.exists(manhattan_file)) {
    man <- plot_emmax_manhattan(
      gwas,
      trait_name = trait,
      threshold = suggestive_log10,
      sample_rate = 0.35,
      point_size_min = 0.25,
      point_size_max = 1.1
    )
    ggsave(manhattan_file, man, width = 12, height = 4.8, dpi = 300)
  }
  if (!file.exists(qq_file)) {
    qq <- plot_emmax_qq(
      gwas,
      trait_name = trait,
      threshold = suggestive_p,
      point_size = 0.55,
      point_alpha = 0.5
    )
    ggsave(qq_file, qq, width = 5.2, height = 5.0, dpi = 300)
  }

  tibble(
    panel = panel_name,
    trait = trait,
    snps_tested = nrow(gwas),
    top_snp = top50$SNP[1],
    min_p = top50$P[1],
    top_minus_log10_p = top50$minus_log10_p[1],
    n_p_lt_suggestive = sum(gwas$P < suggestive_p, na.rm = TRUE),
    n_p_lt_1e_6 = sum(gwas$P < 1e-6, na.rm = TRUE),
    manhattan = manhattan_file,
    qq = qq_file
  )
}

traits <- c("Apigenin", "Catechin", "Hesperidin", "Morin", "Naringenin", "Phloretin", "Quercetin", "Rutin")

gwas_summary <- tidyr::expand_grid(panel = c("panel280", "panel383"), trait = traits) %>%
  pmap_dfr(function(panel, trait) plot_gwas_one(panel, trait))

write.csv(gwas_summary, file.path(summary_dir, "panel280_383_flavonoid_log2_gwas_summary.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Descriptive statistics
# ------------------------------------------------------------------------------

flav_raw <- read_flav(file.path(root, "fiber-flavonoid-all.txt")) %>%
  rownames_to_column("Accession")
selected <- read.table(file.path(final_dir, "01_panel", "selected_ids.txt"), header = FALSE, stringsAsFactors = FALSE)[[1]]

make_panel_long <- function(panel_name, ids) {
  flav_raw %>%
    filter(Accession %in% ids) %>%
    pivot_longer(-Accession, names_to = "Trait", values_to = "Raw") %>%
    mutate(
      Panel = panel_name,
      Log2 = ifelse(!is.na(Raw) & Raw > 0, log2(Raw), NA_real_)
    )
}

long_df <- bind_rows(
  make_panel_long("383", flav_raw$Accession),
  make_panel_long("280", selected)
) %>%
  mutate(
    Trait = factor(Trait, levels = traits),
    Panel = factor(Panel, levels = c("383", "280"))
  )

stat_one <- function(Panel, Trait, Scale) {
  x <- long_df %>%
    filter(Panel == .env$Panel, Trait == .env$Trait) %>%
    pull(.data[[Scale]])
  obj <- stat_descriptive(sprintf("%s_%s_%s", Panel, Trait, Scale), x, na.omit = TRUE)
  get_stat_table(obj) %>%
    mutate(
      Panel = Panel,
      Trait = Trait,
      Scale = Scale,
      missing = sum(is.na(x)),
      .before = 1
    )
}

desc_stats <- tidyr::expand_grid(
  Panel = c("383", "280"),
  Trait = traits,
  Scale = c("Raw", "Log2")
) %>%
  pmap_dfr(stat_one)

write.csv(desc_stats, file.path(summary_dir, "panel280_383_flavonoid_descriptive_stats_mytoolkits.csv"), row.names = FALSE)

log_stats <- desc_stats %>%
  filter(Scale == "Log2") %>%
  select(Panel, Trait, num, mean, sd, cv, min, max, missing)

div_metric <- log_stats %>%
  select(Panel, Trait, sd, cv, min, max) %>%
  pivot_wider(names_from = Panel, values_from = c(sd, cv, min, max), names_sep = "_") %>%
  mutate(
    sd_ratio_280_vs_383 = sd_280 / sd_383,
    cv_ratio_280_vs_383 = cv_280 / cv_383,
    range_383 = max_383 - min_383,
    range_280 = max_280 - min_280,
    range_ratio_280_vs_383 = range_280 / range_383
  )

write.csv(div_metric, file.path(div_dir, "panel280_vs383_log2_trait_diversity_metrics.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Distribution plots
# ------------------------------------------------------------------------------

distribution_plot <- ggplot(long_df, aes(x = Trait, y = Log2, fill = Panel, color = Panel)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.35, position = position_dodge(width = 0.78), width = 0.62) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.78), alpha = 0.35, size = 0.7) +
  scale_fill_manual(values = c("383" = "#999999", "280" = "#E64B35")) +
  scale_color_manual(values = c("383" = "#666666", "280" = "#E64B35")) +
  theme_bw() +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(x = NULL, y = expression(log[2]("peak area")), fill = "Panel", color = "Panel")

ggsave(file.path(div_dir, "panel280_vs383_log2_flavonoid_distribution.png"), distribution_plot, width = 10, height = 5.5, dpi = 300)

metric_long <- div_metric %>%
  select(Trait, sd_ratio_280_vs_383, cv_ratio_280_vs_383, range_ratio_280_vs_383) %>%
  pivot_longer(-Trait, names_to = "Metric", values_to = "Ratio") %>%
  mutate(
    Metric = recode(
      Metric,
      sd_ratio_280_vs_383 = "SD ratio",
      cv_ratio_280_vs_383 = "CV ratio",
      range_ratio_280_vs_383 = "Range ratio"
    ),
    Trait = factor(Trait, levels = traits)
  )

metric_plot <- ggplot(metric_long, aes(x = Trait, y = Ratio, fill = Metric)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey35") +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  scale_fill_manual(values = c("SD ratio" = "#4DBBD5", "CV ratio" = "#3C5488", "Range ratio" = "#E64B35")) +
  theme_bw() +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(x = NULL, y = "Panel 280 / Panel 383", fill = NULL)

ggsave(file.path(div_dir, "panel280_vs383_simple_diversity_ratio.png"), metric_plot, width = 10, height = 5.2, dpi = 300)

percent_long <- div_metric %>%
  select(Trait, sd_ratio_280_vs_383, cv_ratio_280_vs_383, range_ratio_280_vs_383) %>%
  pivot_longer(-Trait, names_to = "Metric", values_to = "Ratio") %>%
  mutate(
    Percent_change = (Ratio - 1) * 100,
    Metric = recode(
      Metric,
      sd_ratio_280_vs_383 = "SD",
      cv_ratio_280_vs_383 = "CV",
      range_ratio_280_vs_383 = "Range"
    ),
    Trait = factor(Trait, levels = traits)
  )

percent_plot <- ggplot(percent_long, aes(x = Trait, y = Percent_change, fill = Metric)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  geom_text(
    aes(label = sprintf("%+.1f%%", Percent_change)),
    position = position_dodge(width = 0.75),
    vjust = ifelse(percent_long$Percent_change >= 0, -0.25, 1.15),
    size = 3
  ) +
  scale_fill_manual(values = c("SD" = "#4DBBD5", "CV" = "#3C5488", "Range" = "#E64B35")) +
  theme_bw() +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(x = NULL, y = "Change in Panel 280 relative to Panel 383", fill = NULL)

ggsave(file.path(div_dir, "panel280_vs383_simple_diversity_percent_change.png"), percent_plot, width = 11, height = 5.5, dpi = 300)

# ------------------------------------------------------------------------------
# Multivariate distance from 383 center
# ------------------------------------------------------------------------------

wide_log <- long_df %>%
  select(Panel, Accession, Trait, Log2) %>%
  pivot_wider(names_from = Trait, values_from = Log2)

matrix_383 <- wide_log %>% filter(Panel == "383") %>% select(all_of(traits))
trait_median <- apply(matrix_383, 2, median, na.rm = TRUE)
trait_mean <- apply(matrix_383, 2, mean, na.rm = TRUE)
trait_sd <- apply(matrix_383, 2, sd, na.rm = TRUE)

z_df <- wide_log
for (tr in traits) {
  v <- z_df[[tr]]
  v[is.na(v)] <- trait_median[[tr]]
  z_df[[tr]] <- (v - trait_mean[[tr]]) / trait_sd[[tr]]
}
z_df$Distance_to_383_center <- sqrt(rowSums(as.matrix(z_df[, traits])^2))

dist_summary <- z_df %>%
  group_by(Panel) %>%
  summarise(
    n = n(),
    mean_distance = mean(Distance_to_383_center),
    median_distance = median(Distance_to_383_center),
    q75_distance = quantile(Distance_to_383_center, 0.75),
    .groups = "drop"
  )

write.csv(dist_summary, file.path(div_dir, "panel280_vs383_multivariate_distance_summary.csv"), row.names = FALSE)

dist_plot <- ggplot(z_df, aes(x = Panel, y = Distance_to_383_center, fill = Panel, color = Panel)) +
  geom_boxplot(width = 0.45, outlier.shape = NA, alpha = 0.35) +
  geom_jitter(width = 0.12, alpha = 0.45, size = 1) +
  scale_fill_manual(values = c("383" = "#999999", "280" = "#E64B35")) +
  scale_color_manual(values = c("383" = "#666666", "280" = "#E64B35")) +
  theme_bw() +
  theme(legend.position = "none") +
  labs(x = NULL, y = "Distance from 383 flavonoid center")

ggsave(file.path(div_dir, "panel280_vs383_flavonoid_center_distance.png"), dist_plot, width = 5.2, height = 4.8, dpi = 300)

# ------------------------------------------------------------------------------
# Distribution diagnostics (spread, shape, density, QQ, PCA)
# ------------------------------------------------------------------------------

stats <- desc_stats
log_stats_full <- stats %>%
  filter(Scale == "Log2") %>%
  select(Panel, Trait, num, mean, sd, cv, skew, kurt) %>%
  mutate(Panel = as.character(Panel))

compare_stats <- log_stats_full %>%
  pivot_wider(names_from = Panel, values_from = c(num, mean, sd, cv, skew, kurt), names_sep = "_") %>%
  mutate(
    sd_ratio = sd_280 / sd_383,
    cv_ratio = cv_280 / cv_383,
    mean_delta = mean_280 - mean_383,
    abs_skew_delta = abs(skew_280) - abs(skew_383),
    abs_kurt_delta = abs(kurt_280) - abs(kurt_383),
    skew_direction = ifelse(abs_skew_delta < 0, "Closer to symmetry", "More skewed"),
    kurt_direction = ifelse(abs_kurt_delta < 0, "Closer to normal kurtosis", "More heavy/light-tailed")
  )
write.csv(compare_stats, file.path(summary_dir, "panel280_383_log2_distribution_stat_comparison.csv"), row.names = FALSE)

ratio_long <- compare_stats %>%
  select(Trait, sd_ratio, cv_ratio, abs_skew_delta, abs_kurt_delta) %>%
  pivot_longer(-Trait, names_to = "Metric", values_to = "Value") %>%
  mutate(
    Trait = factor(Trait, levels = traits),
    Metric = recode(
      Metric,
      sd_ratio = "SD ratio",
      cv_ratio = "CV ratio",
      abs_skew_delta = "|skew| delta",
      abs_kurt_delta = "|kurt| delta"
    )
  )

p_spread <- ratio_long %>%
  filter(Metric %in% c("SD ratio", "CV ratio")) %>%
  ggplot(aes(Trait, Value, fill = Metric)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey35") +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  scale_fill_manual(values = c("SD ratio" = "#4DBBD5", "CV ratio" = "#E64B35")) +
  theme_bw() +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(x = NULL, y = "Panel 280 / Panel 383", fill = NULL)
ggsave(file.path(div_dir, "panel280_vs383_log2_spread_ratio.png"), p_spread, width = 10, height = 5.2, dpi = 300)

p_spread_neutral <- ratio_long %>%
  filter(Metric %in% c("SD ratio", "CV ratio")) %>%
  ggplot(aes(Trait, Value, fill = Metric)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.35) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68, alpha = 0.92) +
  scale_y_continuous(limits = c(0, 1.18), expand = expansion(mult = c(0, 0.03))) +
  scale_fill_manual(values = c("SD ratio" = "#6B9AC4", "CV ratio" = "#8E8E8E")) +
  theme_bw() +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(x = NULL, y = "Panel 280 / Panel 383", fill = NULL)
ggsave(file.path(div_dir, "panel280_vs383_log2_spread_ratio_neutral.png"), p_spread_neutral, width = 10, height = 5.2, dpi = 300)

priority_traits <- c("Rutin", "Phloretin", "Morin")
highlight_long <- compare_stats %>%
  transmute(
    Trait,
    `SD ratio` = sd_ratio,
    `CV ratio` = cv_ratio,
    `|skew| reduction` = -abs_skew_delta,
    `|kurt| reduction` = -abs_kurt_delta
  ) %>%
  pivot_longer(-Trait, names_to = "Metric", values_to = "Value") %>%
  mutate(
    Trait = factor(Trait, levels = traits),
    Metric = factor(Metric, levels = c("SD ratio", "CV ratio", "|skew| reduction", "|kurt| reduction")),
    Highlight = ifelse(Trait %in% priority_traits, "Distribution-shape improved", "Other traits")
  )

p_conclusion <- ggplot(highlight_long, aes(Trait, Value, fill = Highlight)) +
  geom_hline(data = tibble(Metric = factor(c("SD ratio", "CV ratio"), levels = levels(highlight_long$Metric))),
             aes(yintercept = 1), linetype = "dashed", color = "grey45", linewidth = 0.35, inherit.aes = FALSE) +
  geom_hline(data = tibble(Metric = factor(c("|skew| reduction", "|kurt| reduction"), levels = levels(highlight_long$Metric))),
             aes(yintercept = 0), linetype = "dashed", color = "grey45", linewidth = 0.35, inherit.aes = FALSE) +
  geom_col(width = 0.68, alpha = 0.94) +
  facet_wrap(~Metric, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("Distribution-shape improved" = "#E64B35", "Other traits" = "#8E8E8E")) +
  theme_bw() +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(x = NULL, y = NULL, fill = NULL)
ggsave(file.path(div_dir, "panel280_vs383_distribution_conclusion_summary.png"), p_conclusion, width = 11, height = 7.2, dpi = 300)

p_shape <- ratio_long %>%
  filter(Metric %in% c("|skew| delta", "|kurt| delta")) %>%
  ggplot(aes(Trait, Value, fill = Metric)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35") +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  scale_fill_manual(values = c("|skew| delta" = "#3C5488", "|kurt| delta" = "#00A087")) +
  theme_bw() +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1)) +
  labs(x = NULL, y = "Panel 280 - Panel 383", fill = NULL)
ggsave(file.path(div_dir, "panel280_vs383_log2_shape_delta.png"), p_shape, width = 10, height = 5.2, dpi = 300)

p_raw_density <- long_df %>%
  filter(!is.na(Raw), Raw > 0) %>%
  ggplot(aes(Raw, color = Panel, fill = Panel)) +
  geom_density(alpha = 0.18, linewidth = 0.55, adjust = 1.0) +
  scale_x_log10() +
  scale_color_manual(values = c("383" = "#666666", "280" = "#E64B35")) +
  scale_fill_manual(values = c("383" = "#999999", "280" = "#E64B35")) +
  facet_wrap(~Trait, scales = "free", ncol = 4) +
  theme_bw() +
  theme(panel.grid.minor = element_blank()) +
  labs(x = "Raw peak area (log10 axis)", y = "Density", color = "Panel", fill = "Panel")
ggsave(file.path(div_dir, "panel280_vs383_raw_density_log10_axis.png"), p_raw_density, width = 11, height = 6.6, dpi = 300)

p_log_density <- long_df %>%
  filter(!is.na(Log2)) %>%
  ggplot(aes(Log2, color = Panel, fill = Panel)) +
  geom_density(alpha = 0.18, linewidth = 0.55, adjust = 1.0) +
  scale_color_manual(values = c("383" = "#666666", "280" = "#E64B35")) +
  scale_fill_manual(values = c("383" = "#999999", "280" = "#E64B35")) +
  facet_wrap(~Trait, scales = "free", ncol = 4) +
  theme_bw() +
  theme(panel.grid.minor = element_blank()) +
  labs(x = expression(log[2]("peak area")), y = "Density", color = "Panel", fill = "Panel")
ggsave(file.path(div_dir, "panel280_vs383_log2_density.png"), p_log_density, width = 11, height = 6.6, dpi = 300)

normality <- long_df %>%
  filter(!is.na(Log2)) %>%
  group_by(Panel, Trait) %>%
  summarise(
    n = n(),
    shapiro_w = ifelse(n() >= 3, shapiro.test(Log2)$statistic, NA_real_),
    shapiro_p = ifelse(n() >= 3, shapiro.test(Log2)$p.value, NA_real_),
    .groups = "drop"
  ) %>%
  mutate(
    shapiro_p_fdr = p.adjust(shapiro_p, method = "BH"),
    normal_at_0.05 = shapiro_p >= 0.05
  )
write.csv(normality, file.path(summary_dir, "panel280_383_log2_normality_shapiro.csv"), row.names = FALSE)

p_qq <- long_df %>%
  filter(!is.na(Log2)) %>%
  ggplot(aes(sample = Log2, color = Panel)) +
  stat_qq(size = 0.45, alpha = 0.55) +
  stat_qq_line(linewidth = 0.45) +
  scale_color_manual(values = c("383" = "#666666", "280" = "#E64B35")) +
  facet_wrap(~Trait, scales = "free", ncol = 4) +
  theme_bw() +
  theme(panel.grid.minor = element_blank()) +
  labs(x = "Theoretical quantiles", y = expression(log[2]("peak area quantiles")), color = "Panel")
ggsave(file.path(div_dir, "panel280_vs383_log2_qq_normality.png"), p_qq, width = 11, height = 6.6, dpi = 300)

# PCA space
pca_input <- wide_log
for (tr in traits) {
  v <- pca_input[[tr]]
  v[is.na(v)] <- trait_median[[tr]]
  pca_input[[tr]] <- v
}

pca_obj <- prcomp(pca_input %>% select(all_of(traits)), center = TRUE, scale. = TRUE)
pca_scores <- as.data.frame(pca_obj$x[, 1:4, drop = FALSE]) %>%
  mutate(Panel = pca_input$Panel, Accession = pca_input$Accession)
pca_var <- (pca_obj$sdev^2) / sum(pca_obj$sdev^2)

center_383 <- colMeans(pca_scores[pca_scores$Panel == "383", c("PC1", "PC2")])
pca_scores <- pca_scores %>%
  mutate(distance_PC12_to_383_center = sqrt((PC1 - center_383[["PC1"]])^2 + (PC2 - center_383[["PC2"]])^2))

p_pca <- ggplot(pca_scores, aes(PC1, PC2, color = Panel, fill = Panel)) +
  stat_ellipse(type = "norm", geom = "polygon", alpha = 0.12, linewidth = 0.4) +
  geom_point(size = 1.35, alpha = 0.72) +
  scale_color_manual(values = c("383" = "#666666", "280" = "#E64B35")) +
  scale_fill_manual(values = c("383" = "#999999", "280" = "#E64B35")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank()) +
  labs(
    x = sprintf("PC1 (%.1f%%)", 100 * pca_var[1]),
    y = sprintf("PC2 (%.1f%%)", 100 * pca_var[2]),
    color = "Panel",
    fill = "Panel"
  )
ggsave(file.path(div_dir, "panel280_vs383_log2_flavonoid_pca_space.png"), p_pca, width = 6.6, height = 5.6, dpi = 300)

p_pca_dist <- ggplot(pca_scores, aes(Panel, distance_PC12_to_383_center, fill = Panel)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.55) +
  geom_jitter(width = 0.16, size = 0.75, alpha = 0.4) +
  scale_fill_manual(values = c("383" = "#999999", "280" = "#E64B35")) +
  theme_bw() +
  theme(panel.grid.major.x = element_blank(), legend.position = "none") +
  labs(x = NULL, y = "Distance to Panel 383 center in PC1-PC2 space")
ggsave(file.path(div_dir, "panel280_vs383_log2_flavonoid_pca_distance.png"), p_pca_dist, width = 5.4, height = 5.2, dpi = 300)

pca_summary <- pca_scores %>%
  group_by(Panel) %>%
  summarise(
    n = n(),
    mean_PC12_distance = mean(distance_PC12_to_383_center),
    median_PC12_distance = median(distance_PC12_to_383_center),
    q75_PC12_distance = quantile(distance_PC12_to_383_center, 0.75),
    PC1_sd = sd(PC1),
    PC2_sd = sd(PC2),
    PC12_area_proxy = PC1_sd * PC2_sd,
    .groups = "drop"
  )
write.csv(pca_summary, file.path(summary_dir, "panel280_383_log2_flavonoid_pca_space_summary.csv"), row.names = FALSE)

pca_test <- tibble(
  metric = c("PC12_distance_to_383_center"),
  p_wilcox = wilcox.test(distance_PC12_to_383_center ~ Panel, data = pca_scores)$p.value,
  p_ttest = t.test(distance_PC12_to_383_center ~ Panel, data = pca_scores)$p.value
)
write.csv(pca_test, file.path(summary_dir, "panel280_383_log2_flavonoid_pca_space_tests.csv"), row.names = FALSE)

message("Finished GWAS plots, descriptive statistics, and simple diversity summaries.")
