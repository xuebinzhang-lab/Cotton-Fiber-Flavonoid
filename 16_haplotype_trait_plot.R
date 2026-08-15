suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggbeeswarm)
  library(gridExtra)
  library(grid)
})

root <- normalizePath(getwd(), mustWork = TRUE)
final_dir <- file.path(root, "FINAL_panel280")
out_dir <- file.path(final_dir, "10_report")

hap_matrix <- read.csv(file.path(final_dir, "08_haplotype", "panel280_haplotype_trait_matrix.csv"), check.names = FALSE)

# Only HapAG / HapGT
hap_long <- hap_matrix %>%
  dplyr::filter(haplotype %in% c("HapAG", "HapGT")) %>%
  dplyr::select(taxa, haplotype, Catechin_log2, BN, BW, FBL, FBN, FL, FS, FU, LC, LP, MIC, PH, SC) %>%
  tidyr::pivot_longer(cols = -c(taxa, haplotype), names_to = "trait", values_to = "value")

trait_info <- tibble::tribble(
  ~trait, ~trait_label, ~unit,
  "Catechin_log2", "log2(Catechin content)", "(ng/g)",
  "FL", "Fiber length", "(mm)",
  "FS", "Fiber strength", "(cN/tex)",
  "FU", "Fiber unity", "(%)",
  "MIC", "Micronaire value", "",
  "PH", "Plant height", "(cm)",
  "FBN", "Fruit branch number", "",
  "FBL", "Fruit branch length", "(cm)",
  "BN", "Boll number", "",
  "BW", "Boll weight", "(g)",
  "LP", "Lint percentage", "(%)",
  "SC", "Seed cotton yield", "(g)",
  "LC", "Lint yield", "(g)"
)

trait_info <- trait_info %>%
  dplyr::mutate(
    full_label = ifelse(unit == "", trait_label, paste0(trait_label, " ", unit)),
    plot_order = seq_len(dplyr::n())
  )

hap_long <- hap_long %>%
  dplyr::inner_join(trait_info, by = "trait") %>%
  dplyr::mutate(
    trait = factor(trait, levels = trait_info$trait),
    full_label = factor(full_label, levels = trait_info$full_label),
    haplotype = factor(haplotype, levels = c("HapAG", "HapGT"))
  )

# t-test p values
test_res <- hap_long %>%
  dplyr::group_by(trait, full_label) %>%
  dplyr::summarise(
    p_ttest = tryCatch(
      stats::t.test(value ~ haplotype)$p.value,
      error = function(e) NA_real_
    ),
    n_HapAG = sum(haplotype == "HapAG" & !is.na(value)),
    n_HapGT = sum(haplotype == "HapGT" & !is.na(value)),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    p_label = dplyr::case_when(
      p_ttest < 1e-8 ~ "italic(P) < 1e-8",
      p_ttest < 1e-4 ~ sprintf("italic(P) == %.2e", p_ttest),
      TRUE ~ sprintf("italic(P) == %.4f", p_ttest)
    )
  )

write.csv(test_res, file.path(out_dir, "panel280_agro_haplotype_tests_for_figure3a.csv"), row.names = FALSE)

# Colors matching Figure 3a
hap_colors <- c(HapAG = "#A6CEE3", HapGT = "#7B3294")

make_panel <- function(trait_now) {
  df <- hap_long %>% dplyr::filter(trait == trait_now)
  info <- trait_info %>% dplyr::filter(trait == trait_now)
  pval <- test_res %>% dplyr::filter(trait == trait_now)
  y_min_raw <- min(df$value, na.rm = TRUE)
  y_max <- max(df$value, na.rm = TRUE)
  y_pad <- (y_max - y_min_raw) * 0.10

  # Keep agronomic traits starting at 0 to match Figure 3a style;
  # let Catechin (and any negative-bound traits) scale to the data range.
  y_min <- ifelse(trait_now == "Catechin_log2", y_min_raw - y_pad, 0)
  y_limit <- y_max * 1.25

  ggplot(df, aes(x = haplotype, y = value, color = haplotype, fill = haplotype)) +
    geom_violin(
      aes(group = haplotype),
      width = 0.48,
      alpha = 0.25,
      color = NA,
      trim = TRUE,
      scale = "width"
    ) +
    geom_quasirandom(
      width = 0.28,
      size = 0.62,
      alpha = 0.72,
      stroke = 0,
      bandwidth = 0.40,
      method = "quasirandom"
    ) +
    annotate(
      "text",
      x = 1.5,
      y = y_max + (y_limit - y_max) * 0.55,
      label = pval$p_label,
      parse = TRUE,
      size = 3.2,
      vjust = 0.5
    ) +
    annotate(
      "segment",
      x = 1, xend = 2,
      y = y_max + (y_limit - y_max) * 0.25,
      yend = y_max + (y_limit - y_max) * 0.25,
      linewidth = 0.35
    ) +
    scale_color_manual(values = hap_colors) +
    scale_fill_manual(values = hap_colors) +
    scale_x_discrete(
      labels = c(expression(italic(Hap)^AG), expression(italic(Hap)^GT)),
      expand = expansion(add = 0.55)
    ) +
    scale_y_continuous(limits = c(y_min, y_limit), expand = c(0, 0)) +
    labs(y = info$full_label, x = NULL) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 0.4),
      axis.text.x = element_text(size = 9.5, color = "black"),
      axis.text.y = element_text(size = 8.5, color = "black"),
      axis.title.y = element_text(size = 9.5, color = "black", angle = 90, vjust = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.35),
      legend.position = "none",
      plot.margin = margin(t = 18, r = 4, b = 4, l = 4)
    )
}

panels <- purrr::map(trait_info$trait, make_panel)
names(panels) <- trait_info$trait

# Dynamic sample counts
n_ag <- sum(hap_matrix$haplotype == "HapAG", na.rm = TRUE)
n_gt <- sum(hap_matrix$haplotype == "HapGT", na.rm = TRUE)

# 3 rows x 5 columns
combined <- gridExtra::arrangeGrob(
  grobs = panels,
  ncol = 5,
  nrow = 3,
  padding = unit(2, "mm"),
  top = textGrob(
    label = bquote(italic(Hap)^AG ~ ": n = " ~ .(n_ag) ~ "    " ~ italic(Hap)^GT ~ ": n = " ~ .(n_gt)),
    gp = gpar(fontsize = 11, fontface = "plain")
  )
)

out_png <- file.path(out_dir, "figure3a_panel280_agro_haplotype.png")
ggsave(out_png, combined, width = 12, height = 10.2, dpi = 300, bg = "white")
message("Saved: ", out_png)
