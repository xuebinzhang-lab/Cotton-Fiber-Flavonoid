suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(readxl)
  library(ggplot2)
  library(tibble)
  library(lme4)
  library(emmeans)
})

root <- normalizePath(getwd(), mustWork = TRUE)
final_dir <- file.path(root, "FINAL_panel280")
toolkit <- "/home/data/shawn/01.src/02.script/MyToolkits/R"

source(file.path(toolkit, "AllClasses.R"))
source(file.path(toolkit, "theme_mytoolkits.R"))
source(file.path(toolkit, "utils.R"))
source(file.path(toolkit, "get_unbiase.R"))
source(file.path(toolkit, "get_complete_table.R"))
source(file.path(toolkit, "read_emmax_result.R"))
source(file.path(toolkit, "plot_emmax_manhattan.R"))
source(file.path(toolkit, "plot_emmax_qq.R"))
source(file.path(toolkit, "pca_class.R"))

source_files <- list(
  catechin_ps = file.path(final_dir, "03_catechin_gwas", "panel280_Catechin.ps"),
  pca_prefix = file.path(final_dir, "02_emmax_inputs", "panel280_pca"),
  selected = file.path(final_dir, "01_panel", "selected_ids.txt"),
  agro = file.path(root, "Agro-traits.xlsx"),
  flav = file.path(root, "fiber-flavonoid-all.txt"),
  bim = file.path(final_dir, "02_emmax_inputs", "final_gwas_data.bim")
)

threshold_file <- file.path(final_dir, "00_config", "GEC_thresholds.tsv")
thresholds <- read.delim(threshold_file, check.names = FALSE)
suggestive_log10 <- thresholds$minus_log10_p[thresholds$threshold == "suggestive"]
significant_log10 <- thresholds$minus_log10_p[thresholds$threshold == "significant"]
suggestive_p <- thresholds$p[thresholds$threshold == "suggestive"]

plot_gwas <- function(ps_file, trait, out_prefix) {
  gwas <- read_emmax_result(ps_file)
  man <- plot_emmax_manhattan(
    gwas,
    trait_name = trait,
    threshold = suggestive_log10,
    sample_rate = 0.35,
    point_size_min = 0.25,
    point_size_max = 1.1
  )
  qq <- plot_emmax_qq(
    gwas,
    trait_name = trait,
    threshold = suggestive_p,
    highlight_snps = c("A06:4224177", "A06:4220302"),
    point_size = 0.55,
    point_alpha = 0.5
  )
  ggsave(paste0(out_prefix, "_manhattan.png"), man, width = 12, height = 4.8, dpi = 300)
  ggsave(paste0(out_prefix, "_qq.png"), qq, width = 5.2, height = 5.0, dpi = 300)
  invisible(gwas)
}

dir.create(file.path(final_dir, "06_structure"), showWarnings = FALSE)
dir.create(file.path(final_dir, "07_agro_traits"), showWarnings = FALSE)
dir.create(file.path(final_dir, "08_haplotype"), showWarnings = FALSE)

plot_gwas(
  source_files$catechin_ps,
  "Catechin",
  file.path(final_dir, "03_catechin_gwas", "panel280_Catechin")
)

pca_obj <- read_plink_pca(
  paste0(source_files$pca_prefix, ".eigenvec"),
  paste0(source_files$pca_prefix, ".eigenval")
)
p_pca <- plot_pca_2d(pca_obj, pc_x = 1, pc_y = 2, ellipse = FALSE)
p_scree <- plot_pca_scree(pca_obj, n_pc = 10)
ggsave(file.path(final_dir, "06_structure", "panel280_PCA_structure.png"), p_pca, width = 6.2, height = 5.2, dpi = 300)
ggsave(file.path(final_dir, "06_structure", "panel280_PCA_scree.png"), p_scree, width = 6.2, height = 4.8, dpi = 300)

selected <- read.table(source_files$selected, header = FALSE, stringsAsFactors = FALSE)
panel_ids <- selected[[2]]

agro_traits <- readxl::read_xlsx(source_files$agro)
agro_long <- agro_traits %>%
  dplyr::filter(Accession %in% panel_ids) %>%
  tidyr::pivot_longer(!Accession, names_to = "tags", values_to = "value") %>%
  dplyr::mutate(
    trait = stringr::str_split(tags, "-", n = 3, simplify = TRUE)[, 1],
    location = stringr::str_split(tags, "-", n = 3, simplify = TRUE)[, 2],
    year = stringr::str_split(tags, "-", n = 3, simplify = TRUE)[, 3],
    value = as.numeric(value),
    year = as.factor(year),
    location = as.factor(location)
  ) %>%
  dplyr::select(-tags)

traits <- sort(unique(agro_long$trait))
blup_results <- purrr::map(stats::setNames(traits, traits), function(trait_now) {
  df_trait <- agro_long %>% dplyr::filter(trait == trait_now) %>% tidyr::drop_na(value)
  env_count <- df_trait %>% dplyr::select(year, location) %>% dplyr::distinct() %>% nrow()
  if (nrow(df_trait) == 0 || env_count < 2) return(NULL)
  tryCatch(
    get_unbiase_by_year_loc(
      x = agro_long,
      Tag = trait_now,
      method = "blup",
      year.name = "year",
      loc.name = "location",
      trait.name = "trait",
      line.name = "Accession",
      value.name = "value",
      use_interaction = FALSE
    ),
    error = function(e) {
      message(sprintf("BLUP failed for %s: %s", trait_now, e$message))
      NULL
    }
  )
})
blup_results <- purrr::compact(blup_results)

heritability <- purrr::imap_dfr(blup_results, function(obj, trait_name) {
  tibble::tibble(
    Trait = trait_name,
    Heritability = as.numeric(obj@heritability),
    Formula = obj@model_info$formula,
    Status = obj@model_info$message
  )
})

blup_tables <- purrr::imap(blup_results, function(obj, trait_name) {
  tb <- get_complete_table(obj) %>% as.data.frame()
  if (!"Accession" %in% colnames(tb)) {
    if ("Line" %in% colnames(tb)) {
      tb <- dplyr::rename(tb, Accession = Line)
    } else {
      colnames(tb)[1] <- "Accession"
    }
  }
  tb %>% dplyr::select(Accession, dplyr::all_of(trait_name))
})
blup_matrix <- purrr::reduce(blup_tables, dplyr::full_join, by = "Accession") %>%
  dplyr::filter(Accession %in% panel_ids) %>%
  dplyr::arrange(match(Accession, panel_ids))

read_flav <- function(path) {
  df <- read.delim(path, check.names = FALSE, row.names = 1)
  df[] <- lapply(df, function(x) as.numeric(gsub(",", "", as.character(x))))
  df
}
flav <- read_flav(source_files$flav)
catechin <- tibble::tibble(
  Accession = rownames(flav),
  Catechin = as.numeric(flav[, "Catechin"]),
  Catechin_log2 = ifelse(Catechin > 0, log2(Catechin), NA_real_)
) %>%
  dplyr::filter(Accession %in% panel_ids)

blup_with_catechin <- catechin %>%
  dplyr::right_join(blup_matrix, by = "Accession") %>%
  dplyr::rename(taxa = Accession)

write.csv(heritability, file.path(final_dir, "07_agro_traits", "panel280_agro_BLUP_heritability.csv"), row.names = FALSE)
write.csv(blup_matrix, file.path(final_dir, "07_agro_traits", "panel280_agro_BLUP_matrix.csv"), row.names = FALSE)
write.csv(blup_with_catechin, file.path(final_dir, "07_agro_traits", "panel280_catechin_agro_traits_matrix.csv"), row.names = FALSE)

tfam <- read.table(file.path(final_dir, "02_emmax_inputs", "final_gwas_data.tfam"), stringsAsFactors = FALSE)
for (tr in c("FL", "FS")) {
  if (!tr %in% colnames(blup_matrix)) next
  pheno <- tibble::tibble(
    FID = tfam[[1]],
    IID = tfam[[2]],
    value = blup_matrix[[tr]][match(tfam[[2]], blup_matrix$Accession)]
  )
  pheno$value <- ifelse(is.na(pheno$value), "NA", sprintf("%.10g", as.numeric(pheno$value)))
  write.table(
    pheno,
    file.path(final_dir, "07_agro_traits", paste0("panel280_", tr, "_BLUP.emmax.txt")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}

bim <- read.table(source_files$bim, stringsAsFactors = FALSE)
target <- bim %>%
  dplyr::filter(V2 %in% c("A06:4220302", "A06:4224177")) %>%
  dplyr::select(SNP = V2, A1 = V5, A2 = V6)
geno <- read.table(
  file.path(final_dir, "02_emmax_inputs", "candidate_snps.raw"),
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
dosage_cols <- grep("^A06:4220302_|^A06:4224177_", colnames(geno), value = TRUE)
geno2 <- geno %>%
  dplyr::transmute(
    taxa = IID,
    dose_4220302 = .data[[dosage_cols[grepl("4220302", dosage_cols)][1]]],
    dose_4224177 = .data[[dosage_cols[grepl("4224177", dosage_cols)][1]]]
  )

hap <- geno2 %>%
  dplyr::mutate(
    haplotype = dplyr::case_when(
      dose_4220302 == 0 & dose_4224177 == 0 ~ "HapGT",
      dose_4220302 == 2 & dose_4224177 == 2 ~ "HapAG",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::select(taxa, haplotype)

hap_matrix <- hap %>%
  dplyr::left_join(blup_with_catechin, by = "taxa") %>%
  dplyr::select(taxa, haplotype, Catechin, Catechin_log2, dplyr::everything())

safe_wilcox <- function(df) {
  tryCatch(
    suppressWarnings(stats::wilcox.test(value ~ haplotype, data = df)$p.value),
    error = function(e) NA_real_
  )
}

safe_ttest <- function(df) {
  tryCatch(
    suppressWarnings(stats::t.test(value ~ haplotype, data = df)$p.value),
    error = function(e) NA_real_
  )
}

test_traits <- setdiff(colnames(hap_matrix), c("taxa", "haplotype"))
hap_test <- purrr::map_dfr(test_traits, function(tr) {
  df <- hap_matrix %>%
    dplyr::filter(haplotype %in% c("HapAG", "HapGT")) %>%
    dplyr::select(haplotype, value = dplyr::all_of(tr)) %>%
    tidyr::drop_na(value)
  if (length(unique(df$haplotype)) < 2 || nrow(df) < 3) {
    return(tibble::tibble(Trait = tr, n_HapAG = sum(df$haplotype == "HapAG"), n_HapGT = sum(df$haplotype == "HapGT"), mean_HapAG = NA_real_, mean_HapGT = NA_real_, p_wilcox = NA_real_, p_ttest = NA_real_))
  }
  tibble::tibble(
    Trait = tr,
    n_HapAG = sum(df$haplotype == "HapAG"),
    n_HapGT = sum(df$haplotype == "HapGT"),
    mean_HapAG = mean(df$value[df$haplotype == "HapAG"], na.rm = TRUE),
    mean_HapGT = mean(df$value[df$haplotype == "HapGT"], na.rm = TRUE),
    p_wilcox = safe_wilcox(df),
    p_ttest = safe_ttest(df)
  )
}) %>%
  dplyr::mutate(
    p_wilcox_fdr = p.adjust(p_wilcox, method = "BH"),
    p_ttest_fdr = p.adjust(p_ttest, method = "BH")
  )

write.csv(hap_matrix, file.path(final_dir, "08_haplotype", "panel280_haplotype_trait_matrix.csv"), row.names = FALSE)
write.csv(hap_test, file.path(final_dir, "08_haplotype", "panel280_haplotype_trait_tests.csv"), row.names = FALSE)

message("panel280 final R analysis finished")
