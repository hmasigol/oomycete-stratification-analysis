# ============================================================
# ALPHA DIVERSITY
# Technical replicates pooled by SUM (OTU counts) per date×depth
# Inference: date-blocked ANOVA (Value ~ factor + date)
# Post-hoc: TukeyHSD (letters on DEPTH, LAYER, and HABITAT plots)
#
# FIGURES:
# - MAIN FIGURE 1: Richness, expShannon, invSimpson
#                  Top = layers only
#                  Bottom = habitat only
# - MAIN FIGURE 2: Richness, expShannon, invSimpson
#                  Depths only (water column only)
# - SUPPL FIGURE 1: Shannon, Simpson
#                   Top = layers only
#                   Bottom = habitat only
# - SUPPL FIGURE 2: Shannon, Simpson
#                   Depths only (water column only)
#
# OUTPUTS:
# - ANOVA tables
# - Tukey tables
# - pooled sample library sizes
#
# NOTE:
# - Main richness analysis uses observed richness (vegan::specnumber)
# ============================================================

library(tidyverse)
library(vegan)
library(colorspace)
library(PerformanceAnalytics)
library(multcompView)
library(grid)
library(patchwork)
library(tibble)

# ------------------------------------------------------------
# File paths
# ------------------------------------------------------------
otu_path  <- "data/otu_table.tsv"
meta_path <- "data/sample_metadata.tsv"

# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------
otu  <- read_tsv(otu_path, show_col_types = FALSE)
meta <- read_tsv(meta_path, show_col_types = FALSE)

meta <- meta %>%
  mutate(
    depth = as.character(depth),
    depth = dplyr::if_else(depth == "0", "surface", depth)
  )

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------
depth_to_layer <- function(depth_chr) {
  dplyr::case_when(
    depth_chr == "shoreline"          ~ "Shoreline",
    depth_chr %in% c("surface", "3")  ~ "Epilimnion",
    depth_chr %in% c("9", "10", "11") ~ "Thermocline",
    depth_chr %in% c("20", "30")      ~ "Hypolimnion",
    TRUE                              ~ "Other"
  )
}

depth_levels_all  <- c("shoreline", "surface", "3", "9", "10", "11", "20", "30")
depth_levels_wc   <- c("surface", "3", "9", "10", "11", "20", "30")
layer_levels_main <- c("Epilimnion", "Thermocline", "Hypolimnion")

main_metrics  <- c("Richness", "expShannon", "invSimpson")
suppl_metrics <- c("Shannon", "Simpson")
metrics       <- c("Richness", "Shannon", "Simpson", "expShannon", "invSimpson")

# ------------------------------------------------------------
# 1) Tidy OTU table and attach metadata
# ------------------------------------------------------------
otu_long <- otu %>%
  pivot_longer(-otu_id, names_to = "sample_id", values_to = "count") %>%
  left_join(meta, by = "sample_id") %>%
  mutate(count = replace_na(count, 0))

# ------------------------------------------------------------
# 2) Pool technical replicates (date × depth)
#    OTUs: SUM counts
#    Environment: MEAN across replicates
# ------------------------------------------------------------
otu_pooled <- otu_long %>%
  group_by(date, depth, otu_id) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop")

otu_pooled_wide <- otu_pooled %>%
  mutate(sample_label = paste(date, depth, sep = "_")) %>%
  select(sample_label, otu_id, count) %>%
  pivot_wider(names_from = otu_id, values_from = count, values_fill = 0) %>%
  column_to_rownames("sample_label")

otu_matrix <- as.matrix(otu_pooled_wide)

meta_pooled <- otu_pooled %>%
  distinct(date, depth) %>%
  mutate(
    sample_label = paste(date, depth, sep = "_"),
    layer   = depth_to_layer(depth),
    habitat = dplyr::if_else(depth == "shoreline", "shoreline", "water column")
  )

meta_env_pooled <- otu_long %>%
  distinct(sample_id, date, depth, .keep_all = TRUE) %>%
  group_by(date, depth) %>%
  summarise(
    across(where(is.numeric), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    sample_label = paste(date, depth, sep = "_"),
    layer   = depth_to_layer(depth),
    habitat = dplyr::if_else(depth == "shoreline", "shoreline", "water column")
  )

# ------------------------------------------------------------
# 3) Alpha diversity (pooled counts)
# ------------------------------------------------------------
alpha_vals <- tibble(
  sample_label = rownames(otu_matrix),
  Richness   = specnumber(otu_matrix),
  Shannon    = diversity(otu_matrix, index = "shannon"),
  Simpson    = diversity(otu_matrix, index = "simpson"),
  expShannon = exp(diversity(otu_matrix, index = "shannon")),
  invSimpson = diversity(otu_matrix, index = "invsimpson")
)

alpha_df <- alpha_vals %>%
  left_join(meta_pooled, by = "sample_label") %>%
  mutate(
    date    = as.character(date),
    depth   = factor(depth, levels = depth_levels_all),
    layer   = factor(layer, levels = c("Shoreline", "Epilimnion", "Thermocline", "Hypolimnion", "Other")),
    habitat = factor(habitat, levels = c("shoreline", "water column"))
  )

alpha_long <- alpha_df %>%
  select(sample_label, date, depth, layer, habitat, all_of(metrics)) %>%
  pivot_longer(cols = all_of(metrics), names_to = "Metric", values_to = "Value") %>%
  drop_na()

# ------------------------------------------------------------
# Sanity checks
# ------------------------------------------------------------
cat("\n=== Sanity check: pooled samples per date×depth ===\n")
print(alpha_df %>% count(date, depth) %>% arrange(date, depth), n = 200)

lib_size_df <- tibble(
  sample_label = rownames(otu_matrix),
  reads = rowSums(otu_matrix)
) %>%
  left_join(meta_pooled, by = "sample_label") %>%
  select(sample_label, date, depth, layer, habitat, reads) %>%
  arrange(date, depth)

cat("\n=== Library size per pooled sample ===\n")
print(lib_size_df, n = 200)

# ------------------------------------------------------------
# 4) Inference sets
# ------------------------------------------------------------
alpha_wc <- alpha_long %>%
  filter(habitat == "water column") %>%
  mutate(depth = factor(as.character(depth), levels = depth_levels_wc)) %>%
  filter(!is.na(depth))

alpha_layers <- alpha_long %>%
  filter(layer %in% layer_levels_main) %>%
  mutate(layer = factor(as.character(layer), levels = layer_levels_main))

alpha_habitat <- alpha_long %>%
  mutate(habitat = factor(as.character(habitat), levels = c("shoreline", "water column")))

# ------------------------------------------------------------
# 5) ANOVA results tables
# ------------------------------------------------------------
extract_blocked_anova <- function(dat, rhs, factor_term_label) {
  m <- lm(as.formula(paste0("Value ~ ", rhs)), data = dat)
  a <- anova(m)
  a_df <- as.data.frame(a) %>% tibble::rownames_to_column("term")
  
  fac <- a_df %>% dplyr::filter(term == factor_term_label)
  res <- a_df %>% dplyr::filter(term == "Residuals")
  
  eta2_p <- fac$`Sum Sq` / (fac$`Sum Sq` + res$`Sum Sq`)
  
  tibble(
    df1   = fac$Df,
    df2   = res$Df,
    F     = fac$`F value`,
    p     = fac$`Pr(>F)`,
    eta2p = eta2_p
  )
}

anova_depth_report <- alpha_wc %>%
  group_by(Metric) %>%
  group_modify(~ extract_blocked_anova(.x, rhs = "depth + date", factor_term_label = "depth")) %>%
  ungroup() %>%
  arrange(match(Metric, c("Richness", "expShannon", "invSimpson", "Shannon", "Simpson")))

anova_layer_report <- alpha_layers %>%
  group_by(Metric) %>%
  group_modify(~ extract_blocked_anova(.x, rhs = "layer + date", factor_term_label = "layer")) %>%
  ungroup() %>%
  arrange(match(Metric, c("Richness", "expShannon", "invSimpson", "Shannon", "Simpson")))

anova_habitat_report <- alpha_habitat %>%
  group_by(Metric) %>%
  group_modify(~ extract_blocked_anova(.x, rhs = "habitat + date", factor_term_label = "habitat")) %>%
  ungroup() %>%
  arrange(match(Metric, c("Richness", "expShannon", "invSimpson", "Shannon", "Simpson")))

cat("\n=== REPORT TABLE: Depth effect (water-column; blocked by date) ===\n")
print(anova_depth_report, n = 200)

cat("\n=== REPORT TABLE: Layer effect (Epi/Thermo/Hypo; blocked by date) ===\n")
print(anova_layer_report, n = 200)

cat("\n=== REPORT TABLE: Habitat effect (shoreline vs water column; blocked by date) ===\n")
print(anova_habitat_report, n = 200)

# ------------------------------------------------------------
# 6) Tukey post-hoc + letters
# ------------------------------------------------------------
tukey_letters_for_term <- function(df_metric, term, rhs_with_date) {
  form <- as.formula(paste0("Value ~ ", rhs_with_date))
  m <- aov(form, data = df_metric)
  
  tk <- TukeyHSD(m, term)
  pvals <- tk[[term]][, "p adj"]
  names(pvals) <- rownames(tk[[term]])
  
  letters <- multcompLetters(pvals)$Letters
  
  list(
    letters = tibble(level = names(letters), letter = unname(letters)),
    tukey   = as.data.frame(tk[[term]]) %>% rownames_to_column("comparison")
  )
}

depth_posthoc <- alpha_wc %>%
  group_by(Metric) %>%
  group_modify(~ {
    out <- tukey_letters_for_term(.x, term = "depth", rhs_with_date = "depth + date")
    out$letters
  }) %>%
  ungroup() %>%
  rename(depth = level)

depth_tukey <- alpha_wc %>%
  group_by(Metric) %>%
  group_modify(~ {
    out <- tukey_letters_for_term(.x, term = "depth", rhs_with_date = "depth + date")
    out$tukey
  }) %>%
  ungroup()

layer_posthoc <- alpha_layers %>%
  group_by(Metric) %>%
  group_modify(~ {
    out <- tukey_letters_for_term(.x, term = "layer", rhs_with_date = "layer + date")
    out$letters
  }) %>%
  ungroup() %>%
  rename(layer = level)

layer_tukey <- alpha_layers %>%
  group_by(Metric) %>%
  group_modify(~ {
    out <- tukey_letters_for_term(.x, term = "layer", rhs_with_date = "layer + date")
    out$tukey
  }) %>%
  ungroup()

habitat_posthoc <- alpha_habitat %>%
  group_by(Metric) %>%
  group_modify(~ {
    out <- tukey_letters_for_term(.x, term = "habitat", rhs_with_date = "habitat + date")
    out$letters
  }) %>%
  ungroup() %>%
  rename(habitat = level)

habitat_tukey <- alpha_habitat %>%
  group_by(Metric) %>%
  group_modify(~ {
    out <- tukey_letters_for_term(.x, term = "habitat", rhs_with_date = "habitat + date")
    out$tukey
  }) %>%
  ungroup()

cat("\n=== Tukey pairwise (DEPTH; blocked model) ===\n")
print(depth_tukey, n = 500)

cat("\n=== Tukey pairwise (LAYER; blocked model) ===\n")
print(layer_tukey, n = 500)

cat("\n=== Tukey pairwise (HABITAT; blocked model) ===\n")
print(habitat_tukey, n = 500)

depth_letter_pos <- alpha_wc %>%
  group_by(Metric, depth) %>%
  summarise(y = max(Value, na.rm = TRUE), .groups = "drop") %>%
  mutate(y = y + 0.06 * abs(y))

layer_letter_pos <- alpha_layers %>%
  group_by(Metric, layer) %>%
  summarise(y = max(Value, na.rm = TRUE), .groups = "drop") %>%
  mutate(y = y + 0.06 * abs(y))

habitat_letter_pos <- alpha_habitat %>%
  group_by(Metric, habitat) %>%
  summarise(y = max(Value, na.rm = TRUE), .groups = "drop") %>%
  mutate(y = y + 0.06 * abs(y))

depth_annot <- depth_letter_pos %>%
  left_join(depth_posthoc, by = c("Metric", "depth"))

layer_annot <- layer_letter_pos %>%
  left_join(layer_posthoc, by = c("Metric", "layer"))

habitat_annot <- habitat_letter_pos %>%
  left_join(habitat_posthoc, by = c("Metric", "habitat"))

# ------------------------------------------------------------
# 7) MAIN FIGURE 1
# Top = layers only
# Bottom = habitat only
# Metrics = Richness, expShannon, invSimpson
# ------------------------------------------------------------
p_layer_main <- ggplot(
  alpha_layers %>%
    filter(Metric %in% main_metrics) %>%
    mutate(Metric = factor(Metric, levels = c("Richness", "expShannon", "invSimpson"))),
  aes(x = layer, y = Value)
) +
  geom_boxplot(
    fill = "grey",
    color = "black",
    alpha = 1,
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(width = 0.12, height = 0, size = 1.8, alpha = 0.7, color = "red") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  geom_text(
    data = layer_annot %>%
      filter(Metric %in% main_metrics) %>%
      mutate(Metric = factor(Metric, levels = c("Richness", "expShannon", "invSimpson"))),
    aes(x = layer, y = y, label = letter),
    inherit.aes = FALSE,
    vjust = 0,
    size = 5
  ) +
  labs(x = "Layer", y = "Diversity") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    strip.text = element_text(face = "bold")
  )

print(p_layer_main)

# ------------------------------------------------------------
# 8) MAIN FIGURE 2
# Top = depths only (water column)
# Bottom = habitat only
# Metrics = Richness, expShannon, invSimpson
# ------------------------------------------------------------
p_depth_main <- ggplot(
  alpha_wc %>% filter(Metric %in% main_metrics),
  aes(x = depth, y = Value)
) +
  geom_boxplot(
    fill = "white",
    color = "black",
    alpha = 1,
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(width = 0.12, height = 0, size = 1.8, alpha = 0.7, color = "red") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  geom_text(
    data = depth_annot %>% filter(Metric %in% main_metrics),
    aes(x = depth, y = y, label = letter),
    inherit.aes = FALSE,
    vjust = 0,
    size = 5
  ) +
  labs(x = "Depth (m)", y = "Diversity") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold")
  )

p_habitat_main <- ggplot(
  alpha_habitat %>% filter(Metric %in% main_metrics),
  aes(x = habitat, y = Value)
) +
  geom_boxplot(
    fill = "white",
    color = "black",
    alpha = 1,
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(width = 0.12, height = 0, size = 1.8, alpha = 0.7, color = "red") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  geom_text(
    data = habitat_annot %>% filter(Metric %in% main_metrics),
    aes(x = habitat, y = y, label = letter),
    inherit.aes = FALSE,
    vjust = 0,
    size = 5
  ) +
  labs(x = "Habitat", y = "Diversity") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    strip.text = element_text(face = "bold")
  )

p_main_combined_2 <- p_depth_main / p_habitat_main +
  plot_layout(heights = c(1, 1))

print(p_main_combined_2)

# ------------------------------------------------------------
# 9) SUPPLEMENTARY FIGURE 1
# Top = layers only
# Bottom = habitat only
# Metrics = Shannon, Simpson
# ------------------------------------------------------------
p_layer_suppl <- ggplot(
  alpha_layers %>% filter(Metric %in% suppl_metrics),
  aes(x = layer, y = Value)
) +
  geom_boxplot(
    fill = "white",
    color = "black",
    alpha = 1,
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(width = 0.12, height = 0, size = 1.8, alpha = 0.7, color = "red") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  geom_text(
    data = layer_annot %>% filter(Metric %in% suppl_metrics),
    aes(x = layer, y = y, label = letter),
    inherit.aes = FALSE,
    vjust = 0,
    size = 5
  ) +
  labs(x = "Layer", y = "Diversity") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    strip.text = element_text(face = "bold")
  )

p_habitat_suppl <- ggplot(
  alpha_habitat %>% filter(Metric %in% suppl_metrics),
  aes(x = habitat, y = Value)
) +
  geom_boxplot(
    fill = "white",
    color = "black",
    alpha = 1,
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(width = 0.12, height = 0, size = 1.8, alpha = 0.7, color = "red") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  geom_text(
    data = habitat_annot %>% filter(Metric %in% suppl_metrics),
    aes(x = habitat, y = y, label = letter),
    inherit.aes = FALSE,
    vjust = 0,
    size = 5
  ) +
  labs(x = "Habitat", y = "Diversity") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    strip.text = element_text(face = "bold")
  )

p_suppl_combined_1 <- p_layer_suppl / p_habitat_suppl +
  plot_layout(heights = c(1, 1))

print(p_suppl_combined_1)

# ------------------------------------------------------------
# 10) SUPPLEMENTARY FIGURE 2
# Depths only (water column only)
# Metrics = Shannon, Simpson
# ------------------------------------------------------------
p_depth_suppl <- ggplot(
  alpha_wc %>% filter(Metric %in% suppl_metrics),
  aes(x = depth, y = Value)
) +
  geom_boxplot(
    fill = "white",
    color = "black",
    alpha = 1,
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(width = 0.12, height = 0, size = 1.8, alpha = 0.7, color = "red") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  geom_text(
    data = depth_annot %>% filter(Metric %in% suppl_metrics),
    aes(x = depth, y = y, label = letter),
    inherit.aes = FALSE,
    vjust = 0,
    size = 5
  ) +
  labs(x = "Depth (m)", y = "Diversity") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold")
  )

print(p_depth_suppl)

# ------------------------------------------------------------
# 11) Correlations with environment
# ------------------------------------------------------------
alpha_wide <- alpha_df %>%
  select(sample_label, all_of(metrics))

meta_alpha_pooled <- meta_env_pooled %>%
  left_join(alpha_wide, by = "sample_label")

meta_alpha_filtered <- meta_alpha_pooled %>%
  filter(habitat == "water column")

env_vars <- c(
  "Temp. [deg C]", "Sal. [ ]", "Cond. [mS/cm]", "EC25 [uS/cm]",
  "Density [kg/m^3]", "SigmaT [ ]", "Chl-Flu. [ppb]", "Chl-a [ug/l]",
  "Turb-M [FTU]", "DO [%]", "DO [mg/l]"
)

keep_cols <- c(metrics, env_vars)
keep_cols <- keep_cols[keep_cols %in% names(meta_alpha_filtered)]

pdf("correlation_matrix_alpha_environment_pooled_watercolumn.pdf", height = 8, width = 10)
meta_alpha_filtered %>%
  select(all_of(keep_cols)) %>%
  chart.Correlation(histogram = TRUE, pch = 19)
dev.off()

# ------------------------------------------------------------
# 12) OPTIONAL SAVES
# ------------------------------------------------------------

# # Main figures
# ggsave("FIG_MAIN_layers_only_richness_expShannon_invSimpson.png",
#        p_layer_main, width = 14, height = 4.5, dpi = 300)

# ggsave("FIG_MAIN_depths_habitat_richness_expShannon_invSimpson.png",
#        p_main_combined_2, width = 14, height = 8, dpi = 300)

# Supplementary figures
# ggsave("FIG_SUPPL_layers_habitat_Shannon_Simpson.png",
#        p_suppl_combined_1, width = 12, height = 8, dpi = 300)

# ggsave("FIG_SUPPL_depths_only_Shannon_Simpson.png",
#        p_depth_suppl, width = 10, height = 4.5, dpi = 300)

# Tables
# write_csv(anova_depth_report,   "ANOVA_report_depth_blocked.csv")
# write_csv(anova_layer_report,   "ANOVA_report_layer_blocked.csv")
# write_csv(anova_habitat_report, "ANOVA_report_habitat_blocked.csv")
# write_csv(depth_tukey,          "Tukey_depth_blocked.csv")
# write_csv(layer_tukey,          "Tukey_layer_blocked.csv")
# write_csv(habitat_tukey,        "Tukey_habitat_blocked.csv")
# write_csv(lib_size_df,          "Pooled_library_sizes.csv")