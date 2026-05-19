# ============================================================
# GENUS-LEVEL RELATIVE ABUNDANCE
# - Technical replicates pooled by SUM within date × depth
# - OTUs collapsed to genus
# - Relative abundance calculated per pooled sample
# - Inference: date-blocked linear models
#     layer  : rel_abund ~ layer + date
#     depth  : rel_abund ~ depth + date
#     habitat: rel_abund ~ habitat + date
# - Omnibus p-values adjusted across genera using BH
# - Optional Tukey HSD for significant layer/depth effects
# - Plots for top 10 genera by mean relative abundance
# - Additional plot for five selected genera only
# - Facet labels italicized and marked as significant (*) or not significant (ns)
# ============================================================

library(tidyverse)
library(multcompView)

# ----------------------------
# File paths
# ----------------------------
otu_path  <- "data/otu_table.tsv"
tax_path  <- "data/otu_taxonomy.tsv"
meta_path <- "data/sample_metadata.tsv"

# ----------------------------
# Load data
# ----------------------------
otu  <- read_tsv(otu_path, show_col_types = FALSE)
tax  <- read_tsv(tax_path, show_col_types = FALSE)
meta <- read_tsv(meta_path, show_col_types = FALSE)

# ----------------------------
# Standardize metadata
# ----------------------------
meta <- meta %>%
  mutate(
    depth = as.character(depth),
    depth = if_else(depth == "0", "surface", depth)
  )

depth_to_layer <- function(depth_chr) {
  case_when(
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

# ----------------------------
# OTU long + taxonomy + metadata
# ----------------------------
otu_long <- otu %>%
  pivot_longer(-otu_id, names_to = "sample_id", values_to = "count") %>%
  left_join(tax,  by = "otu_id") %>%
  left_join(meta, by = "sample_id") %>%
  mutate(
    count = replace_na(count, 0),
    Genus = replace_na(Genus, "Unclassified")
  )

# ----------------------------
# Pool technical replicates by date × depth × genus
# ----------------------------
genus_pooled <- otu_long %>%
  group_by(date, depth, Genus) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop")

# total reads per pooled sample
sample_totals <- genus_pooled %>%
  group_by(date, depth) %>%
  summarise(total_reads = sum(count), .groups = "drop")

# genus relative abundance
genus_rel <- genus_pooled %>%
  left_join(sample_totals, by = c("date", "depth")) %>%
  mutate(
    rel_abund = if_else(total_reads > 0, count / total_reads, 0),
    sample_label = paste(date, depth, sep = "_"),
    layer   = depth_to_layer(depth),
    habitat = if_else(depth == "shoreline", "shoreline", "water_column")
  ) %>%
  mutate(
    depth   = factor(depth, levels = depth_levels_all),
    layer   = factor(layer, levels = c("Shoreline", "Epilimnion", "Thermocline", "Hypolimnion", "Other")),
    habitat = factor(habitat, levels = c("shoreline", "water_column")),
    date    = as.character(date)
  )

# ----------------------------
# Complete missing genus × sample combinations with zeros
# ----------------------------
all_samples <- genus_rel %>%
  distinct(date, depth, sample_label, layer, habitat)

all_genera <- genus_rel %>%
  distinct(Genus)

genus_rel_complete <- expand_grid(all_samples, all_genera) %>%
  left_join(
    genus_rel %>% select(sample_label, Genus, rel_abund),
    by = c("sample_label", "Genus")
  ) %>%
  mutate(rel_abund = replace_na(rel_abund, 0)) %>%
  distinct()

# ----------------------------
# Analysis subsets
# ----------------------------
genus_wc <- genus_rel_complete %>%
  filter(habitat == "water_column") %>%
  mutate(depth = factor(as.character(depth), levels = depth_levels_wc)) %>%
  filter(!is.na(depth))

genus_layers <- genus_rel_complete %>%
  filter(layer %in% layer_levels_main) %>%
  mutate(layer = factor(as.character(layer), levels = layer_levels_main))

# ----------------------------
# Helper: extract omnibus ANOVA from date-blocked linear model
# ----------------------------
extract_lm_anova <- function(dat, rhs, factor_term_label) {
  m <- lm(as.formula(paste0("rel_abund ~ ", rhs)), data = dat)
  a <- anova(m)
  a_df <- as.data.frame(a) %>% rownames_to_column("term")
  
  fac <- a_df %>% filter(term == factor_term_label)
  res <- a_df %>% filter(term == "Residuals")
  
  tibble(
    df1   = fac$Df,
    df2   = res$Df,
    F     = fac$`F value`,
    p     = fac$`Pr(>F)`,
    eta2p = fac$`Sum Sq` / (fac$`Sum Sq` + res$`Sum Sq`)
  )
}

# ----------------------------
# Omnibus tests per genus
# ----------------------------
depth_tests <- genus_wc %>%
  group_by(Genus) %>%
  group_modify(~ extract_lm_anova(.x, rhs = "depth + date", factor_term_label = "depth")) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH")) %>%
  arrange(p_adj_BH)

layer_tests <- genus_layers %>%
  group_by(Genus) %>%
  group_modify(~ extract_lm_anova(.x, rhs = "layer + date", factor_term_label = "layer")) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH")) %>%
  arrange(p_adj_BH)

habitat_tests <- genus_rel_complete %>%
  group_by(Genus) %>%
  group_modify(~ extract_lm_anova(.x, rhs = "habitat + date", factor_term_label = "habitat")) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH")) %>%
  arrange(p_adj_BH)

cat("\n=== Layer tests (BH-adjusted across genera) ===\n")
print(layer_tests, n = 200)

cat("\n=== Depth tests (BH-adjusted across genera) ===\n")
print(depth_tests, n = 200)

cat("\n=== Habitat tests (BH-adjusted across genera) ===\n")
print(habitat_tests, n = 200)

# ----------------------------
# Optional Tukey HSD for significant genera
# ----------------------------
run_tukey <- function(dat, rhs, term) {
  m <- aov(as.formula(paste0("rel_abund ~ ", rhs)), data = dat)
  tk <- TukeyHSD(m, term)
  as.data.frame(tk[[term]]) %>%
    rownames_to_column("comparison")
}

sig_layer_genera <- layer_tests %>%
  filter(p_adj_BH < 0.05) %>%
  pull(Genus)

sig_depth_genera <- depth_tests %>%
  filter(p_adj_BH < 0.05) %>%
  pull(Genus)

layer_tukey <- genus_layers %>%
  filter(Genus %in% sig_layer_genera) %>%
  group_by(Genus) %>%
  group_modify(~ run_tukey(.x, rhs = "layer + date", term = "layer")) %>%
  ungroup()

depth_tukey <- genus_wc %>%
  filter(Genus %in% sig_depth_genera) %>%
  group_by(Genus) %>%
  group_modify(~ run_tukey(.x, rhs = "depth + date", term = "depth")) %>%
  ungroup()

cat("\n=== Tukey HSD: LAYER ===\n")
print(layer_tukey, n = 500)

cat("\n=== Tukey HSD: DEPTH ===\n")
print(depth_tukey, n = 500)

# ----------------------------
# Mean relative abundance for ranking dominant genera
# ----------------------------
genus_means <- genus_rel_complete %>%
  group_by(Genus) %>%
  summarise(mean_rel_abund = mean(rel_abund, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_rel_abund))

cat("\n=== Dominant genera by mean relative abundance ===\n")
print(genus_means, n = 50)

# ----------------------------
# Select top 10 genera for plotting
# ----------------------------
top_genera <- genus_means %>%
  slice_head(n = 10) %>%
  pull(Genus)

# ----------------------------
# Facet labels with italic genus names + significance
# ----------------------------
layer_sig_labels <- layer_tests %>%
  filter(Genus %in% top_genera) %>%
  mutate(
    sig_label = if_else(p_adj_BH < 0.05, "*", "ns"),
    facet_lab = paste0("italic('", Genus, "')~'(", sig_label, ")'")
  ) %>%
  select(Genus, facet_lab) %>%
  deframe()

habitat_sig_labels <- habitat_tests %>%
  filter(Genus %in% top_genera) %>%
  mutate(
    sig_label = if_else(p_adj_BH < 0.05, "*", "ns"),
    facet_lab = paste0("italic('", Genus, "')~'(", sig_label, ")'")
  ) %>%
  select(Genus, facet_lab) %>%
  deframe()

depth_sig_labels <- depth_tests %>%
  filter(Genus %in% top_genera) %>%
  mutate(
    sig_label = if_else(p_adj_BH < 0.05, "*", "ns"),
    facet_lab = paste0("italic('", Genus, "')~'(", sig_label, ")'")
  ) %>%
  select(Genus, facet_lab) %>%
  deframe()

# ----------------------------
# Layer plot: top 10 genera
# ----------------------------
p_layer_top <- genus_layers %>%
  filter(Genus %in% top_genera) %>%
  mutate(Genus = factor(Genus, levels = top_genera)) %>%
  ggplot(aes(x = layer, y = rel_abund, fill = layer)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6) +
  facet_wrap(
    ~ Genus,
    scales = "free_y",
    labeller = as_labeller(layer_sig_labels, label_parsed)
  ) +
  labs(x = "", y = "Relative abundance", fill = "Layer") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    strip.text = element_text(face = "plain")
  )

print(p_layer_top)

# ----------------------------
# Depth plot: top 10 genera
# ----------------------------
p_depth_top <- genus_wc %>%
  filter(Genus %in% top_genera) %>%
  mutate(Genus = factor(Genus, levels = top_genera)) %>%
  ggplot(aes(x = depth, y = rel_abund, fill = depth)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6) +
  facet_wrap(
    ~ Genus,
    scales = "free_y",
    labeller = as_labeller(depth_sig_labels, label_parsed)
  ) +
  labs(x = "", y = "Relative abundance", fill = "Depth") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "plain")
  )

print(p_depth_top)

# ----------------------------
# Habitat plot: top 10 genera
# ----------------------------
p_habitat_top <- genus_rel_complete %>%
  filter(Genus %in% top_genera) %>%
  mutate(Genus = factor(Genus, levels = top_genera)) %>%
  ggplot(aes(x = habitat, y = rel_abund, fill = habitat)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6) +
  facet_wrap(
    ~ Genus,
    scales = "free_y",
    labeller = as_labeller(habitat_sig_labels, label_parsed)
  ) +
  labs(x = "", y = "Relative abundance", fill = "Habitat") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    strip.text = element_text(face = "plain")
  )

print(p_habitat_top)

# ----------------------------
# Selected oomycete genera plot
# - Only these five genera:
#   Aphanomyces, Globisporangium, Phytopythium,
#   Saprolegnia, Elongisporangium
# - Layer comparison only
# - One row
# - Grey boxes and no legend
# ----------------------------
selected_genera <- c(
  "Aphanomyces",
  "Globisporangium",
  "Phytopythium",
  "Saprolegnia",
  "Elongisporangium"
)

# check whether all selected genera exist in the dataset
cat("\n=== Selected genera present in dataset ===\n")
print(
  genus_rel_complete %>%
    distinct(Genus) %>%
    filter(Genus %in% selected_genera)
)

cat("\n=== Selected genera missing from dataset ===\n")
print(
  setdiff(selected_genera, unique(genus_rel_complete$Genus))
)

# facet labels with italic genus names + layer significance
selected_layer_sig_labels <- layer_tests %>%
  filter(Genus %in% selected_genera) %>%
  mutate(
    sig_label = if_else(p_adj_BH < 0.05, "*", "ns"),
    facet_lab = paste0("italic('", Genus, "')~'(", sig_label, ")'")
  ) %>%
  select(Genus, facet_lab) %>%
  deframe()

# plot only the five selected genera by layer in one row
p_selected_genera_layer <- genus_layers %>%
  filter(Genus %in% selected_genera) %>%
  mutate(Genus = factor(Genus, levels = selected_genera)) %>%
  ggplot(aes(x = layer, y = rel_abund)) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.85,
    width = 0.6,
    fill = "grey70",
    color = "grey30"
  ) +
  facet_wrap(
    ~ Genus,
    scales = "free_y",
    nrow = 1,
    labeller = as_labeller(selected_layer_sig_labels, label_parsed)
  ) +
  labs(
    x = "",
    y = "Relative abundance"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    strip.text = element_text(face = "plain"),
    legend.position = "none"
  )

print(p_selected_genera_layer)

# ----------------------------
# Optional saves
# ----------------------------
# ggsave("genus_top10_layers.png",  p_layer_top,   width = 12, height = 8, dpi = 300)
# ggsave("genus_top10_depth.png",   p_depth_top,   width = 13, height = 8, dpi = 300)
# ggsave("genus_top10_habitat.png", p_habitat_top, width = 11, height = 8, dpi = 300)
# ggsave("selected_genera_layers.png", p_selected_genera_layer, width = 16, height = 4.5, dpi = 300)

# ----------------------------
# Save outputs
# ----------------------------
write_csv(layer_tests,   "genus_layer_blocked_BH.csv")
write_csv(depth_tests,   "genus_depth_blocked_BH.csv")
write_csv(habitat_tests, "genus_habitat_blocked_BH.csv")
write_csv(layer_tukey,   "genus_layer_tukey.csv")
write_csv(depth_tukey,   "genus_depth_tukey.csv")
write_csv(genus_means,   "genus_mean_relative_abundance.csv")