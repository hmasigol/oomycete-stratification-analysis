# ============================================================
# PAIRWISE SPEARMAN CORRELATIONS:
# alpha diversity vs selected environmental/RINKO variables
# alpha diversity vs revised UVP6 kept as supplementary
#
# OUTPUTS:
# - printed correlation tables
# - MAIN manuscript heatmap: selected environmental variables only
# - SUPPLEMENTARY heatmap: UVP6 variables
#
# NOTES:
# - technical replicates pooled by SUM for OTUs (date × depth)
# - environmental/Rinko variables pooled by MEAN (date × depth)
# - UVP6 variables averaged across MaxEntropy, RenyiEntropy, Yen
# - only overlapping water-column dates/depths are used for UVP6
# - heatmap significance stars are based on BH-adjusted p-values
# ============================================================

library(tidyverse)
library(vegan)
library(lubridate)
library(ggplot2)

# ------------------------------------------------------------
# 1) File paths
# ------------------------------------------------------------
otu_path <- "data/otu_table.tsv"
meta_path <- "data/sample_metadata - Copy.tsv"
uvp_path <- "data/UVP6_metadata_revised_wide.csv"

# ------------------------------------------------------------
# 2) Load data
# ------------------------------------------------------------
otu  <- readr::read_tsv(otu_path, show_col_types = FALSE)
meta <- readr::read_tsv(meta_path, show_col_types = FALSE)
uvp  <- readr::read_csv(uvp_path, show_col_types = FALSE)

# ------------------------------------------------------------
# 3) Helpers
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

safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 3) {
    return(tibble(r = NA_real_, p = NA_real_, n = length(x)))
  }
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  tibble(r = unname(ct$estimate), p = ct$p.value, n = length(x))
}

# ------------------------------------------------------------
# 4) Standardize keys
# ------------------------------------------------------------
meta <- meta %>%
  mutate(
    date  = format(mdy(date), "%m/%d/%Y"),
    depth = as.character(depth),
    depth = if_else(depth == "0", "surface", depth)
  )

uvp <- uvp %>%
  mutate(
    date  = format(mdy(date), "%m/%d/%Y"),
    depth = as.character(depth_m)
  )

# ------------------------------------------------------------
# 5) Tidy OTU table + join metadata
# ------------------------------------------------------------
otu_long <- otu %>%
  pivot_longer(-otu_id, names_to = "sample_id", values_to = "count") %>%
  left_join(meta, by = "sample_id") %>%
  mutate(count = replace_na(count, 0))

bad_join <- otu_long %>%
  filter(is.na(date) | is.na(depth)) %>%
  distinct(sample_id)

if (nrow(bad_join) > 0) {
  stop(
    "Some OTU sample IDs were not matched in metadata: ",
    paste(bad_join$sample_id, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 6) Pool technical replicates
#    OTUs = SUM by date × depth
# ------------------------------------------------------------
otu_pooled <- otu_long %>%
  group_by(date, depth, otu_id) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop")

otu_pooled_wide <- otu_pooled %>%
  mutate(sample_label = paste(date, depth, sep = "_")) %>%
  select(sample_label, otu_id, count) %>%
  pivot_wider(names_from = otu_id, values_from = count, values_fill = 0) %>%
  tibble::column_to_rownames("sample_label")

otu_matrix <- as.matrix(otu_pooled_wide)

# ------------------------------------------------------------
# 7) Alpha diversity
# ------------------------------------------------------------
alpha_vals <- tibble(
  sample_label = rownames(otu_matrix),
  Richness   = specnumber(otu_matrix),
  Shannon    = diversity(otu_matrix, index = "shannon"),
  Simpson    = diversity(otu_matrix, index = "simpson"),
  expShannon = exp(diversity(otu_matrix, index = "shannon")),
  invSimpson = diversity(otu_matrix, index = "invsimpson")
)

meta_pooled <- otu_pooled %>%
  distinct(date, depth) %>%
  mutate(
    sample_label = paste(date, depth, sep = "_"),
    layer   = depth_to_layer(depth),
    habitat = if_else(depth == "shoreline", "shoreline", "water_column")
  )

# ------------------------------------------------------------
# 8) Pool environmental / Rinko variables by MEAN
# ------------------------------------------------------------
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
    habitat = if_else(depth == "shoreline", "shoreline", "water_column")
  )

alpha_df <- alpha_vals %>%
  left_join(meta_pooled, by = "sample_label")

alpha_env <- alpha_df %>%
  left_join(
    meta_env_pooled %>%
      select(-layer, -habitat),
    by = c("sample_label", "date", "depth")
  )

# ------------------------------------------------------------
# 9) Prepare revised UVP6 variables: mean across 3 thresholding methods
# ------------------------------------------------------------
uvp_avg <- uvp %>%
  transmute(
    date,
    depth,
    uvp6_count_per_L_mean3 = rowMeans(
      cbind(
        uvp6_count_per_L_MaxEntropy,
        uvp6_count_per_L_RenyiEntropy,
        uvp6_count_per_L_Yen
      ),
      na.rm = TRUE
    ),
    uvp6_total_area_per_L_mean3 = rowMeans(
      cbind(
        uvp6_total_area_per_L_MaxEntropy,
        uvp6_total_area_per_L_RenyiEntropy,
        uvp6_total_area_per_L_Yen
      ),
      na.rm = TRUE
    ),
    uvp6_eq_diameter_um_mean3 = rowMeans(
      cbind(
        uvp6_eq_diameter_um_MaxEntropy,
        uvp6_eq_diameter_um_RenyiEntropy,
        uvp6_eq_diameter_um_Yen
      ),
      na.rm = TRUE
    ),
    uvp6_perc_area_pct_mean3 = rowMeans(
      cbind(
        uvp6_perc_area_pct_MaxEntropy,
        uvp6_perc_area_pct_RenyiEntropy,
        uvp6_perc_area_pct_Yen
      ),
      na.rm = TRUE
    )
  ) %>%
  mutate(
    across(starts_with("uvp6_"), ~ ifelse(is.nan(.x), NA_real_, .x))
  )

# ------------------------------------------------------------
# 10) Join alpha + UVP6 on overlapping dates/depths only
# ------------------------------------------------------------
alpha_uvp_overlap <- alpha_df %>%
  filter(habitat == "water_column") %>%
  filter(date %in% unique(uvp_avg$date))

common_depths <- intersect(unique(alpha_uvp_overlap$depth), unique(uvp_avg$depth))

alpha_uvp_overlap <- alpha_uvp_overlap %>%
  filter(depth %in% common_depths)

uvp_avg_overlap <- uvp_avg %>%
  filter(
    date %in% unique(alpha_uvp_overlap$date),
    depth %in% common_depths
  )

dat_cor_uvp <- alpha_uvp_overlap %>%
  left_join(uvp_avg_overlap, by = c("date", "depth"))

# ------------------------------------------------------------
# 11) Correlation sets
# ------------------------------------------------------------
alpha_metrics <- c("Richness", "expShannon", "invSimpson")

# selected, non-repetitive environmental variables for main figure
env_vars_main <- c(
  "Temp. [deg C]",
  "Chl-Flu. [ppb]",
  "Turb-M [FTU]",
  "DO [mg/l]"
)

env_vars_main <- env_vars_main[env_vars_main %in% names(alpha_env)]

uvp_vars <- c(
  "uvp6_count_per_L_mean3",
  "uvp6_total_area_per_L_mean3",
  "uvp6_eq_diameter_um_mean3",
  "uvp6_perc_area_pct_mean3"
)

# alpha vs selected environment/Rinko
dat_cor_env <- alpha_env %>%
  filter(habitat == "water_column")

cor_alpha_env <- expand.grid(
  AlphaMetric = alpha_metrics,
  EnvVariable = env_vars_main,
  stringsAsFactors = FALSE
) %>%
  as_tibble() %>%
  rowwise() %>%
  mutate(
    tmp = list(safe_spearman(
      dat_cor_env[[AlphaMetric]],
      dat_cor_env[[EnvVariable]]
    ))
  ) %>%
  tidyr::unnest(tmp) %>%
  ungroup() %>%
  mutate(
    p_adj_BH = p.adjust(p, method = "BH"),
    AlphaMetric = recode(
      AlphaMetric,
      Richness   = "Richness",
      expShannon = "expShannon",
      invSimpson = "InvSimpson"
    ),
    EnvVariable = recode(
      EnvVariable,
      "Temp. [deg C]"  = "Temperature\n(°C)",
      "Chl-Flu. [ppb]" = "Chl fluorescence\n(ppb)",
      "Turb-M [FTU]"   = "Turbidity\n(FTU)",
      "DO [mg/l]"      = "Dissolved oxygen\n(mg L⁻¹)"
    )
  )

# alpha vs UVP6, kept as supplementary
cor_alpha_uvp <- expand.grid(
  AlphaMetric = alpha_metrics,
  UVP6Metric  = uvp_vars,
  stringsAsFactors = FALSE
) %>%
  as_tibble() %>%
  rowwise() %>%
  mutate(
    tmp = list(safe_spearman(
      dat_cor_uvp[[AlphaMetric]],
      dat_cor_uvp[[UVP6Metric]]
    ))
  ) %>%
  tidyr::unnest(tmp) %>%
  ungroup() %>%
  mutate(
    p_adj_BH = p.adjust(p, method = "BH"),
    AlphaMetric = recode(
      AlphaMetric,
      Richness   = "Richness",
      expShannon = "expShannon",
      invSimpson = "InvSimpson"
    ),
    UVP6Metric = recode(
      UVP6Metric,
      uvp6_count_per_L_mean3      = "Particle count\n(L⁻¹)",
      uvp6_total_area_per_L_mean3 = "Total particle area\n(µm² L⁻¹)",
      uvp6_eq_diameter_um_mean3   = "Particle size\n(µm)",
      uvp6_perc_area_pct_mean3    = "Particle area\n(%)"
    )
  )

# ------------------------------------------------------------
# 12) Print tables
# ------------------------------------------------------------
cat("\n=== Spearman correlations: alpha diversity vs selected environment/Rinko ===\n")
print(cor_alpha_env, n = 100)

cat("\n=== Spearman correlations: alpha diversity vs revised UVP6 ===\n")
print(cor_alpha_uvp, n = 100)

# ------------------------------------------------------------
# 13) Prepare heatmap data
# ------------------------------------------------------------
alpha_order <- c("Richness", "expShannon", "InvSimpson")

env_order <- c(
  "Temperature\n(°C)",
  "Chl fluorescence\n(ppb)",
  "Turbidity\n(FTU)",
  "Dissolved oxygen\n(mg L⁻¹)"
)

uvp_order <- c(
  "Particle count\n(L⁻¹)",
  "Total particle area\n(µm² L⁻¹)",
  "Particle size\n(µm)",
  "Particle area\n(%)"
)

cor_alpha_env_plot <- cor_alpha_env %>%
  mutate(
    AlphaMetric = factor(AlphaMetric, levels = rev(alpha_order)),
    EnvVariable = factor(EnvVariable, levels = env_order),
    sig = case_when(
      is.na(p_adj_BH)  ~ "",
      p_adj_BH < 0.001 ~ "***",
      p_adj_BH < 0.01  ~ "**",
      p_adj_BH < 0.05  ~ "*",
      TRUE             ~ ""
    ),
    label = ifelse(is.na(r), "NA", paste0(sprintf("%.2f", r), sig))
  )

cor_alpha_uvp_plot <- cor_alpha_uvp %>%
  mutate(
    AlphaMetric = factor(AlphaMetric, levels = rev(alpha_order)),
    UVP6Metric = factor(UVP6Metric, levels = uvp_order),
    sig = case_when(
      is.na(p_adj_BH)  ~ "",
      p_adj_BH < 0.001 ~ "***",
      p_adj_BH < 0.01  ~ "**",
      p_adj_BH < 0.05  ~ "*",
      TRUE             ~ ""
    ),
    label = ifelse(is.na(r), "NA", paste0(sprintf("%.2f", r), sig))
  )

# ------------------------------------------------------------
# 14) Manuscript-friendly shared theme
# ------------------------------------------------------------
theme_heatmap_ms <- theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      vjust = 1,
      color = "black",
      size = 11
    ),
    axis.text.y = element_text(
      color = "black",
      size = 11
    ),
    axis.title.x = element_text(
      color = "black",
      margin = margin(t = 8),
      size = 12
    ),
    axis.title.y = element_text(
      color = "black",
      margin = margin(r = 8),
      size = 12
    ),
    legend.title = element_text(
      color = "black",
      size = 11
    ),
    legend.text = element_text(
      color = "black",
      size = 10
    ),
    legend.key.height = unit(0.65, "cm"),
    legend.key.width  = unit(0.35, "cm"),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.45
    ),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.margin = margin(6, 6, 6, 6)
  )

# ------------------------------------------------------------
# 15) MAIN heatmap: alpha vs selected environmental/Rinko variables
# ------------------------------------------------------------
p_cor_env_main <- ggplot(
  cor_alpha_env_plot,
  aes(x = EnvVariable, y = AlphaMetric, fill = r)
) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = label), size = 4.0, color = "black") +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#B43C30",
    midpoint = 0,
    limits = c(-1, 1),
    na.value = "grey90",
    name = "Spearman\nrho"
  ) +
  labs(
    x = "Environmental variable",
    y = "Alpha-diversity metric"
  ) +
  coord_fixed(ratio = 1.15) +
  theme_heatmap_ms

print(p_cor_env_main)

# ------------------------------------------------------------
# 16) SUPPLEMENTARY heatmap: alpha vs UVP6 particle metrics
# ------------------------------------------------------------
p_cor_uvp_supp <- ggplot(
  cor_alpha_uvp_plot,
  aes(x = UVP6Metric, y = AlphaMetric, fill = r)
) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = label), size = 4.0, color = "black") +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#B43C30",
    midpoint = 0,
    limits = c(-1, 1),
    na.value = "grey90",
    name = "Spearman\nrho"
  ) +
  labs(
    x = "UVP6 particle metric",
    y = "Alpha-diversity metric"
  ) +
  coord_fixed(ratio = 1.15) +
  theme_heatmap_ms

print(p_cor_uvp_supp)

# ------------------------------------------------------------
# 17) Optional saves
# ------------------------------------------------------------
# readr::write_csv(cor_alpha_env, "Spearman_alpha_vs_selected_environment_Rinko.csv")
# readr::write_csv(cor_alpha_uvp, "Spearman_alpha_vs_revised_UVP6.csv")

# ggsave("MAIN_Spearman_alpha_vs_selected_environment_Rinko.png",
#        p_cor_env_main, width = 7.2, height = 3.8, dpi = 300)

# ggsave("MAIN_Spearman_alpha_vs_selected_environment_Rinko.pdf",
#        p_cor_env_main, width = 7.2, height = 3.8)

# ggsave("SUPPL_Spearman_alpha_vs_revised_UVP6.png",
#        p_cor_uvp_supp, width = 6.7, height = 3.8, dpi = 300)

# ggsave("SUPPL_Spearman_alpha_vs_revised_UVP6.pdf",
#        p_cor_uvp_supp, width = 6.7, height = 3.8)