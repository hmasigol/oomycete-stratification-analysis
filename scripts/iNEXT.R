# ============================================================
# FULL iNEXT ANALYSIS ONLY
# Technical replicates pooled by SUM (OTU counts) per date×depth
#
# OUTPUTS:
# - pooled sample library sizes
# - pooled-sample sample coverage (DataInfo)
# - layer-level sample coverage (DataInfo)
# - full iNEXT richness analysis for all pooled samples
# - asymptotic richness estimates
# - size-based and coverage-based outputs
# - less-busy rarefaction/extrapolation plot (3-panel by date)
#
# NOTE:
# - This script is independent from the alpha-diversity script
# - iNEXT is run here only for richness (q = c(0, 1, 2))
# ============================================================

library(tidyverse)
library(iNEXT)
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
# Helper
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

depth_label = factor(
  depth_label,
  levels = c("Shoreline", "Surface", "3 m", "9 m", "10 m", "11 m", "20 m", "30 m")
),
q_label = case_when(
  .data[[order_col]] == 0 ~ "q = 0: Richness",
  .data[[order_col]] == 1 ~ "q = 1: Shannon diversity",
  .data[[order_col]] == 2 ~ "q = 2: Simpson diversity"
)

depth_label_map <- c(
  "shoreline" = "Shoreline",
  "surface"   = "Surface",
  "3"         = "3 m",
  "9"         = "9 m",
  "10"        = "10 m",
  "11"        = "11 m",
  "20"        = "20 m",
  "30"        = "30 m"
)

depth_colors <- c(
  "Shoreline" = "grey45",
  "Surface"   = "#1f78b4",
  "3 m"       = "#33a02c",
  "9 m"       = "#e31a1c",
  "10 m"      = "#ff7f00",
  "11 m"      = "#6a3d9a",
  "20 m"      = "#b15928",
  "30 m"      = "#b2df8a"
)

theme_pub <- theme_bw(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.3),
    strip.text = element_text(face = "bold"),
    strip.background = element_rect(fill = "grey95", color = "black"),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

# ------------------------------------------------------------
# 1) Tidy OTU table and attach metadata
# ------------------------------------------------------------
otu_long <- otu %>%
  pivot_longer(-otu_id, names_to = "sample_id", values_to = "count") %>%
  left_join(meta, by = "sample_id") %>%
  mutate(count = replace_na(count, 0))

# ------------------------------------------------------------
# 2) Pool technical replicates by date × depth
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
    habitat = dplyr::if_else(depth == "shoreline", "shoreline", "water_column")
  ) %>%
  mutate(
    depth = factor(depth, levels = depth_levels_all),
    depth_label = unname(depth_label_map[as.character(depth)])
  )

# ------------------------------------------------------------
# 3) Library sizes of pooled samples
# ------------------------------------------------------------
lib_size_df <- tibble(
  sample_label = rownames(otu_matrix),
  reads = rowSums(otu_matrix)
) %>%
  left_join(meta_pooled, by = "sample_label") %>%
  arrange(date, depth)

cat("\n=== Library size per pooled sample ===\n")
print(lib_size_df, n = 200)

# ------------------------------------------------------------
# 4) iNEXT input for pooled samples
# ------------------------------------------------------------
inext_input <- lapply(seq_len(nrow(otu_matrix)), function(i) otu_matrix[i, ])
names(inext_input) <- rownames(otu_matrix)

# ------------------------------------------------------------
# 5) Pooled-sample DataInfo (sample coverage etc.)
# ------------------------------------------------------------
coverage_simple <- DataInfo(inext_input, datatype = "abundance") %>%
  as_tibble() %>%
  rename(sample_label = Assemblage) %>%
  left_join(meta_pooled, by = "sample_label") %>%
  left_join(
    tibble(
      sample_label = rownames(otu_matrix),
      reads = rowSums(otu_matrix)
    ),
    by = "sample_label"
  ) %>%
  arrange(date, depth)

cat("\n=== iNEXT DataInfo: pooled samples ===\n")
print(coverage_simple, n = 200)

cat("\n=== Range of pooled-sample coverage (SC) ===\n")
print(range(coverage_simple$SC, na.rm = TRUE))

# ------------------------------------------------------------
# 6) Coverage bar plot for pooled samples
# ------------------------------------------------------------
p_coverage_bar <- coverage_simple %>%
  ggplot(aes(x = depth, y = SC, fill = habitat)) +
  geom_col(color = "black", linewidth = 0.2) +
  facet_wrap(~ date, scales = "free_x") +
  labs(
    x = "Depth",
    y = "Sample coverage (SC)",
    title = "Sampling completeness of pooled samples"
  ) +
  theme_pub +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(p_coverage_bar)

# ------------------------------------------------------------
# 7) Layer-level pooled completeness
# ------------------------------------------------------------
otu_pooled_layer <- otu_pooled %>%
  mutate(layer = depth_to_layer(depth)) %>%
  filter(layer %in% c("Shoreline", "Epilimnion", "Thermocline", "Hypolimnion"))

otu_layer <- otu_pooled_layer %>%
  group_by(layer, otu_id) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop")

otu_layer_wide <- otu_layer %>%
  pivot_wider(names_from = otu_id, values_from = count, values_fill = 0) %>%
  as.data.frame()

rownames(otu_layer_wide) <- otu_layer_wide$layer
otu_layer_wide$layer <- NULL

otu_layer_matrix <- as.matrix(otu_layer_wide)

inext_layer_input <- lapply(seq_len(nrow(otu_layer_matrix)), function(i) otu_layer_matrix[i, ])
names(inext_layer_input) <- rownames(otu_layer_matrix)

layer_coverage <- DataInfo(inext_layer_input, datatype = "abundance") %>%
  as_tibble()

cat("\n=== iNEXT DataInfo: layer-level pooled samples ===\n")
print(layer_coverage, n = 100)

cat("\n=== Range of layer-level coverage (SC) ===\n")
print(range(layer_coverage$SC, na.rm = TRUE))

# ------------------------------------------------------------
# 8) FULL iNEXT ANALYSIS FOR ALL POOLED SAMPLES
# q = c(0, 1, 2) (richness)
# ------------------------------------------------------------
full_endpoint <- max(sapply(inext_input, sum))

cat("\n=== Full iNEXT endpoint ===\n")
print(full_endpoint)

full_inext_time <- system.time({
  inext_full_out <- iNEXT(
    x = inext_input,
    q = c(0, 1, 2),
    datatype = "abundance",
    endpoint = full_endpoint
  )
})

cat("\n=== Runtime for full iNEXT ===\n")
print(full_inext_time)

cat("\n=== Full iNEXT object ===\n")
print(inext_full_out)

cat("\n=== Full iNEXT DataInfo ===\n")
print(inext_full_out$DataInfo)

cat("\n=== Full iNEXT Asymptotic estimates ===\n")
print(inext_full_out$AsyEst)

cat("\n=== Full iNEXT size-based estimates (first 50 rows) ===\n")
print(head(inext_full_out$iNextEst$size_based, 50))

cat("\n=== Full iNEXT coverage-based estimates (first 50 rows) ===\n")
print(head(inext_full_out$iNextEst$coverage_based, 50))

# ------------------------------------------------------------
# 9) Richness-only asymptotic estimates
# ------------------------------------------------------------
inext_full_richness <- inext_full_out$AsyEst %>%
  as_tibble() %>%
  filter(Diversity == "Species richness")

cat("\n=== Full iNEXT richness only: Observed vs Estimator ===\n")
print(inext_full_richness, n = 200)

# ------------------------------------------------------------
# 10) Less-busy rarefaction / extrapolation plot
#     q = 0, 1, and 2 shown by rows
#     dates shown by columns
# ------------------------------------------------------------
size_based_df <- as_tibble(inext_full_out$iNextEst$size_based)

# robust column detection for iNEXT output
assemblage_col <- c("Assemblage", "site")[c("Assemblage", "site") %in% names(size_based_df)][1]
size_col       <- c("m", "t", "x")[c("m", "t", "x") %in% names(size_based_df)][1]
method_col     <- c("Method", "method")[c("Method", "method") %in% names(size_based_df)][1]
order_col      <- c("Order.q", "order")[c("Order.q", "order") %in% names(size_based_df)][1]
lcl_col        <- c("qD.LCL", "qD.LCL.95")[c("qD.LCL", "qD.LCL.95") %in% names(size_based_df)][1]
ucl_col        <- c("qD.UCL", "qD.UCL.95")[c("qD.UCL", "qD.UCL.95") %in% names(size_based_df)][1]

rare_curve_df <- size_based_df %>%
  filter(.data[[order_col]] %in% c(0, 1, 2)) %>%
  rename(
    sample_label = !!assemblage_col,
    sample_size  = !!size_col,
    Method       = !!method_col,
    qD_LCL       = !!lcl_col,
    qD_UCL       = !!ucl_col
  ) %>%
  left_join(
    meta_pooled %>%
      select(sample_label, date, depth, depth_label, layer, habitat),
    by = "sample_label"
  ) %>%
  mutate(
    date = factor(date, levels = unique(meta_pooled$date)),
    depth = factor(as.character(depth), levels = depth_levels_all),
    depth_label = factor(
      depth_label,
      levels = c("Shoreline", "Surface", "3 m", "9 m", "10 m", "11 m", "20 m", "30 m")
    ),
    Method = factor(Method, levels = c("Rarefaction", "Observed", "Extrapolation")),
    q_label = case_when(
      .data[[order_col]] == 0 ~ "q = 0: Richness",
      .data[[order_col]] == 1 ~ "q = 1: Shannon diversity",
      .data[[order_col]] == 2 ~ "q = 2: Simpson diversity"
    )
  )

rare_curve_lines <- rare_curve_df %>%
  filter(Method %in% c("Rarefaction", "Extrapolation"))

observed_points <- rare_curve_df %>%
  filter(Method == "Observed")

p_inext_full_split <- ggplot() +
  geom_ribbon(
    data = rare_curve_lines,
    aes(
      x = sample_size,
      ymin = qD_LCL,
      ymax = qD_UCL,
      group = interaction(sample_label, Method),
      fill = depth_label
    ),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(
    data = rare_curve_lines,
    aes(
      x = sample_size,
      y = qD,
      color = depth_label,
      linetype = Method,
      group = interaction(sample_label, Method)
    ),
    linewidth = 0.8
  ) +
  geom_point(
    data = observed_points,
    aes(
      x = sample_size,
      y = qD,
      color = depth_label
    ),
    size = 2
  ) +
  facet_grid(q_label ~ date, scales = "free_y") +
  scale_color_manual(values = depth_colors, name = "Depth") +
  scale_fill_manual(values = depth_colors, guide = "none") +
  scale_linetype_manual(
    values = c("Rarefaction" = "solid", "Extrapolation" = "dashed"),
    breaks = c("Rarefaction", "Extrapolation"),
    name = NULL
  ) +
  labs(
    title = "iNEXT rarefaction/extrapolation for pooled samples",
    x = "Sequencing depth (reads)",
    y = "Hill diversity"
  ) +
  theme_pub +
  theme(
    legend.position = "right"
  )

print(p_inext_full_split)

# ------------------------------------------------------------
# 11) Optional saves
# ------------------------------------------------------------

# Coverage plot
# ggsave("SUPPL_sample_coverage_barplot.png",
#        p_coverage_bar, width = 11, height = 6, dpi = 300)

# Less-busy full iNEXT plot
# ggsave("FULL_iNEXT_all_pooled_samples_split_by_date.png",
#        p_inext_full_split, width = 14, height = 5.2, dpi = 300)

# Tables
# write_csv(lib_size_df,          "Pooled_library_sizes.csv")
# write_csv(coverage_simple,      "iNEXT_DataInfo_pooled_sample_coverage.csv")
# write_csv(layer_coverage,       "iNEXT_DataInfo_layer_coverage.csv")
# write_csv(inext_full_richness,  "FULL_iNEXT_all_pooled_samples_richness.csv")
# write_csv(as_tibble(inext_full_out$DataInfo), "FULL_iNEXT_all_pooled_samples_DataInfo.csv")
# write_csv(as_tibble(inext_full_out$AsyEst), "FULL_iNEXT_all_pooled_samples_AsyEst.csv")
# write_csv(as_tibble(inext_full_out$iNextEst$size_based), "FULL_iNEXT_all_pooled_samples_size_based.csv")
# write_csv(as_tibble(inext_full_out$iNextEst$coverage_based), "FULL_iNEXT_all_pooled_samples_coverage_based.csv")