# ──────────────────────────────────────────────
# NMDS / PCoA WORKFLOW: THREE FIGURES IN ONE SCRIPT
#
# FIGURE 1:
# - PCoA with shoreline included
# - NO envfit
#
# FIGURE 2:
# - NMDS with shoreline excluded
# - WITH envfit
#
# FIGURE 3:
# - PCoA with shoreline excluded
# - WITH envfit
#
# COMMON FEATURES:
# - TECH reps pooled by SUM (date × depth)
# - Bray-Curtis on relative abundance
# - PERMANOVA / PERMDISP printed for each version
# - Pairwise PERMANOVA added for water-column depth and layer
# ──────────────────────────────────────────────

library(tidyverse)
library(vegan)
library(pairwiseAdonis)
library(ggnewscale)
library(colorspace)
library(permute)
library(ggrepel)
library(grid)

# === File paths (EDIT) ===
otu_path  <- "data/otu_table.tsv"
meta_path <- "data/sample_metadata - Copy.tsv"

# === Settings ===
set.seed(123)
N_PERM <- 999
ALPHA_BH <- 0.05
ALPHA_RAW <- 0.05
ARROW_TARGET_FRAC <- 0.35
MIN_N_ENVFIT <- 4
MAX_OVERLAPS <- 50

# variables to DISPLAY on each ordination
nmds_display_vars <- c(
  "DO [mg/l]",
  "Temp. [deg C]",
  "uvp6_eq_diameter_um_mean3"
)

pcoa_display_vars <- c(
  "DO [mg/l]",
  "Temp. [deg C]",
  "Density [kg/m^3]",
  "uvp6_eq_diameter_um_mean3"
)

pretty_lab <- c(
  "Temp. [deg C]"             = "Temperature",
  "Turb-M [FTU]"              = "Turb-M",
  "DO [mg/l]"                 = "DO",
  "DO [mg/L]"                 = "DO",
  "DO [%]"                    = "DO (%)",
  "Chl-a [ug/l]"              = "Chl-a",
  "Chl-a [ug/L]"              = "Chl-a",
  "Chl-Flu. [ppb]"            = "Chl-Flu.",
  "Density [kg/m^3]"          = "Density",
  "uvp6_eq_diameter_um_mean3" = "particle equivalent diameter"
)

# depth colors
depth_colors_all <- c(
  "shoreline" = "grey55",
  "0"  = "#1f78b4",
  "3"  = "#33a02c",
  "9"  = "#e31a1c",
  "10" = "#ff7f00",
  "11" = "#6a3d9a",
  "20" = "#b15928",
  "30" = "#b2df8a"
)

depth_colors_wc <- c(
  "0"  = "#1f78b4",
  "3"  = "#33a02c",
  "9"  = "#e31a1c",
  "10" = "#ff7f00",
  "11" = "#6a3d9a",
  "20" = "#b15928",
  "30" = "#b2df8a"
)

zone_colors_all <- setNames(
  qualitative_hcl(n = 4, palette = "Dark 2"),
  c("Shoreline", "Epilimnion", "Thermocline", "Hypolimnion")
)

zone_colors_wc <- setNames(
  qualitative_hcl(n = 3, palette = "Dark 2"),
  c("Epilimnion", "Thermocline", "Hypolimnion")
)

# ──────────────────────────────────────────────
# Publication-friendly ordination theme
# ──────────────────────────────────────────────
theme_ord_pub <- theme_classic(base_size = 14) +
  theme(
    axis.text        = element_text(color = "black"),
    axis.title       = element_text(color = "black"),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.line        = element_blank(),
    legend.title     = element_text(face = "plain", color = "black"),
    legend.text      = element_text(size = 11, color = "black"),
    legend.key.size  = unit(0.75, "lines"),
    legend.position  = "right",
    plot.margin      = margin(6, 6, 6, 6)
  )

# ──────────────────────────────────────────────
# Helpers
# ──────────────────────────────────────────────
to_num <- function(x){
  x <- as.character(x)
  x <- gsub("%", "", x)
  x <- gsub(",", ".", x)
  x <- gsub(" ", "", x)
  suppressWarnings(as.numeric(x))
}

zscore <- function(x){
  x <- as.numeric(x)
  if (!any(is.finite(x))) return(x)
  mu <- mean(x, na.rm = TRUE)
  sdv <- sd(x, na.rm = TRUE)
  if (!is.finite(sdv) || sdv == 0) return(x * NA_real_)
  (x - mu) / sdv
}

# ──────────────────────────────────────────────
# 1) Load OTU + Metadata
# ──────────────────────────────────────────────
otu <- readr::read_tsv(otu_path, show_col_types = FALSE)

meta <- readr::read_tsv(meta_path, show_col_types = FALSE) %>%
  mutate(
    date  = as.character(date),
    depth = as.character(depth)
  ) %>%
  mutate(
    uvp6_eq_diameter_um_mean3 = rowMeans(
      cbind(
        uvp6_eq_diameter_um_MaxEntropy,
        uvp6_eq_diameter_um_RenyiEntropy,
        uvp6_eq_diameter_um_Yen
      ),
      na.rm = TRUE
    ),
    uvp6_eq_diameter_um_mean3 = ifelse(
      is.nan(uvp6_eq_diameter_um_mean3),
      NA_real_,
      uvp6_eq_diameter_um_mean3
    )
  ) %>%
  filter(depth != "5")

# ──────────────────────────────────────────────
# 2) OTU tidy + join metadata
# ──────────────────────────────────────────────
otu_long <- otu %>%
  pivot_longer(-otu_id, names_to = "sample_id", values_to = "count") %>%
  left_join(meta, by = "sample_id")

bad_join <- otu_long %>%
  filter(is.na(date) | is.na(depth)) %>%
  distinct(sample_id)

if (nrow(bad_join) > 0) {
  stop(
    "Some OTU sample IDs were not matched in metadata: ",
    paste(bad_join$sample_id, collapse = ", ")
  )
}

# ──────────────────────────────────────────────
# 3) Pooled OTU tables
# ──────────────────────────────────────────────

# all samples including shoreline
otu_pooled_all <- otu_long %>%
  group_by(date, depth, otu_id) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop")

otu_mat_all <- otu_pooled_all %>%
  mutate(sample_label = paste(date, depth, sep = "_")) %>%
  select(sample_label, otu_id, count) %>%
  pivot_wider(names_from = otu_id, values_from = count, values_fill = 0) %>%
  column_to_rownames("sample_label")

otu_mat_all <- decostand(otu_mat_all, method = "total")

# water-column only
otu_pooled_wc <- otu_long %>%
  filter(depth != "shoreline") %>%
  group_by(date, depth, otu_id) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop")

otu_mat_wc <- otu_pooled_wc %>%
  mutate(sample_label = paste(date, depth, sep = "_")) %>%
  select(sample_label, otu_id, count) %>%
  pivot_wider(names_from = otu_id, values_from = count, values_fill = 0) %>%
  column_to_rownames("sample_label")

otu_mat_wc <- decostand(otu_mat_wc, method = "total")

# ──────────────────────────────────────────────
# 4) Metadata tables
# ──────────────────────────────────────────────

# with shoreline
meta_pooled_all <- otu_pooled_all %>%
  distinct(date, depth) %>%
  mutate(
    sample_label = paste(date, depth, sep = "_"),
    representative.of = case_when(
      depth == "shoreline"          ~ "Shoreline",
      depth %in% c("0", "3")        ~ "Epilimnion",
      depth %in% c("9", "10", "11") ~ "Thermocline",
      depth %in% c("20", "30")      ~ "Hypolimnion",
      TRUE                          ~ "Other"
    ),
    is_shoreline = depth == "shoreline",
    depth_label = case_when(
      depth == "shoreline" ~ "Shoreline",
      TRUE ~ paste0(depth, " m")
    )
  ) %>%
  distinct(sample_label, .keep_all = TRUE) %>%
  slice(match(rownames(otu_mat_all), sample_label))

stopifnot(identical(meta_pooled_all$sample_label, rownames(otu_mat_all)))

meta_pooled_all <- meta_pooled_all %>%
  mutate(
    depth = factor(depth, levels = c("shoreline", "0", "3", "9", "10", "11", "20", "30")),
    depth_label = factor(
      depth_label,
      levels = c("Shoreline", "0 m", "3 m", "9 m", "10 m", "11 m", "20 m", "30 m")
    ),
    representative.of = factor(
      representative.of,
      levels = c("Shoreline", "Epilimnion", "Thermocline", "Hypolimnion", "Other")
    ),
    date = factor(date),
    is_shoreline = as.logical(is_shoreline)
  )

# no shoreline
meta_pooled_wc <- otu_pooled_wc %>%
  distinct(date, depth) %>%
  mutate(
    sample_label = paste(date, depth, sep = "_"),
    representative.of = case_when(
      depth %in% c("0", "3")        ~ "Epilimnion",
      depth %in% c("9", "10", "11") ~ "Thermocline",
      depth %in% c("20", "30")      ~ "Hypolimnion",
      TRUE                          ~ "Other"
    ),
    depth_label = paste0(depth, " m")
  ) %>%
  distinct(sample_label, .keep_all = TRUE) %>%
  slice(match(rownames(otu_mat_wc), sample_label))

stopifnot(identical(meta_pooled_wc$sample_label, rownames(otu_mat_wc)))

meta_pooled_wc <- meta_pooled_wc %>%
  mutate(
    depth = factor(depth, levels = c("0", "3", "9", "10", "11", "20", "30")),
    depth_label = factor(
      depth_label,
      levels = c("0 m", "3 m", "9 m", "10 m", "11 m", "20 m", "30 m")
    ),
    representative.of = factor(
      representative.of,
      levels = c("Epilimnion", "Thermocline", "Hypolimnion", "Other")
    ),
    date = factor(date)
  )

# ──────────────────────────────────────────────
# 5) NMDS ordinations
# ──────────────────────────────────────────────
bray_all <- vegdist(otu_mat_all, method = "bray")
bray_wc  <- vegdist(otu_mat_wc,  method = "bray")

nmds_all <- metaMDS(
  otu_mat_all,
  distance = "bray",
  k = 2,
  trymax = 100,
  autotransform = FALSE
)

nmds_wc <- metaMDS(
  otu_mat_wc,
  distance = "bray",
  k = 2,
  trymax = 100,
  autotransform = FALSE
)

scores_all <- scores(nmds_all, display = "sites") %>%
  as.data.frame() %>%
  rownames_to_column("sample_label") %>%
  left_join(meta_pooled_all, by = "sample_label")

scores_wc <- scores(nmds_wc, display = "sites") %>%
  as.data.frame() %>%
  rownames_to_column("sample_label") %>%
  left_join(meta_pooled_wc, by = "sample_label")

# ──────────────────────────────────────────────
# 6) PERMANOVA / PERMDISP
# ──────────────────────────────────────────────
cat("\n================ WITH SHORELINE ================\n")
ctrl_all <- how(nperm = N_PERM)
setBlocks(ctrl_all) <- meta_pooled_all$date

cat("\n--- PERMANOVA (blocked within date): Depth ---\n")
print(adonis2(bray_all ~ depth, data = meta_pooled_all, permutations = ctrl_all))

cat("\n--- PERMANOVA (blocked within date): Shoreline vs Pelagic ---\n")
print(adonis2(bray_all ~ is_shoreline, data = meta_pooled_all, permutations = ctrl_all))

cat("\n--- PERMANOVA (blocked within date): Representative Layer ---\n")
print(adonis2(bray_all ~ representative.of, data = meta_pooled_all, permutations = ctrl_all))

cat("\n--- PERMDISP by Depth ---\n")
print(permutest(betadisper(bray_all, meta_pooled_all$depth), permutations = N_PERM))

cat("\n--- PERMDISP by Layer ---\n")
print(permutest(betadisper(bray_all, meta_pooled_all$representative.of), permutations = N_PERM))

cat("\n================ NO SHORELINE ================\n")
ctrl_wc <- how(nperm = N_PERM)
setBlocks(ctrl_wc) <- meta_pooled_wc$date

cat("\n--- PERMANOVA (blocked within date): Depth ---\n")
print(adonis2(bray_wc ~ depth, data = meta_pooled_wc, permutations = ctrl_wc))

cat("\n--- PERMANOVA (blocked within date): Representative Layer ---\n")
print(adonis2(bray_wc ~ representative.of, data = meta_pooled_wc, permutations = ctrl_wc))

cat("\n--- PERMDISP by Depth ---\n")
print(permutest(betadisper(bray_wc, meta_pooled_wc$depth), permutations = N_PERM))

cat("\n--- PERMDISP by Layer ---\n")
print(permutest(betadisper(bray_wc, meta_pooled_wc$representative.of), permutations = N_PERM))

# ──────────────────────────────────────────────
# 6B) PAIRWISE PERMANOVA (water-column only)
# ──────────────────────────────────────────────
cat("\n================ PAIRWISE PERMANOVA ================\n")

meta_pair_wc <- as.data.frame(meta_pooled_wc)
meta_pair_wc$date <- as.factor(meta_pair_wc$date)
meta_pair_wc$depth <- as.factor(meta_pair_wc$depth)
meta_pair_wc$representative.of <- as.factor(meta_pair_wc$representative.of)

date_strata_wc <- meta_pair_wc$date

print(class(meta_pair_wc))
print(class(meta_pair_wc$date))
print(class(meta_pair_wc$depth))
print(class(meta_pair_wc$representative.of))
print(class(date_strata_wc))

cat("\n--- Pairwise PERMANOVA: Depth (water-column only) ---\n")
pairwise_depth_wc <- pairwise.adonis2(
  bray_wc ~ depth,
  data = meta_pair_wc,
  strata = date_strata_wc,
  p.adjust.m = "BH",
  perm = N_PERM
)

cat("\n--- Pairwise PERMANOVA: Layer (water-column only) ---\n")
pairwise_layer_wc <- pairwise.adonis2(
  bray_wc ~ representative.of,
  data = meta_pair_wc,
  strata = date_strata_wc,
  p.adjust.m = "BH",
  perm = N_PERM
)

print(pairwise_depth_wc)
print(pairwise_layer_wc)

# ──────────────────────────────────────────────
# 7) FIGURE 1: WITH SHORELINE, PCoA, NO ENVFIT
# ──────────────────────────────────────────────
pcoa_all <- cmdscale(bray_all, k = 2, eig = TRUE)

pcoa_scores_all <- as.data.frame(pcoa_all$points) %>%
  setNames(c("PCoA1", "PCoA2")) %>%
  rownames_to_column("sample_label") %>%
  left_join(meta_pooled_all, by = "sample_label")

eig_vals_all <- pcoa_all$eig
eig_pos_all  <- eig_vals_all[eig_vals_all > 0]
pcoa1_var_all <- 100 * eig_pos_all[1] / sum(eig_pos_all)
pcoa2_var_all <- 100 * eig_pos_all[2] / sum(eig_pos_all)

centroids_all <- pcoa_scores_all %>%
  group_by(depth, depth_label) %>%
  summarise(
    PCoA1 = mean(PCoA1),
    PCoA2 = mean(PCoA2),
    .groups = "drop"
  )

scores_with_centroid_all <- pcoa_scores_all %>%
  left_join(
    centroids_all %>% select(depth, PCoA1, PCoA2),
    by = "depth",
    suffix = c("", "_centroid")
  )

hulls_all <- pcoa_scores_all %>%
  filter(!is.na(representative.of), representative.of != "Other") %>%
  group_by(representative.of) %>%
  slice(chull(PCoA1, PCoA2)) %>%
  ungroup()

date_levels_all <- levels(meta_pooled_all$date)
shape_values <- c(16, 17, 15, 18, 3, 7, 8, 10, 12, 13, 4, 9)
if (length(date_levels_all) > length(shape_values)) {
  stop("Too many sampling dates for the predefined shape palette. Add more shapes.")
}
shape_map_all <- setNames(shape_values[seq_along(date_levels_all)], date_levels_all)

p_pcoa_with_shoreline <- ggplot() +
  geom_polygon(
    data = hulls_all,
    aes(x = PCoA1, y = PCoA2, group = representative.of, color = representative.of),
    fill = NA, linetype = "dashed", linewidth = 1
  ) +
  scale_color_manual(values = zone_colors_all, name = "Zones") +
  new_scale_color() +
  geom_segment(
    data = scores_with_centroid_all,
    aes(x = PCoA1, y = PCoA2, xend = PCoA1_centroid, yend = PCoA2_centroid, color = depth),
    alpha = 0.6, linewidth = 1
  ) +
  geom_point(
    data = pcoa_scores_all,
    aes(PCoA1, PCoA2, color = depth, shape = date),
    size = 1.5, alpha = 0.9
  ) +
  geom_point(
    data = centroids_all,
    aes(PCoA1, PCoA2, fill = depth),
    shape = 21, color = "black", size = 3, stroke = 0.3
  ) +
  scale_color_manual(
    values = depth_colors_all,
    name = "Sample type / pelagic depth",
    labels = c(
      "shoreline" = "Shoreline",
      "0" = "Pelagic, 0 m",
      "3" = "Pelagic, 3 m",
      "9" = "Pelagic, 9 m",
      "10" = "Pelagic, 10 m",
      "11" = "Pelagic, 11 m",
      "20" = "Pelagic, 20 m",
      "30" = "Pelagic, 30 m"
    )
  ) +
  scale_fill_manual(values = depth_colors_all, guide = "none") +
  scale_shape_manual(values = shape_map_all, name = "Timepoints") +
  labs(
    x = paste0("PCoA1 (", round(pcoa1_var_all, 1), "%)"),
    y = paste0("PCoA2 (", round(pcoa2_var_all, 1), "%)")
  ) +
  theme_ord_pub

print(p_pcoa_with_shoreline)

# ──────────────────────────────────────────────
# 8) FIGURE 2: NO SHORELINE, NMDS + ENVFIT
# ──────────────────────────────────────────────
id_cols <- intersect(c("sample_id", "date", "depth"), names(meta))

meta_numlike_wc <- meta %>%
  filter(depth != "shoreline") %>%
  mutate(across(setdiff(names(.), id_cols), ~ if (is.numeric(.x)) .x else to_num(.x)))

meta_env_pool_wc <- meta_numlike_wc %>%
  distinct(date, depth, .keep_all = TRUE) %>%
  mutate(sample_label = paste(date, depth, sep = "_"))

env_candidates_wc <- meta_env_pool_wc %>% select(where(is.numeric))

drop_these <- intersect(
  c("depth_m", "Depth_m", "Depth [m]", "Depth", "DepthBin", "Time", "Batt_V", "battery"),
  names(env_candidates_wc)
)

env_candidates_wc <- env_candidates_wc %>% select(-any_of(drop_these))

env_keep_wc <- names(env_candidates_wc)[
  sapply(env_candidates_wc, function(v){
    vv <- v[is.finite(v)]
    length(vv) >= MIN_N_ENVFIT && sd(vv) > 0
  })
]

cat("\nEnv vars tested for no-shoreline envfit:\n")
print(env_keep_wc)

scores_env_wc <- scores_wc %>%
  left_join(
    meta_env_pool_wc %>%
      select(sample_label, any_of(env_keep_wc)) %>%
      distinct(),
    by = "sample_label"
  )

envfit_results_wc <- lapply(env_keep_wc, function(vv){
  dat_v <- scores_env_wc %>%
    select(NMDS1, NMDS2, all_of(vv)) %>%
    mutate(v = zscore(.data[[vv]])) %>%
    filter(is.finite(NMDS1), is.finite(NMDS2), is.finite(v))
  
  if (nrow(dat_v) < MIN_N_ENVFIT) {
    return(tibble(
      variable = vv,
      p_raw = NA_real_,
      NMDS1 = NA_real_,
      NMDS2 = NA_real_,
      n = nrow(dat_v)
    ))
  }
  
  fit_v <- envfit(
    dat_v %>% select(NMDS1, NMDS2),
    dat_v %>% select(v),
    permutations = N_PERM
  )
  
  p_raw <- as.numeric(fit_v$vectors$pvals[1])
  vec <- scores(fit_v, display = "vectors") %>% as.data.frame()
  
  tibble(
    variable = vv,
    p_raw    = p_raw,
    NMDS1    = vec[1, 1],
    NMDS2    = vec[1, 2],
    n        = nrow(dat_v)
  )
})

envfit_table_wc <- bind_rows(envfit_results_wc) %>%
  mutate(
    p_BH = p.adjust(p_raw, method = "BH"),
    label = if_else(variable %in% names(pretty_lab), unname(pretty_lab[variable]), variable)
  ) %>%
  arrange(p_BH, p_raw)

cat("\n--- envfit table (no shoreline) ---\n")
print(envfit_table_wc, n = 100)

vec_plot_wc <- envfit_table_wc %>%
  filter(variable %in% nmds_display_vars) %>%
  mutate(
    support = case_when(
      is.finite(p_BH) & p_BH <= ALPHA_BH ~ "BH-significant",
      is.finite(p_raw) & p_raw <= ALPHA_RAW ~ "Raw-p only",
      TRUE ~ NA_character_
    ),
    label = case_when(
      variable %in% c("DO [mg/l]", "DO [mg/L]") ~ "DO",
      variable == "Temp. [deg C]" ~ "Temperature",
      variable == "uvp6_eq_diameter_um_mean3" ~ "particle size",
      TRUE ~ label
    )
  ) %>%
  filter(!is.na(support))

if (nrow(vec_plot_wc) > 0) {
  x_rng <- diff(range(scores_wc$NMDS1, na.rm = TRUE))
  y_rng <- diff(range(scores_wc$NMDS2, na.rm = TRUE))
  target_len <- ARROW_TARGET_FRAC * min(x_rng, y_rng)
  cur_len <- sqrt(vec_plot_wc$NMDS1^2 + vec_plot_wc$NMDS2^2)
  mult <- ifelse(max(cur_len, na.rm = TRUE) > 0,
                 target_len / max(cur_len, na.rm = TRUE), 1)
  
  vec_plot_wc <- vec_plot_wc %>%
    mutate(
      xend = NMDS1 * mult,
      yend = NMDS2 * mult,
      label_x = xend + ifelse(xend >= 0, 0.01, -0.01),
      label_y = yend + ifelse(yend >= 0, 0.01, -0.01),
      hjust_lab = ifelse(xend >= 0, 0, 1),
      vjust_lab = ifelse(yend >= 0, 0, 1)
    )
}

cat("\n--- envfit arrows retained (no shoreline) ---\n")
print(vec_plot_wc %>% select(variable, label, support, p_raw, p_BH, n))

centroids_wc <- scores_wc %>%
  group_by(depth, depth_label) %>%
  summarise(
    NMDS1 = mean(NMDS1),
    NMDS2 = mean(NMDS2),
    .groups = "drop"
  )

scores_with_centroid_wc <- scores_wc %>%
  left_join(
    centroids_wc %>% select(depth, NMDS1, NMDS2),
    by = "depth",
    suffix = c("", "_centroid")
  )

hulls_wc <- scores_wc %>%
  filter(!is.na(representative.of), representative.of != "Other") %>%
  group_by(representative.of) %>%
  slice(chull(NMDS1, NMDS2)) %>%
  ungroup()

date_levels_wc <- levels(meta_pooled_wc$date)
if (length(date_levels_wc) > length(shape_values)) {
  stop("Too many sampling dates for the predefined shape palette. Add more shapes.")
}
shape_map_wc <- setNames(shape_values[seq_along(date_levels_wc)], date_levels_wc)

p_no_shoreline_envfit <- ggplot() +
  geom_polygon(
    data = hulls_wc,
    aes(x = NMDS1, y = NMDS2, group = representative.of, color = representative.of),
    fill = NA, linetype = "dashed", linewidth = 1
  ) +
  scale_color_manual(values = zone_colors_wc, name = "Layers") +
  new_scale_color() +
  geom_segment(
    data = scores_with_centroid_wc,
    aes(x = NMDS1, y = NMDS2, xend = NMDS1_centroid, yend = NMDS2_centroid, color = depth),
    alpha = 0.6, linewidth = 0.5
  ) +
  geom_point(
    data = scores_wc,
    aes(NMDS1, NMDS2, color = depth, shape = date),
    size = 2, alpha = 0.9
  ) +
  geom_point(
    data = centroids_wc,
    aes(NMDS1, NMDS2, fill = depth),
    shape = 21, color = "black", size = 4, stroke = 1
  ) +
  scale_color_manual(
    values = depth_colors_wc,
    name = "Depths",
    labels = c(
      "0" = "0 m",
      "3" = "3 m",
      "9" = "9 m",
      "10" = "10 m",
      "11" = "11 m",
      "20" = "20 m",
      "30" = "30 m"
    )
  ) +
  scale_fill_manual(values = depth_colors_wc, guide = "none") +
  scale_shape_manual(values = shape_map_wc, name = "Timepoints") +
  {if (nrow(vec_plot_wc) > 0)
    geom_segment(
      data = vec_plot_wc %>% filter(support == "BH-significant"),
      aes(x = 0, y = 0, xend = xend, yend = yend),
      inherit.aes = FALSE,
      linewidth = 1.2,
      color = "black",
      arrow = arrow(length = unit(0.25, "cm"))
    )
  } +
  {if (nrow(vec_plot_wc) > 0)
    geom_segment(
      data = vec_plot_wc %>% filter(support == "Raw-p only"),
      aes(x = 0, y = 0, xend = xend, yend = yend),
      inherit.aes = FALSE,
      linewidth = 1.2,
      color = "grey",
      arrow = arrow(length = unit(0.25, "cm"))
    )
  } +
  {if (nrow(vec_plot_wc) > 0)
    geom_text(
      data = vec_plot_wc,
      aes(x = label_x, y = label_y, label = label),
      inherit.aes = FALSE,
      size = 3.6,
      hjust = vec_plot_wc$hjust_lab,
      vjust = vec_plot_wc$vjust_lab,
      color = ifelse(vec_plot_wc$support == "BH-significant", "black", "grey35")
    )
  } +
  labs(
    x = "NMDS1",
    y = "NMDS2"
  ) +
  theme_ord_pub

print(p_no_shoreline_envfit)

# ──────────────────────────────────────────────
# 9) Save NMDS tables
# ──────────────────────────────────────────────
write.csv(
  envfit_table_wc,
  "envfit_all_numeric_one_by_one_zscored_BH_pvalues_no_shoreline.csv",
  row.names = FALSE
)

write.csv(
  vec_plot_wc,
  "envfit_filtered_vectors_for_plot_no_shoreline.csv",
  row.names = FALSE
)

write.csv(
  pairwise_depth_wc$pairwise.tables,
  "pairwise_permanova_depth_watercolumn.csv",
  row.names = TRUE
)

write.csv(
  pairwise_layer_wc$pairwise.tables,
  "pairwise_permanova_layer_watercolumn.csv",
  row.names = TRUE
)

message("\nSaved: envfit_all_numeric_one_by_one_zscored_BH_pvalues_no_shoreline.csv")
message("Saved: envfit_filtered_vectors_for_plot_no_shoreline.csv")
message("Saved: pairwise_permanova_depth_watercolumn.csv")
message("Saved: pairwise_permanova_layer_watercolumn.csv")

# ──────────────────────────────────────────────
# 10) FIGURE 3: NO SHORELINE, PCoA + envfit
# ──────────────────────────────────────────────
pcoa_wc <- cmdscale(bray_wc, k = 2, eig = TRUE)

pcoa_scores_wc <- as.data.frame(pcoa_wc$points) %>%
  setNames(c("PCoA1", "PCoA2")) %>%
  rownames_to_column("sample_label") %>%
  left_join(meta_pooled_wc, by = "sample_label")

eig_vals <- pcoa_wc$eig
eig_pos  <- eig_vals[eig_vals > 0]
pcoa1_var <- 100 * eig_pos[1] / sum(eig_pos)
pcoa2_var <- 100 * eig_pos[2] / sum(eig_pos)

pcoa_scores_env_wc <- pcoa_scores_wc %>%
  left_join(
    meta_env_pool_wc %>%
      select(sample_label, any_of(env_keep_wc)) %>%
      distinct(),
    by = "sample_label"
  )

envfit_results_pcoa_wc <- lapply(env_keep_wc, function(vv){
  dat_v <- pcoa_scores_env_wc %>%
    select(PCoA1, PCoA2, all_of(vv)) %>%
    mutate(v = zscore(.data[[vv]])) %>%
    filter(is.finite(PCoA1), is.finite(PCoA2), is.finite(v))
  
  if (nrow(dat_v) < MIN_N_ENVFIT) {
    return(tibble(
      variable = vv,
      p_raw = NA_real_,
      PCoA1 = NA_real_,
      PCoA2 = NA_real_,
      n = nrow(dat_v)
    ))
  }
  
  fit_v <- envfit(
    dat_v %>% select(PCoA1, PCoA2),
    dat_v %>% select(v),
    permutations = N_PERM
  )
  
  p_raw <- as.numeric(fit_v$vectors$pvals[1])
  vec <- scores(fit_v, display = "vectors") %>% as.data.frame()
  
  tibble(
    variable = vv,
    p_raw    = p_raw,
    PCoA1    = vec[1, 1],
    PCoA2    = vec[1, 2],
    n        = nrow(dat_v)
  )
})

envfit_table_pcoa_wc <- bind_rows(envfit_results_pcoa_wc) %>%
  mutate(
    p_BH = p.adjust(p_raw, method = "BH"),
    label = case_when(
      variable %in% c("DO [mg/l]", "DO [mg/L]") ~ "DO",
      variable == "Chl-Flu. [ppb]" ~ "Chl-Flu.",
      variable == "Turb-M [FTU]" ~ "Turb-M",
      variable == "Temp. [deg C]" ~ "Temperature",
      variable == "Density [kg/m^3]" ~ "Density",
      variable == "uvp6_eq_diameter_um_mean3" ~ "particle size",
      TRUE ~ variable
    )
  ) %>%
  arrange(p_BH, p_raw)

cat("\n--- envfit table (PCoA, no shoreline) ---\n")
print(envfit_table_pcoa_wc, n = 100)

vec_plot_pcoa_wc <- envfit_table_pcoa_wc %>%
  filter(variable %in% pcoa_display_vars) %>%
  mutate(
    support = case_when(
      is.finite(p_BH) & p_BH <= ALPHA_BH ~ "BH-significant",
      is.finite(p_raw) & p_raw <= ALPHA_RAW ~ "Raw-p only",
      TRUE ~ NA_character_
    ),
    label = case_when(
      variable %in% c("DO [mg/l]", "DO [mg/L]") ~ "DO",
      variable == "Temp. [deg C]" ~ "Temperature",
      variable == "Density [kg/m^3]" ~ "Density",
      variable == "uvp6_eq_diameter_um_mean3" ~ "particle size",
      TRUE ~ label
    )
  ) %>%
  filter(!is.na(support))

if (nrow(vec_plot_pcoa_wc) > 0) {
  x_rng <- diff(range(pcoa_scores_wc$PCoA1, na.rm = TRUE))
  y_rng <- diff(range(pcoa_scores_wc$PCoA2, na.rm = TRUE))
  target_len <- ARROW_TARGET_FRAC * min(x_rng, y_rng)
  cur_len <- sqrt(vec_plot_pcoa_wc$PCoA1^2 + vec_plot_pcoa_wc$PCoA2^2)
  mult <- ifelse(max(cur_len, na.rm = TRUE) > 0,
                 target_len / max(cur_len, na.rm = TRUE), 1)
  
  vec_plot_pcoa_wc <- vec_plot_pcoa_wc %>%
    mutate(
      xend = PCoA1 * mult,
      yend = PCoA2 * mult,
      label_x = xend + ifelse(xend >= 0, 0.01, -0.01),
      label_y = yend + ifelse(yend >= 0, 0.01, -0.01),
      hjust_lab = ifelse(xend >= 0, 0, 1),
      vjust_lab = ifelse(yend >= 0, 0, 1)
    )
}

cat("\n--- envfit arrows retained (PCoA, no shoreline) ---\n")
print(vec_plot_pcoa_wc %>% select(variable, label, support, p_raw, p_BH, n))

centroids_pcoa_wc <- pcoa_scores_wc %>%
  group_by(depth, depth_label) %>%
  summarise(
    PCoA1 = mean(PCoA1),
    PCoA2 = mean(PCoA2),
    .groups = "drop"
  )

scores_with_centroid_pcoa_wc <- pcoa_scores_wc %>%
  left_join(
    centroids_pcoa_wc %>% select(depth, PCoA1, PCoA2),
    by = "depth",
    suffix = c("", "_centroid")
  )

hulls_pcoa_wc <- pcoa_scores_wc %>%
  filter(!is.na(representative.of), representative.of != "Other") %>%
  group_by(representative.of) %>%
  slice(chull(PCoA1, PCoA2)) %>%
  ungroup()

p_pcoa_envfit <- ggplot() +
  geom_polygon(
    data = hulls_pcoa_wc,
    aes(x = PCoA1, y = PCoA2, group = representative.of, color = representative.of),
    fill = NA, linetype = "dashed", linewidth = 1
  ) +
  scale_color_manual(values = zone_colors_wc, name = "Layers") +
  new_scale_color() +
  geom_segment(
    data = scores_with_centroid_pcoa_wc,
    aes(x = PCoA1, y = PCoA2, xend = PCoA1_centroid, yend = PCoA2_centroid, color = depth),
    alpha = 0.6, linewidth = 0.5
  ) +
  geom_point(
    data = pcoa_scores_wc,
    aes(PCoA1, PCoA2, color = depth, shape = date),
    size = 2, alpha = 0.9
  ) +
  geom_point(
    data = centroids_pcoa_wc,
    aes(PCoA1, PCoA2, fill = depth),
    shape = 21, color = "black", size = 4, stroke = 1
  ) +
  scale_color_manual(
    values = depth_colors_wc,
    name = "Depths",
    labels = c(
      "0" = "0 m",
      "3" = "3 m",
      "9" = "9 m",
      "10" = "10 m",
      "11" = "11 m",
      "20" = "20 m",
      "30" = "30 m"
    )
  ) +
  scale_fill_manual(values = depth_colors_wc, guide = "none") +
  scale_shape_manual(values = shape_map_wc, name = "Timepoints") +
  {if (nrow(vec_plot_pcoa_wc) > 0)
    geom_segment(
      data = vec_plot_pcoa_wc %>% filter(support == "BH-significant"),
      aes(x = 0, y = 0, xend = xend, yend = yend),
      inherit.aes = FALSE,
      linewidth = 0.9,
      color = "black",
      arrow = arrow(length = unit(0.25, "cm"))
    )
  } +
  {if (nrow(vec_plot_pcoa_wc) > 0)
    geom_segment(
      data = vec_plot_pcoa_wc %>% filter(support == "Raw-p only"),
      aes(x = 0, y = 0, xend = xend, yend = yend),
      inherit.aes = FALSE,
      linewidth = 1.2,
      color = "grey",
      arrow = arrow(length = unit(0.25, "cm"))
    )
  } +
  {if (nrow(vec_plot_pcoa_wc) > 0)
    geom_text(
      data = vec_plot_pcoa_wc,
      aes(x = label_x, y = label_y, label = label),
      inherit.aes = FALSE,
      size = 3.6,
      hjust = vec_plot_pcoa_wc$hjust_lab,
      vjust = vec_plot_pcoa_wc$vjust_lab,
      color = ifelse(vec_plot_pcoa_wc$support == "BH-significant", "black", "grey35")
    )
  } +
  labs(
    x = paste0("PCoA1 (", round(pcoa1_var, 1), "%)"),
    y = paste0("PCoA2 (", round(pcoa2_var, 1), "%)")
  ) +
  theme_ord_pub

print(p_pcoa_envfit)

# optional saves
write.csv(
  envfit_table_pcoa_wc,
  "envfit_all_numeric_PCoA_no_shoreline.csv",
  row.names = FALSE
)

write.csv(
  vec_plot_pcoa_wc,
  "envfit_filtered_vectors_PCoA_no_shoreline.csv",
  row.names = FALSE
)

# Optional:
# ggsave("PCoA_with_shoreline.png", p_pcoa_with_shoreline, width = 10, height = 7, dpi = 300)
# ggsave("NMDS_envfit_no_shoreline.png", p_no_shoreline_envfit, width = 10, height = 7, dpi = 300)
# ggsave("PCoA_envfit_no_shoreline.png", p_pcoa_envfit, width = 10, height = 7, dpi = 300)

# ggsave("PCoA_with_shoreline.pdf", p_pcoa_with_shoreline, width = 10, height = 7)
# ggsave("NMDS_envfit_no_shoreline.pdf", p_no_shoreline_envfit, width = 10, height = 7)
# ggsave("PCoA_envfit_no_shoreline.pdf", p_pcoa_envfit, width = 10, height = 7)