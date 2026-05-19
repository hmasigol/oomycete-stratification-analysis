# ============================================================
# Relative abundance (Top 10 genera + Others)
# Technical replicates pooled by SUM within date × depth
#
# Figures:
# - Main: by layer
#   (Shoreline, Epilimnion, Thermocline, Hypolimnion)
#   [Shoreline on top]
#
# - Supplementary: by depth categories
#   (shoreline + surface/3/9/10/11/20/30)
#   [Shoreline on top]
#
# - Extra: by depth categories with vertical grouping lines shown
#   only for the first date facet
# ============================================================

library(tidyverse)
library(colorspace)
library(ggtext)

# ------------------------------------------------------------
# 1) File paths
# ------------------------------------------------------------
otu_path  <- "data/otu_table.tsv"
tax_path  <- "data/otu_taxonomy.tsv"
meta_path <- "data/sample_metadata.tsv"

# ------------------------------------------------------------
# 2) Load data
# ------------------------------------------------------------
Tab <- read_tsv(
  otu_path,
  col_types = cols(otu_id = col_character(), .default = col_number()),
  show_col_types = FALSE
)

Tax <- read_tsv(
  tax_path,
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
)

Meta <- read_tsv(
  meta_path,
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
)

# ------------------------------------------------------------
# 3) Helpers
# ------------------------------------------------------------
depth_to_layer <- function(depth_chr) {
  dplyr::case_when(
    depth_chr == "shoreline"           ~ "Shoreline",
    depth_chr %in% c("surface", "3")   ~ "Epilimnion",
    depth_chr %in% c("9", "10", "11")  ~ "Thermocline",
    depth_chr %in% c("20", "30")       ~ "Hypolimnion",
    TRUE                               ~ "Other"
  )
}

# Depth plot order (bottom -> top): 30 ... surface, shoreline
depth_levels <- c("30", "20", "11", "10", "9", "3", "surface", "shoreline")

# Layer plot order (bottom -> top): Hypolimnion, Thermocline, Epilimnion, Shoreline
layer_levels <- c("Hypolimnion", "Thermocline", "Epilimnion", "Shoreline")

# ------------------------------------------------------------
# 4) Tidy + join (replicate-level), standardize depth (0 -> surface)
# ------------------------------------------------------------
dat <- Tab %>%
  pivot_longer(-otu_id, names_to = "sample_id", values_to = "count") %>%
  left_join(Tax,  by = "otu_id") %>%
  left_join(Meta, by = "sample_id") %>%
  mutate(
    count = replace_na(count, 0),
    Genus = if_else(is.na(Genus) | Genus == "", "Unassigned", Genus),
    depth = as.character(depth),
    depth = if_else(depth == "0", "surface", depth),
    layer = depth_to_layer(depth)
  )

# ------------------------------------------------------------
# 5) Top 10 genera (by total reads across all replicates)
# ------------------------------------------------------------
top10_genera <- dat %>%
  group_by(Genus) %>%
  summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total_count)) %>%
  slice_head(n = 10) %>%
  pull(Genus)

# ------------------------------------------------------------
# 6) Pool technical replicates by SUM: date × depth × genus
#    Then compute relative abundance within each pooled sample
# ------------------------------------------------------------
dat_depth <- dat %>%
  mutate(Genus = if_else(Genus %in% top10_genera, Genus, "Others")) %>%
  group_by(date, depth, layer, Genus) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  group_by(date, depth) %>%
  mutate(rel_abundance = count / sum(count, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(
    depth = factor(depth, levels = depth_levels),
    layer = factor(layer, levels = c(layer_levels, "Other"))
  )

# ------------------------------------------------------------
# 7) Main data: aggregate to layer (within each date × layer)
# ------------------------------------------------------------
dat_layer <- dat_depth %>%
  filter(layer %in% layer_levels) %>%
  group_by(date, layer, Genus) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  group_by(date, layer) %>%
  mutate(rel_abundance = count / sum(count, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(layer = factor(layer, levels = layer_levels))

# ------------------------------------------------------------
# 8) Shared legend formatting (italic genera)
# ------------------------------------------------------------
make_genus_plot_var <- function(df, top_genera) {
  df %>%
    mutate(
      Genus_plot = if_else(Genus != "Others", paste0("*", Genus, "*"), "Others"),
      Genus_plot = factor(Genus_plot, levels = c(paste0("*", top_genera, "*"), "Others"))
    )
}

dat_depth_plot <- make_genus_plot_var(dat_depth, top10_genera)
dat_layer_plot <- make_genus_plot_var(dat_layer, top10_genera)

# Color palette (force "Others" to black)
pal <- qualitative_hcl(n = nlevels(dat_depth_plot$Genus_plot), palette = "Dark 3")
names(pal) <- levels(dat_depth_plot$Genus_plot)
pal["Others"] <- "black"

# ------------------------------------------------------------
# 9) Shared publication-style theme
# ------------------------------------------------------------
theme_ra_pub <- theme_classic(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 90, size = 9, vjust = 0.5, color = "black"),
    axis.text.y      = element_text(color = "black"),
    axis.title.x     = element_text(color = "black", margin = margin(t = 8)),
    axis.title.y     = element_text(color = "black", margin = margin(r = 8)),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    strip.text       = element_text(face = "plain", size = 12, color = "black"),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.4),
    legend.title     = element_text(face = "plain", color = "black"),
    legend.text      = element_markdown(size = 11, color = "black"),
    legend.key.size  = unit(0.7, "lines"),
    panel.spacing    = unit(1, "lines"),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.4),
    axis.line        = element_blank()
  )

# ------------------------------------------------------------
# 10) Main figure: by layer (Shoreline on top)
# ------------------------------------------------------------
p_layer <- ggplot(dat_layer_plot, aes(x = rel_abundance, y = layer, fill = Genus_plot)) +
  geom_col(width = 0.85, color = "black", linewidth = 0.1) +
  facet_grid(~ date, scales = "fixed", space = "fixed") +
  scale_fill_manual(values = pal) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0.25, 0.50, 0.75, 1.00),
    labels = scales::percent_format(),
    name = "Relative abundance"
  ) +
  labs(y = "Layer", fill = "Top 10 genera + Others") +
  theme_ra_pub

print(p_layer)

# ------------------------------------------------------------
# 11) Supplementary figure: by depth categories
# ------------------------------------------------------------
p_depth <- ggplot(dat_depth_plot, aes(x = rel_abundance, y = depth, fill = Genus_plot)) +
  geom_col(width = 0.85, color = "black", linewidth = 0.1) +
  facet_grid(~ date, scales = "fixed", space = "fixed") +
  scale_fill_manual(values = pal) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0.25, 0.50, 0.75, 1.00),
    labels = scales::percent_format(),
    name = "Relative abundance"
  ) +
  labs(y = "Depth category", fill = "Top 10 genera + Others") +
  theme_ra_pub

print(p_depth)

# ------------------------------------------------------------
# 12) Extra figure: depth categories with vertical grouping lines
#     shown only for the first date facet
# ------------------------------------------------------------
dat_depth_both <- dat_depth_plot %>%
  mutate(
    depth_label = factor(
      case_when(
        depth == "shoreline" ~ "shoreline",
        depth == "surface"   ~ "surface",
        depth == "3"         ~ "3",
        depth == "9"         ~ "9",
        depth == "10"        ~ "10",
        depth == "11"        ~ "11",
        depth == "20"        ~ "20",
        depth == "30"        ~ "30",
        TRUE                 ~ as.character(depth)
      ),
      levels = c("30", "20", "11", "10", "9", "3", "surface", "shoreline")
    )
  )

first_date <- sort(unique(dat_depth_both$date))[1]

seg_df <- tibble::tribble(
  ~date,       ~x,    ~xend, ~y, ~yend,
  first_date, -0.12, -0.12,  6,   7,
  first_date, -0.12, -0.10,  6,   6,
  first_date, -0.12, -0.10,  7,   7,
  first_date, -0.12, -0.12,  3,   5,
  first_date, -0.12, -0.10,  3,   3,
  first_date, -0.12, -0.10,  5,   5,
  first_date, -0.12, -0.12,  1,   2,
  first_date, -0.12, -0.10,  1,   1,
  first_date, -0.12, -0.10,  2,   2
)

# Colors for text only
col_epi    <- "#00008B"
col_thermo <- "#0000CD"
col_hypo   <- "#0000EE"
col_shore  <- "brown"

text_df <- tibble::tribble(
  ~date,       ~x,    ~y,   ~label,         ~text_col,
  first_date, -0.16,  6.5, "Epilimnion",    col_epi,
  first_date, -0.16,  4.0, "Thermocline",   col_thermo,
  first_date, -0.16,  1.5, "Hypolimnion",   col_hypo,
  first_date, -0.16,  8.0, "Shoreline",     col_shore
)

p_depth_layer_grouped <- ggplot(dat_depth_both, aes(x = rel_abundance, y = depth_label, fill = Genus_plot)) +
  geom_col(width = 0.9, color = "black", linewidth = 0.1) +
  facet_grid(~ date, scales = "fixed", space = "fixed") +
  scale_fill_manual(values = pal) +
  scale_y_discrete(labels = c(
    "30"        = paste0("<span style='color:", col_hypo, ";'>30</span>"),
    "20"        = paste0("<span style='color:", col_hypo, ";'>20</span>"),
    "11"        = paste0("<span style='color:", col_thermo, ";'>11</span>"),
    "10"        = paste0("<span style='color:", col_thermo, ";'>10</span>"),
    "9"         = paste0("<span style='color:", col_thermo, ";'>9</span>"),
    "3"         = paste0("<span style='color:", col_epi, ";'>3</span>"),
    "surface"   = paste0("<span style='color:", col_epi, ";'>surface</span>"),
    "shoreline" = paste0("<span style='color:", col_shore, ";'>shoreline</span>")
  )) +
  scale_x_continuous(
    breaks = c(0.25, 0.50, 0.75, 1.00),
    labels = scales::percent_format(),
    name = "Relative abundance",
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_cartesian(xlim = c(-0.20, 1), clip = "off") +
  labs(y = "Depth (m) and habitat category", fill = "Top 10 genera + Others") +
  theme_classic(base_size = 15) +
  theme(
    axis.text.x      = element_text(angle = 90, size = 9, vjust = 0.5, color = "black"),
    axis.text.y      = element_markdown(color = "black"),
    axis.title.x     = element_text(color = "black", margin = margin(t = 8)),
    axis.title.y     = element_text(color = "black", margin = margin(r = 8)),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    strip.text       = element_text(face = "plain", size = 12, color = "black"),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.4),
    legend.title     = element_text(face = "plain", color = "black"),
    legend.text      = element_markdown(size = 15, color = "black"),
    legend.key.size  = unit(0.7, "lines"),
    panel.spacing    = unit(1, "lines"),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.4),
    axis.line        = element_blank(),
    plot.margin      = margin(5.5, 40, 5.5, 80)
  ) +
  geom_hline(yintercept = 7.5, linetype = "dashed", linewidth = 0.4, color = "grey40") +
  geom_hline(yintercept = 5.5, linetype = "dashed", linewidth = 0.4, color = "grey40") +
  geom_hline(yintercept = 2.5, linetype = "dashed", linewidth = 0.4, color = "grey40") +
  geom_segment(
    data = seg_df,
    aes(x = x, xend = xend, y = y, yend = yend),
    inherit.aes = FALSE,
    linewidth = 0.6
  ) +
  geom_text(
    data = text_df,
    aes(x = x, y = y, label = label, color = text_col),
    inherit.aes = FALSE,
    angle = 90,
    size = 4,
    fontface = "bold",
    show.legend = FALSE
  ) +
  scale_color_identity()

print(p_depth_layer_grouped)

# ------------------------------------------------------------
# Optional saves
# ------------------------------------------------------------
# ggsave("MAIN_relative_abundance_by_layer.png", p_layer, width = 12, height = 5, dpi = 300)
# ggsave("SUPPL_relative_abundance_by_depth.png", p_depth, width = 12, height = 6, dpi = 300)
# ggsave(
#   "SUPPL_relative_abundance_by_depth_grouped_first_date_only.png",
#   p_depth_layer_grouped,
#   width = 13,
#   height = 6,
#   dpi = 300
# )