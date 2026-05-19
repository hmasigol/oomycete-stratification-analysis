# ============================================================
# TOTAL POOLED READS
# Technical replicates pooled by SUM within date × depth
#
# FIGURE:
# - Total pooled reads by LAYER + DEPTH categories in one graph
# ============================================================

library(tidyverse)
library(patchwork)

# ------------------------------------------------------------
# 1) File paths
# ------------------------------------------------------------
otu_path  <- "data/otu_table.tsv"
tax_path  <- "data/otu_taxonomy.tsv"
meta_path <- "data/sample_metadata.tsv"

# ------------------------------------------------------------
# 2) Load data
# ------------------------------------------------------------
Tab  <- read_tsv(
  otu_path,
  col_types = cols(otu_id = col_character(), .default = col_number()),
  show_col_types = FALSE
)

Tax  <- read_tsv(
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
    depth_chr == "shoreline"                  ~ "Shoreline",
    depth_chr %in% c("surface", "3")          ~ "Epilimnion",
    depth_chr %in% c("9", "10", "11")         ~ "Thermocline",
    depth_chr %in% c("20", "30")              ~ "Hypolimnion",
    TRUE                                      ~ "Other"
  )
}

depth_levels <- c("30", "20", "11", "10", "9", "3", "surface", "shoreline")
layer_levels <- c("Hypolimnion", "Thermocline", "Epilimnion", "Shoreline")

# ------------------------------------------------------------
# 4) Tidy + join metadata, standardize depth 0 -> surface
# ------------------------------------------------------------
dat <- Tab %>%
  pivot_longer(-otu_id, names_to = "sample_id", values_to = "count") %>%
  left_join(Tax,  by = "otu_id") %>%
  left_join(Meta, by = "sample_id") %>%
  mutate(
    count = replace_na(count, 0),
    depth = as.character(depth),
    depth = if_else(depth == "0", "surface", depth),
    layer = depth_to_layer(depth)
  )

# ------------------------------------------------------------
# 5) Total reads per pooled date × depth
# ------------------------------------------------------------
reads_depth <- dat %>%
  group_by(date, depth, layer) %>%
  summarise(total_reads = sum(count, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    depth = factor(depth, levels = depth_levels),
    layer = factor(layer, levels = c(layer_levels, "Other"))
  )

# ------------------------------------------------------------
# 6) Total reads per pooled date × layer
# ------------------------------------------------------------
reads_layer <- dat %>%
  filter(layer %in% layer_levels) %>%
  group_by(date, layer) %>%
  summarise(total_reads = sum(count, na.rm = TRUE), .groups = "drop") %>%
  mutate(layer = factor(layer, levels = layer_levels))

# ------------------------------------------------------------
# 7) Publication-friendly plot theme
# ------------------------------------------------------------
theme_reads <- theme_classic(base_size = 13) +
  theme(
    axis.text.x      = element_text(angle = 90, size = 9, vjust = 0.5, color = "black"),
    axis.text.y      = element_text(color = "black"),
    axis.title.x     = element_text(color = "black", margin = margin(t = 8)),
    axis.title.y     = element_text(color = "black", margin = margin(r = 8)),
    axis.ticks       = element_line(color = "black", linewidth = 0.3),
    strip.text       = element_text(face = "plain", size = 12, color = "black"),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.4),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.4),
    panel.spacing    = unit(1, "lines"),
    axis.line        = element_blank()
  )

# ------------------------------------------------------------
# 8) Panel A: total pooled reads by LAYER
# ------------------------------------------------------------
p_layer_reads <- ggplot(reads_layer, aes(x = total_reads, y = layer)) +
  geom_col(width = 0.7, fill = "grey65", color = "black", linewidth = 0.2) +
  facet_grid(~ date, scales = "free_x", space = "free_x") +
  scale_x_continuous(
    labels = scales::comma_format(),
    name = "Total pooled reads",
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(y = "Layer") +
  theme_reads

# ------------------------------------------------------------
# 9) Panel B: total pooled reads by DEPTH categories
# ------------------------------------------------------------
p_depth_reads <- ggplot(reads_depth, aes(x = total_reads, y = depth)) +
  geom_col(width = 0.7, fill = "grey65", color = "black", linewidth = 0.2) +
  facet_grid(~ date, scales = "free_x", space = "free_x") +
  scale_x_continuous(
    labels = scales::comma_format(),
    name = "Total pooled reads",
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(y = "Depth category") +
  theme_reads

# ------------------------------------------------------------
# 10) Combined graph: total pooled reads by LAYER + DEPTH
# ------------------------------------------------------------
p_reads_combined <- p_layer_reads / p_depth_reads +
  plot_annotation(tag_levels = "A") +
  plot_layout(heights = c(1, 1.3))

print(p_reads_combined)

# ------------------------------------------------------------
# Optional save
# ------------------------------------------------------------
# ggsave("SUPPL_total_reads_layer_depth_combined.png",
#        p_reads_combined, width = 12, height = 9, dpi = 300)

# ggsave("SUPPL_total_reads_layer_depth_combined.pdf",
#        p_reads_combined, width = 12, height = 9)