# ============================================================
# UVP6 profiles from revised wide metadata
#
# Input:
# - UVP6_metadata_revised_wide.csv
#
# Main figure:
# - outcome-averaged profiles across depth
# - 3 metrics only: Count, Particle size, Percent area
#
# Supplementary figure:
# - profiles by outcome
# - 4 metrics: Count, Total area, Particle size, Percent area
#
# Correlations:
# - vs depth for outcome-averaged metrics
# ============================================================

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

# ------------------------------------------------------------
# 0) User settings
# ------------------------------------------------------------
file_path <- "data/UVP6_metadata_revised_wide.csv"

DEPTH_MIN  <- 0
DEPTH_MAX  <- 30
COR_METHOD <- "spearman"
SAVE_PLOTS <- TRUE

# sampled depths shown as dashed reference lines
sample_depths <- c(0, 3, 9, 10, 11, 20, 30)

# ------------------------------------------------------------
# 1) Helpers
# ------------------------------------------------------------
to_num <- function(x) {
  x <- as.character(x)
  x <- gsub("%", "", x)
  x <- gsub(",", ".", x)
  x <- gsub(" ", "", x)
  suppressWarnings(as.numeric(x))
}

safe_cor <- function(x, y, method = "spearman") {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  
  if (length(x) < 3) {
    return(list(r = NA_real_, p = NA_real_, n = length(x)))
  }
  
  ct <- suppressWarnings(cor.test(x, y, method = method, exact = FALSE))
  list(r = unname(ct$estimate), p = ct$p.value, n = length(x))
}

# ------------------------------------------------------------
# 2) Read revised wide CSV
# ------------------------------------------------------------
uvp_wide <- read_csv(file_path, show_col_types = FALSE) %>%
  mutate(
    date = as.character(date),
    depth_m = to_num(depth_m)
  ) %>%
  filter(
    is.finite(depth_m),
    depth_m >= DEPTH_MIN,
    depth_m <= DEPTH_MAX
  )

date_levels <- unique(uvp_wide$date)

# ------------------------------------------------------------
# 3) Wide -> long by outcome
# ------------------------------------------------------------
uvp_long <- uvp_wide %>%
  pivot_longer(
    cols = matches("^uvp6_(count_per_L|total_area_per_L|eq_diameter_um|perc_area_pct)_(MaxEntropy|RenyiEntropy|Yen)$"),
    names_to = c("metric", "uvp6_outcome"),
    names_pattern = "^uvp6_(count_per_L|total_area_per_L|eq_diameter_um|perc_area_pct)_(MaxEntropy|RenyiEntropy|Yen)$",
    values_to = "value"
  ) %>%
  mutate(
    uvp6_outcome = factor(uvp6_outcome, levels = c("RenyiEntropy", "MaxEntropy", "Yen")),
    date = factor(date, levels = date_levels),
    metric = factor(
      metric,
      levels = c("count_per_L", "total_area_per_L", "eq_diameter_um", "perc_area_pct")
    )
  )

uvp_by_outcome <- uvp_long %>%
  pivot_wider(names_from = metric, values_from = value)

# ------------------------------------------------------------
# 4) Main figure data = average across outcomes
#    Keep only 3 metrics for main figure
# ------------------------------------------------------------
uvp_avg <- uvp_by_outcome %>%
  group_by(date, depth_m) %>%
  summarise(
    count_per_L_avg      = mean(count_per_L, na.rm = TRUE),
    eq_diameter_um_avg   = mean(eq_diameter_um, na.rm = TRUE),
    perc_area_pct_avg    = mean(perc_area_pct, na.rm = TRUE),
    total_area_per_L_avg = mean(total_area_per_L, na.rm = TRUE),
    .groups = "drop"
  )

uvp_avg_long_main <- uvp_avg %>%
  pivot_longer(
    cols = c(count_per_L_avg, eq_diameter_um_avg, perc_area_pct_avg),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric_label = recode(
      metric,
      count_per_L_avg    = "Count (particles L⁻¹)",
      eq_diameter_um_avg = "Particle size (µm)",
      perc_area_pct_avg  = "Percent area (%)"
    )
  )

# ------------------------------------------------------------
# 5) Main figure plot
# ------------------------------------------------------------
p_main_avg <- ggplot(
  uvp_avg_long_main,
  aes(x = value, y = depth_m, color = date, group = date)
) +
  geom_hline(
    yintercept = sample_depths,
    linetype = "dashed",
    linewidth = 0.35,
    color = "grey70"
  ) +
  geom_path(linewidth = 0.9) +
  geom_point(size = 1.8) +
  scale_y_reverse(
    limits = c(DEPTH_MAX, DEPTH_MIN),
    breaks = sample_depths,
    labels = sample_depths
  ) +
  facet_wrap(~ metric_label, ncol = 3, scales = "free_x") +
  labs(
    x = "Mean value",
    y = "Depth (m)",
    color = "Date",
    title = ""
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "plain", color = "black"),
    legend.text = element_text(color = "black"),
    strip.text = element_text(face = "bold", color = "black"),
    strip.background = element_rect(fill = "grey85", color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    plot.title = element_text(face = "bold")
  )

print(p_main_avg)

# ------------------------------------------------------------
# 6) Supplementary figure = by outcome
#    Keep all 4 metrics
# ------------------------------------------------------------
uvp_suppl_long <- uvp_by_outcome %>%
  select(
    date, depth_m, uvp6_outcome,
    count_per_L, total_area_per_L, eq_diameter_um, perc_area_pct
  ) %>%
  pivot_longer(
    cols = c(count_per_L, total_area_per_L, eq_diameter_um, perc_area_pct),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric_label = recode(
      metric,
      count_per_L      = "Count (particles L⁻¹)",
      total_area_per_L = "Total area (µm² L⁻¹)",
      eq_diameter_um   = "Particle size (µm)",
      perc_area_pct    = "Percent area (%)"
    )
  )

p_suppl_byOutcome <- ggplot(
  uvp_suppl_long,
  aes(x = value, y = depth_m, color = date, group = date)
) +
  geom_hline(
    yintercept = sample_depths,
    linetype = "dashed",
    linewidth = 0.35,
    color = "grey70"
  ) +
  geom_path(linewidth = 0.9) +
  geom_point(size = 1.6) +
  scale_y_reverse(
    limits = c(DEPTH_MAX, DEPTH_MIN),
    breaks = sample_depths,
    labels = sample_depths
  ) +
  facet_grid(uvp6_outcome ~ metric_label, scales = "free_x") +
  labs(
    x = "Value",
    y = "Depth (m)",
    color = "Date",
    title = ""
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "plain", color = "black"),
    legend.text = element_text(color = "black"),
    strip.text = element_text(face = "bold", color = "black"),
    strip.background = element_rect(fill = "grey85", color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    plot.title = element_text(face = "bold")
  )

print(p_suppl_byOutcome)

# ------------------------------------------------------------
# 7) Correlations vs depth (outcome-averaged)
# ------------------------------------------------------------
metrics_avg <- c(
  "count_per_L_avg",
  "eq_diameter_um_avg",
  "perc_area_pct_avg",
  "total_area_per_L_avg"
)

cor_main_avg <- bind_rows(
  lapply(metrics_avg, function(m) {
    uvp_avg %>%
      group_by(date) %>%
      summarise(
        metric = m,
        r = safe_cor(depth_m, .data[[m]], method = COR_METHOD)$r,
        p = safe_cor(depth_m, .data[[m]], method = COR_METHOD)$p,
        n = safe_cor(depth_m, .data[[m]], method = COR_METHOD)$n,
        .groups = "drop"
      )
  })
)

message("\n=== Outcome-averaged correlations vs depth ===")
print(cor_main_avg)

# ------------------------------------------------------------
# 8) Save outputs
# ------------------------------------------------------------
if (SAVE_PLOTS) {
  out_dir <- dirname(file_path)
  
  ggsave(
    file.path(out_dir, "FIG_MAIN_UVP6_3metrics_OUTCOME_AVG.png"),
    p_main_avg,
    width = 12,
    height = 4.8,
    dpi = 300
  )
  
  ggsave(
    file.path(out_dir, "FIG_SUPPL_UVP6_4metrics_byOutcome.png"),
    p_suppl_byOutcome,
    width = 14,
    height = 8,
    dpi = 300
  )
  
  write.csv(
    cor_main_avg,
    file.path(out_dir, "UVP6_cor_depth_mean_outcomeAvg_by_date.csv"),
    row.names = FALSE
  )
}

message("\nDone. Main figure saved as: FIG_MAIN_UVP6_3metrics_OUTCOME_AVG.png")