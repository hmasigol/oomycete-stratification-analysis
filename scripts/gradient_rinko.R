# ============================================================
# RINKO vertical profiles for selected dates
#
# Purpose:
# Plot vertical profiles of temperature, dissolved oxygen,
# chlorophyll fluorescence, and turbidity for 22 April 2024
# and 26 April 2024 in the upper 30 m of the water column.
#
# Input:
# - rinko data for all dates.xlsx
#
# Output:
# - depth_profiles_MAIN_RINKO_Apr22_Apr26.png
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)
library(scales)
library(grid)

# ------------------------------------------------------------
# 0) Helpers
# ------------------------------------------------------------
to_num <- function(x) {
  x <- as.character(x)
  x <- gsub("%", "", x)
  x <- gsub(",", ".", x)
  x <- gsub(" ", "", x)
  suppressWarnings(as.numeric(x))
}

short_num <- function(accuracy = 0.1) {
  scales::label_number(
    accuracy  = accuracy,
    trim      = TRUE,
    big.mark  = ",",
    scale_cut = scales::cut_short_scale()
  )
}

# sampled depths
sample_depths <- c(0, 3, 9, 10, 11, 20, 30)

# ------------------------------------------------------------
# 1) Load + filter RINKO Excel
# ------------------------------------------------------------
rinko_path <- "data/rinko data for all dates.xlsx"

result <- readxl::read_excel(rinko_path, sheet = 1) %>%
  dplyr::mutate(
    Date = as.Date(Date),
    Date_label = format(Date, "%m/%d/%Y"),
    depth_m    = to_num(`Depth [m]`),
    temp_C     = to_num(`Temp. [deg C]`),
    do_mg_L    = to_num(`DO [mg/l]`),
    chlflu_ppb = to_num(`Chl-Flu. [ppb]`),
    turb_FTU   = to_num(`Turb-M [FTU]`)
  ) %>%
  dplyr::filter(
    Date %in% as.Date(c("2024-04-22", "2024-04-26")),
    is.finite(depth_m),
    depth_m >= 0,
    depth_m <= 30
  )

# ------------------------------------------------------------
# 2) Variables
# ------------------------------------------------------------
main_vars <- c("temp_C", "do_mg_L", "chlflu_ppb", "turb_FTU")

label_map <- c(
  "temp_C"     = "Temperature (°C)",
  "do_mg_L"    = "Dissolved oxygen (mg L⁻¹)",
  "chlflu_ppb" = "Chl fluorescence (ppb)",
  "turb_FTU"   = "Turbidity (FTU)"
)

# ------------------------------------------------------------
# 3) Long format
# ------------------------------------------------------------
result_long_main <- result %>%
  dplyr::select(Date, Date_label, depth_m, dplyr::all_of(main_vars)) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(main_vars),
    names_to = "Variable",
    values_to = "Value"
  ) %>%
  dplyr::filter(is.finite(Value)) %>%
  dplyr::mutate(
    Variable_label = unname(label_map[Variable])
  )

# ------------------------------------------------------------
# 4) Plot helper
# ------------------------------------------------------------
plot_profiles <- function(df_long, ncol = 4, depth_max_plot = 30) {
  ggplot(df_long, aes(x = Value, y = depth_m, group = Date_label, color = Date_label)) +
    geom_hline(
      yintercept = sample_depths,
      linetype = "dashed",
      linewidth = 0.35,
      color = "grey70"
    ) +
    geom_path(linewidth = 0.7) +
    geom_point(size = 1.2) +
    scale_y_reverse(
      limits = c(depth_max_plot, 0),
      breaks = sample_depths,
      labels = sample_depths
    ) +
    scale_color_discrete(name = "Date") +
    facet_wrap(~Variable_label, scales = "free_x", ncol = ncol) +
    labs(x = NULL, y = "Depth (m)") +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "right",
      legend.title = element_text(face = "plain", color = "black"),
      legend.text = element_text(color = "black"),
      strip.text = element_text(size = 10, face = "bold", color = "black"),
      strip.background = element_rect(fill = "grey85", color = "black"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(0.6, "lines"),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(size = 9, color = "black"),
      axis.title.y = element_text(color = "black")
    ) +
    scale_x_continuous(
      breaks = scales::breaks_pretty(n = 4),
      labels = short_num(accuracy = 0.1)
    )
}

# ------------------------------------------------------------
# 5) Make and show plot
# ------------------------------------------------------------
p_main <- plot_profiles(result_long_main, ncol = 4, depth_max_plot = 30)

print(p_main)

ggsave(
  filename = "depth_profiles_MAIN_RINKO_Apr22_Apr26.png",
  plot = p_main,
  width = 12,
  height = 4.8,
  dpi = 300
)

# ------------------------------------------------------------
# 6) Quick check
# ------------------------------------------------------------
message("Rows used: ", nrow(result))
message("Dates plotted: ", paste(sort(unique(as.character(result$Date))), collapse = ", "))