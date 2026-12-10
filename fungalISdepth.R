setwd("~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/RNA/Ribo0")
# ============================================================
# Total fungal ribo0 transcripts by depth and station
# Units: 10^5 total fungal transcripts per mL
#
# Input values are assumed to be transcripts per L.
# Conversion: transcripts per L / 1e8 = 10^5 transcripts per mL
# ============================================================

library(tidyverse)

# -----------------------------
# Read gene-count table
# -----------------------------
gene_counts <- read_tsv(
  "nir_gene_counts_length_IS_by_gene_tax.tsv",
  show_col_types = FALSE
)

# Identify sample columns (PS1, PS2, PS3, PS5...)
sample_columns <- names(gene_counts) %>%
  str_subset("^PS\\d+-")

# -----------------------------
# Sum all fungal genes within each sample
# -----------------------------
sample_totals <- gene_counts %>%
  select(all_of(sample_columns)) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Sample",
    values_to = "fungal_transcripts_per_L"
  ) %>%
  mutate(
    fungal_transcripts_per_L = as.numeric(fungal_transcripts_per_L)
  ) %>%
  group_by(Sample) %>%
  summarise(
    total_fungal_transcripts_per_L =
      sum(fungal_transcripts_per_L, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    # Convert transcripts per L to units of 10^5 transcripts per mL
    total_fungal_transcripts_1e5_per_mL =
      total_fungal_transcripts_per_L / 1e8,
    
    # Extract station: PS1, PS2, PS3, PS5, etc.
    Station = str_extract(Sample, "^PS\\d+"),
    
    # Extract depth from the sample name
    # Example: PS5-cast90-110m-R1_S247 becomes 110
    Depth_m = str_extract(Sample, "-\\d+m") %>%
      str_remove_all("[-m]") %>%
      as.numeric()
  )

# -----------------------------
# Average samples at the same station and depth
# Error bars = standard error
# -----------------------------
depth_summary <- sample_totals %>%
  group_by(Station, Depth_m) %>%
  summarise(
    n_reps = n(),
    mean_fungal_transcripts_1e5_per_mL =
      mean(total_fungal_transcripts_1e5_per_mL, na.rm = TRUE),
    sd_fungal_transcripts_1e5_per_mL =
      sd(total_fungal_transcripts_1e5_per_mL, na.rm = TRUE),
    se_fungal_transcripts_1e5_per_mL =
      sd_fungal_transcripts_1e5_per_mL / sqrt(n_reps),
    .groups = "drop"
  )

# Save the values used for the figure
write_csv(
  depth_summary,
  "total_fungal_ribo0_transcripts_1e5_per_mL_station_depth_summary_nir.csv"
)

# -----------------------------
# Identify lowest and highest plotted means
# -----------------------------
lowest_depth_average <- depth_summary %>%
  slice_min(
    order_by = mean_fungal_transcripts_1e5_per_mL,
    n = 1,
    with_ties = TRUE
  )

highest_depth_average <- depth_summary %>%
  slice_max(
    order_by = mean_fungal_transcripts_1e5_per_mL,
    n = 1,
    with_ties = TRUE
  )

lowest_depth_average
highest_depth_average

# -----------------------------
# Plot depth profiles
# Shallow depths at top, deep depths at bottom.
# All station panels share the same x- and y-axis scales.
# -----------------------------
fungal_ribo0_depth_plot <- ggplot(
  depth_summary,
  aes(
    x = mean_fungal_transcripts_1e5_per_mL,
    y = Depth_m
  )
) +
  geom_errorbar(
    aes(
      xmin = pmax(
        0,
        mean_fungal_transcripts_1e5_per_mL -
          se_fungal_transcripts_1e5_per_mL
      ),
      xmax = mean_fungal_transcripts_1e5_per_mL +
        se_fungal_transcripts_1e5_per_mL
    ),
    orientation = "y",
    linewidth = 0.7,
    color = "black",
    na.rm = TRUE
  ) +
  geom_path(
    linewidth = 0.8,
    color = "black"
  ) +
  geom_point(
    size = 1,
    color = "black"
  ) +
  scale_y_reverse(
    name = "Depth (m)",
    expand = expansion(mult = c(0.03, 0.03))
  ) +
  scale_x_continuous(
    name = expression(
      "Total Nir transcripts mL"^{-1}~"(10"^5*")"
    ),
    position = "top",
    limits = c(0, NA)
  ) +
  facet_wrap(
    ~Station,
    scales = "fixed",
    axes = "all",
    axis.labels = "all"
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text = element_text(face = "bold"),
    axis.title.x.top = element_text(margin = margin(b = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    panel.spacing = unit(1.2, "lines")
  )

fungal_ribo0_depth_plot

ggsave(
  "total_fungal_ribo0_transcripts_1e5_per_mL_depth_profiles_nir.png",
  fungal_ribo0_depth_plot,
  width = 5,
  height = 7,
  dpi = 300
)