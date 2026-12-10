# ============================================================
# Absolute extracellular-CAZyme transcript abundance by station
#
# Layout:
#   PS1
#   PS2
#   PS3
#   PS5
#
# One shared x-axis title and one shared legend at the bottom.
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(scales)

# ----------------------------
# 1. Files and plot settings
# ----------------------------

#DATA_DIR <- "~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/RNA/Ribo0/IS_conversion"
#setwd(DATA_DIR)

# The script first looks for the already annotated table. If it is absent, it
# recreates that table in memory from the counts and dbCAN files below.
ANNOTATED_FILE <- "gene_counts_length_IS_by_gene_tax_extracellular_CAZymes_annotated.tsv"
COUNTS_FILE <- "gene_counts_length_IS_by_gene_tax_extracellular_CAZymes.tsv"
DBCAN_FILE <- "dbcan5_ribo0_all_overview.tools2or3_noGT_extracellular_overlap_noGH72.tsv"

OUT_PNG <- "extracellular_CAZyme_absolute_transcripts_by_station.png"
OUT_SVG <- "extracellular_CAZyme_absolute_transcripts_by_station.svg"

STATIONS <- c("PS1", "PS2", "PS3", "PS5")
TRANSCRIPT_DIVISOR <- 1e7

# Fixed colors supplied in the original script.
fill_cols <- c(
  "Other" = "grey55",
  "GH7"   = "paleturquoise3",
  "GH5"   = "yellowgreen",
  "GH27"  = "deeppink4",
  "GH18"  = "darkorange3",
  "CE13"  = "darkseagreen2",
  "GH16"  = "thistle3",
  "GH31"  = "slateblue3",
  "CE2"   = "tan3",
  "GH43"  = "mediumpurple3",
  "GH54"  = "palevioletred3",
  "GH2"   = "darkorchid3",
  "CBM47" = "skyblue3",
  "GH78"  = "saddlebrown",
  "GH128" = "orchid",
  "GH1"   = "steelblue3",
  "GH33"  = "firebrick3",
  "GH79"  = "lightsteelblue1",
  "CE20"  = "khaki2",
  "GH6"   = "darkcyan",
  "GH30"  = "mediumseagreen",
  "GH55"  = "red3",
  "GH3"   = "goldenrod3",
  "GH28"  = "darkcyan"
)

# ----------------------------
# 2. Read the annotated CAZyme table
# ----------------------------

if (file.exists(ANNOTATED_FILE)) {
  raw <- read_tsv(
    ANNOTATED_FILE,
    show_col_types = FALSE,
    name_repair = "minimal"
  )
} else {
  if (!file.exists(COUNTS_FILE) || !file.exists(DBCAN_FILE)) {
    stop(
      "Could not find the annotated file or both source files. Expected:\n",
      ANNOTATED_FILE, "\n", COUNTS_FILE, "\n", DBCAN_FILE
    )
  }

  counts <- read_tsv(
    COUNTS_FILE,
    show_col_types = FALSE,
    name_repair = "minimal"
  )

  dbcan <- read_tsv(
    DBCAN_FILE,
    show_col_types = FALSE,
    name_repair = "minimal"
  )

  raw <- counts %>%
    left_join(
      dbcan %>% select(Gene.ID, Recommend.Results),
      by = c("Gene" = "Gene.ID")
    )
}

# Accommodate either Recommend.Results or Recommend Results.
recommend_candidates <- names(raw)[
  str_replace_all(tolower(names(raw)), "[ ._]", "") == "recommendresults"
]

if (length(recommend_candidates) != 1) {
  stop("Could not uniquely identify the Recommend.Results column.")
}

recommend_col <- recommend_candidates[1]

sample_cols <- names(raw)[
  str_detect(names(raw), "^PS[1235][-._]cast")
]

if (length(sample_cols) == 0) {
  stop("No PS1, PS2, PS3, or PS5 sample columns were found.")
}

# ----------------------------
# 3. Sample metadata
# ----------------------------

sample_meta <- tibble(Sample = sample_cols) %>%
  mutate(
    Station = str_extract(Sample, "^PS[1235]"),
    Cast = str_extract(Sample, "cast[0-9]+"),
    Depth_m = as.numeric(str_extract(Sample, "[0-9]+(?=m(?:[-._]|$))")),
    Replicate = str_extract(Sample, "R[12]"),
    SampleLabel = if_else(
      is.na(Replicate),
      paste0(Cast, "-", Depth_m, "m"),
      paste0(Cast, "-", Depth_m, "m-", Replicate)
    )
  ) %>%
  filter(Station %in% STATIONS, !is.na(Depth_m)) %>%
  mutate(Station = factor(Station, levels = STATIONS))

# Put deep samples first in the factor so shallow samples appear at the top of
# each horizontal bar-chart panel.
sample_order <- sample_meta %>%
  arrange(Station, desc(Depth_m), Cast, Replicate) %>%
  pull(Sample) %>%
  unique()

sample_label_lookup <- setNames(sample_meta$SampleLabel, sample_meta$Sample)

# ----------------------------
# 4. Reshape, clean CAZyme names, and sum absolute transcripts
# ----------------------------

long <- raw %>%
  transmute(
    CAZyme_raw = .data[[recommend_col]],
    across(all_of(sample_cols), ~suppressWarnings(parse_number(as.character(.x))))
  ) %>%
  mutate(
    CAZyme = as.character(CAZyme_raw),
    CAZyme = na_if(trimws(CAZyme), "-"),
    CAZyme = str_split_fixed(CAZyme, "\\|", 2)[, 1],
    CAZyme = str_replace(CAZyme, "_.*$", "")
  ) %>%
  filter(!is.na(CAZyme), CAZyme != "") %>%
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "Sample",
    values_to = "transcripts_per_mL"
  ) %>%
  left_join(sample_meta, by = "Sample") %>%
  filter(
    Station %in% STATIONS,
    !is.na(transcripts_per_mL),
    transcripts_per_mL > 0
  ) %>%
  mutate(
    # Families not represented in the requested palette are grouped as Other.
    CAZyme_group = if_else(CAZyme %in% names(fill_cols), CAZyme, "Other")
  ) %>%
  group_by(Station, Sample, SampleLabel, Depth_m, CAZyme_group) %>%
  summarise(
    transcripts_per_mL = sum(transcripts_per_mL, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Station = factor(Station, levels = STATIONS),
    Sample = factor(Sample, levels = sample_order),
    transcripts_1e5_per_mL = transcripts_per_mL / TRANSCRIPT_DIVISOR
  )

# Keep the supplied palette order, with Other displayed last.
observed_families <- unique(long$CAZyme_group)
cazyme_levels <- c(
  intersect(setdiff(names(fill_cols), "Other"), observed_families),
  if ("Other" %in% observed_families) "Other"
)

long <- long %>%
  mutate(CAZyme_group = factor(CAZyme_group, levels = cazyme_levels))

plot_colors <- fill_cols[cazyme_levels]

# Save the exact summarized values used in the plot.
write_csv(
  long %>%
    arrange(Station, Depth_m, Sample, CAZyme_group),
  "extracellular_CAZyme_absolute_transcripts_by_station_plot_data.csv"
)

# ----------------------------
# 5. Plot: one column and four station rows
# ----------------------------

p_abs <- ggplot(
  long,
  aes(x = transcripts_1e5_per_mL, y = Sample, fill = CAZyme_group)
) +
  geom_col(width = 0.82) +
  facet_wrap(
    ~Station,
    ncol = 1,
    scales = "free_y"
  ) +
  scale_y_discrete(
    labels = sample_label_lookup,
    drop = TRUE
  ) +
  scale_x_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.02)),
    breaks = breaks_pretty(n = 6),
    labels = label_number(accuracy = 1, trim = TRUE)
  ) +
  scale_fill_manual(
    values = plot_colors,
    breaks = cazyme_levels,
    drop = FALSE
  ) +
  labs(
    x = expression(
      "Extracellular-CAZyme transcripts per mL (" * 10^7 * ")"
    ),
    y = NULL,
    fill = "CAZyme family"
  ) +
  guides(
    fill = guide_legend(
      nrow = 4,
      byrow = TRUE,
      title.position = "top"
    )
  ) +
  theme_classic(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 15, face = "bold", color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.title.x = element_text(
      size = 16,
      face = "bold",
      margin = margin(t = 10)
    ),
    panel.spacing.y = grid::unit(1.0, "lines"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key.size = grid::unit(0.6, "cm"),
    plot.margin = margin(10, 12, 10, 10)
  )

print(p_abs)

# PNG
ggsave(
  OUT_PNG,
  plot = p_abs,
  width = 10,
  height = 18,
  units = "in",
  dpi = 400,
  bg = "white"
)

# SVG using base R, so svglite is not required.
grDevices::svg(
  filename = OUT_SVG,
  width = 12,
  height = 18,
  pointsize = 12,
  bg = "white"
)
print(p_abs)
grDevices::dev.off()

message("Saved: ", OUT_PNG)
message("Saved: ", OUT_SVG)

