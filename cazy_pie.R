# ============================================================
# Ribo0 extracellular-CAZyme composition by CAZyme family
#
# Each separated wedge represents one CAZyme family:
#   - wedge angle = summed absolute transcript abundance
#   - diagonally hatched side sub-slice = fungal transcripts
#   - solid remainder = non-fungal transcripts
#
# The fungal contribution is an angular portion of its family's wedge,
# so its slice area is directly proportional to its absolute abundance.
# It is shifted slightly outward to distinguish it from the remainder.
# No ggpattern or svglite package is required.
#
# Outputs:
#   ribo0_extracellular_CAZyme_fungal_partition_pie.png
#   ribo0_extracellular_CAZyme_fungal_partition_pie.svg
#   ribo0_extracellular_CAZyme_fungal_partition_pie_data.csv
#   ribo0_extracellular_CAZyme_fungal_partition_pie_relative_per_sample.png
#   ribo0_extracellular_CAZyme_fungal_partition_pie_relative_per_sample.svg
#   ribo0_extracellular_CAZyme_fungal_partition_pie_relative_per_sample_data.csv
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(scales)

# ----------------------------
# 1. File and figure settings
# ----------------------------

# Run from the directory containing the annotated ribo0 CAZyme table.
# If needed, uncomment and edit:
# DATA_DIR <- "~/path/to/ribo0/IS_conversion"
# setwd(DATA_DIR)

INFILE <- "gene_counts_length_IS_by_gene_tax_extracellular_CAZymes_annotated.tsv"

OUT_STEM <- "ribo0_extracellular_CAZyme_fungal_partition_pie"
OUT_RELATIVE_STEM <- paste0(OUT_STEM, "_relative_per_sample")

# Angular gaps separate CAZyme families. The fungal sub-slices extend slightly
# beyond the rest of the pie to create a restrained exploded-pie effect.
GAP_PROPORTION <- 0.035
FUNGAL_EXPLODE_OFFSET <- 0.055

# Fixed CAZyme-family colors from the bar chart.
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
# 2. Read and validate the table
# ----------------------------

if (!file.exists(INFILE)) {
  stop("Input file not found: ", INFILE)
}

raw <- read_tsv(
  INFILE,
  show_col_types = FALSE,
  name_repair = "minimal"
)

sample_cols <- names(raw)[
  str_detect(names(raw), "^PS[1235][-._]cast")
]

if (length(sample_cols) == 0) {
  stop("No PS1, PS2, PS3, or PS5 sample columns were found.")
}

taxonomy_candidates <- c(
  "assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
  "LCA_phylum", "LCA_class", "LCA_order", "LCA_family",
  "LCA_genus", "LCA_species"
)
taxonomy_cols <- intersect(taxonomy_candidates, names(raw))

if (length(taxonomy_cols) == 0) {
  stop("No expected taxonomy columns were found in ", INFILE)
}

# Accommodate Recommend.Results, Recommend Results, and similar punctuation.
recommend_candidates <- names(raw)[
  str_replace_all(tolower(names(raw)), "[ ._]", "") == "recommendresults"
]

if (length(recommend_candidates) != 1) {
  stop("Could not uniquely identify the Recommend.Results column.")
}

recommend_col <- recommend_candidates[1]

# ----------------------------
# 3. Classify fungal versus non-fungal genes
# ----------------------------

row_has_taxon <- function(data, taxon_name) {
  taxon_regex <- regex(
    paste0("(^|[^A-Za-z])", taxon_name, "([^A-Za-z]|$)"),
    ignore_case = TRUE
  )

  Reduce(
    `|`,
    lapply(taxonomy_cols, function(column_name) {
      str_detect(
        replace_na(as.character(data[[column_name]]), ""),
        taxon_regex
      )
    })
  )
}

raw <- raw %>%
  mutate(
    Taxonomic_group = if_else(
      row_has_taxon(raw, "Fungi"),
      "Fungal",
      "Non-fungal"
    )
  )

message("Fungal CAZyme genes: ", sum(raw$Taxonomic_group == "Fungal"))
message("Non-fungal CAZyme genes: ", sum(raw$Taxonomic_group == "Non-fungal"))

# ----------------------------
# 4. Extract CAZyme family and sum absolute expression
# ----------------------------

long <- raw %>%
  transmute(
    Taxonomic_group,
    CAZyme_annotation = as.character(.data[[recommend_col]]),
    across(
      all_of(sample_cols),
      ~suppressWarnings(parse_number(as.character(.x)))
    )
  ) %>%
  mutate(
    # Examples: GH7_e0 -> GH7; GH5_2 -> GH5; CBM47 -> CBM47.
    CAZyme = str_extract(
      CAZyme_annotation,
      regex("(GH|CE|PL|AA|CBM)[0-9]+", ignore_case = TRUE)
    ),
    CAZyme = str_to_upper(CAZyme),
    # Families absent from the established palette remain represented as Other.
    CAZyme_family = if_else(CAZyme %in% names(fill_cols), CAZyme, "Other")
  ) %>%
  filter(!is.na(CAZyme), CAZyme != "") %>%
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "Sample",
    values_to = "transcripts_per_mL"
  ) %>%
  filter(
    !is.na(transcripts_per_mL),
    transcripts_per_mL > 0
  )

if (nrow(long) == 0) {
  stop("No positive extracellular-CAZyme transcript values were found.")
}

# Summing across all samples gives the total absolute transcript signal used
# to set the wedge sizes. Taking a mean instead would produce identical wedge
# proportions because every family is evaluated over the same sample columns.
family_taxon <- long %>%
  group_by(CAZyme_family, Taxonomic_group) %>%
  summarise(
    absolute_transcripts = sum(transcripts_per_mL, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  complete(
    CAZyme_family,
    Taxonomic_group = c("Fungal", "Non-fungal"),
    fill = list(absolute_transcripts = 0)
  )

family_summary <- family_taxon %>%
  pivot_wider(
    names_from = Taxonomic_group,
    values_from = absolute_transcripts,
    values_fill = 0
  ) %>%
  rename(
    fungal_transcripts = Fungal,
    nonfungal_transcripts = `Non-fungal`
  ) %>%
  mutate(
    total_transcripts = fungal_transcripts + nonfungal_transcripts
  ) %>%
  filter(total_transcripts > 0) %>%
  arrange(desc(total_transcripts)) %>%
  mutate(
    total_fraction = total_transcripts / sum(total_transcripts),
    fungal_fraction = fungal_transcripts / total_transcripts,
    nonfungal_fraction = nonfungal_transcripts / total_transcripts,
    fungal_percent = 100 * fungal_fraction,
    nonfungal_percent = 100 * nonfungal_fraction
  )

if (nrow(family_summary) == 0) {
  stop("No CAZyme families remained after aggregation.")
}

# ----------------------------
# 5. Calculate family and fungal sub-slice geometry
# ----------------------------

grand_total <- sum(family_summary$total_transcripts)

family_summary <- family_summary %>%
  mutate(
    xmin = lag(cumsum(total_transcripts), default = 0),
    xmax = cumsum(total_transcripts),
    wedge_width = xmax - xmin,
    gap = wedge_width * GAP_PROPORTION,
    family_xmin = xmin + gap / 2,
    family_xmax = xmax - gap / 2,
    family_width = family_xmax - family_xmin,

    # The fungal contribution occupies one angular side of each family wedge.
    # Its angular fraction equals its fraction of that family's transcripts.
    fungal_xmin = family_xmin,
    fungal_xmax = family_xmin + family_width * fungal_fraction,
    nonfungal_xmin = fungal_xmax,
    nonfungal_xmax = family_xmax,
    xmid = (xmin + xmax) / 2,
    family_label = paste0(
      CAZyme_family,
      " (", percent(total_fraction, accuracy = 0.1), ")"
    )
  )

# Retain the original bar-chart palette order in the legend, with Other last.
observed_families <- family_summary$CAZyme_family
cazyme_levels <- c(
  intersect(setdiff(names(fill_cols), "Other"), observed_families),
  if ("Other" %in% observed_families) "Other"
)

family_summary <- family_summary %>%
  mutate(
    CAZyme_family = factor(CAZyme_family, levels = cazyme_levels)
  )

plot_colors <- fill_cols[cazyme_levels]

# Generate parallel diagonal lines clipped to a rectangular fungal sub-slice.
# coord_polar() then bends these lines with the wedge while preserving complete
# hatch coverage from the inner to the outer edge.
make_diagonal_hatch <- function(xmin, xmax, ymin, ymax, n_lines) {
  offsets <- seq(-0.92, 0.92, length.out = n_lines)

  bind_rows(lapply(offsets, function(offset) {
    # In normalized coordinates, each line follows v = u + offset.
    # Candidate points are its intersections with all four rectangle edges.
    intersections <- tibble(
      u = c(0, 1, -offset, 1 - offset),
      v = c(offset, 1 + offset, 0, 1)
    ) %>%
      filter(
        u >= 0, u <= 1,
        v >= 0, v <= 1
      ) %>%
      mutate(
        u = round(u, 12),
        v = round(v, 12)
      ) %>%
      distinct(u, v)

    if (nrow(intersections) < 2) {
      return(tibble())
    }

    endpoints <- intersections[c(1, nrow(intersections)), ]

    tibble(
      x = xmin + endpoints$u[1] * (xmax - xmin),
      y = ymin + endpoints$v[1] * (ymax - ymin),
      xend = xmin + endpoints$u[2] * (xmax - xmin),
      yend = ymin + endpoints$v[2] * (ymax - ymin)
    )
  }))
}

fungal_hatch_lines <- bind_rows(lapply(seq_len(nrow(family_summary)), function(i) {
  row_i <- family_summary[i, ]
  fungal_width <- row_i$fungal_xmax - row_i$fungal_xmin

  if (row_i$fungal_fraction <= 0 || fungal_width <= 0) {
    return(tibble())
  }

  # Hatch density increases gently with fungal abundance but stays bounded.
  # A minimum of five lines makes even narrow fungal slices identifiable.
  fungal_global_fraction <- row_i$fungal_transcripts / grand_total
  n_lines <- max(
    5,
    min(18, ceiling(5 + 65 * fungal_global_fraction))
  )

  make_diagonal_hatch(
    xmin = row_i$fungal_xmin,
    xmax = row_i$fungal_xmax,
    ymin = FUNGAL_EXPLODE_OFFSET,
    ymax = 1 + FUNGAL_EXPLODE_OFFSET,
    n_lines = n_lines
  )
}))

# Save exact values used to draw the figure.
write_csv(
  family_summary %>%
    transmute(
      CAZyme_family = as.character(CAZyme_family),
      total_absolute_transcripts = total_transcripts,
      fungal_absolute_transcripts = fungal_transcripts,
      nonfungal_absolute_transcripts = nonfungal_transcripts,
      total_percent = 100 * total_fraction,
      fungal_percent_within_family = fungal_percent,
      nonfungal_percent_within_family = nonfungal_percent
    ),
  paste0(OUT_STEM, "_data.csv")
)

# ----------------------------
# 6. Draw the radial pie with hatched fungal side sub-slices
# ----------------------------

p <- ggplot() +
  # Solid non-fungal remainder of each family wedge.
  geom_rect(
    data = family_summary %>% filter(nonfungal_fraction > 0),
    aes(
      xmin = nonfungal_xmin,
      xmax = nonfungal_xmax,
      ymin = 0,
      ymax = 1,
      fill = CAZyme_family
    ),
    color = "white",
    linewidth = 0.65,
    alpha = 1
  ) +
  # Fungal angular sub-slice in the same family color, shifted outward.
  geom_rect(
    data = family_summary %>% filter(fungal_fraction > 0),
    aes(
      xmin = fungal_xmin,
      xmax = fungal_xmax,
      ymin = FUNGAL_EXPLODE_OFFSET,
      ymax = 1 + FUNGAL_EXPLODE_OFFSET,
      fill = CAZyme_family
    ),
    color = "white",
    linewidth = 0.65,
    alpha = 1
  ) +
  # Diagonal black lines shade the complete fungal sub-slice without ggpattern.
  geom_segment(
    data = fungal_hatch_lines,
    aes(x = x, xend = xend, y = y, yend = yend),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.38,
    alpha = 0.72,
    lineend = "butt"
  ) +
  scale_fill_manual(
    values = plot_colors,
    breaks = cazyme_levels,
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(0, grand_total),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0, 1.13),
    expand = c(0, 0)
  ) +
  coord_polar(theta = "x", start = -pi / 2, clip = "off") +
  labs(
    title = "",
    subtitle = paste0(
      ""
    ),
    fill = "CAZyme family"
  ) +
  guides(
    fill = guide_legend(
      nrow = 4,
      byrow = TRUE,
      title.position = "top"
    )
  ) +
  theme_void(base_size = 15) +
  theme(
    plot.title = element_text(
      size = 19,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 6)
    ),
    plot.subtitle = element_text(
      size = 12,
      hjust = 0.5,
      color = "grey25",
      margin = margin(b = 10)
    ),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key.size = grid::unit(0.58, "cm"),
    plot.margin = margin(12, 18, 12, 18)
  )

print(p)

# ----------------------------
# 7. Save PNG and SVG
# ----------------------------

ggsave(
  paste0(OUT_STEM, ".png"),
  plot = p,
  width = 11,
  height = 10,
  units = "in",
  dpi = 400,
  bg = "white"
)

# Base R SVG output; svglite is not required.
grDevices::svg(
  filename = paste0(OUT_STEM, ".svg"),
  width = 11,
  height = 10,
  pointsize = 12,
  bg = "white"
)
print(p)
grDevices::dev.off()

message("Saved: ", paste0(OUT_STEM, ".png"))
message("Saved: ", paste0(OUT_STEM, ".svg"))
message("Saved: ", paste0(OUT_STEM, "_data.csv"))

# ============================================================
# 8. Mean within-sample relative composition
# ============================================================

# First sum genes within each sample, CAZyme family, and taxonomic group.
sample_family_taxon <- long %>%
  group_by(Sample, CAZyme_family, Taxonomic_group) %>%
  summarise(
    absolute_transcripts = sum(transcripts_per_mL, na.rm = TRUE),
    .groups = "drop"
  )

# Add explicit zeroes for absent family/taxonomic-group combinations. This is
# essential when averaging samples: absence in a sample must contribute 0%,
# rather than causing that sample to be omitted from a family's mean.
relative_by_sample <- sample_family_taxon %>%
  complete(
    Sample = unique(long$Sample),
    CAZyme_family = unique(long$CAZyme_family),
    Taxonomic_group = c("Fungal", "Non-fungal"),
    fill = list(absolute_transcripts = 0)
  ) %>%
  group_by(Sample) %>%
  mutate(
    sample_total = sum(absolute_transcripts, na.rm = TRUE),
    relative_percent = if_else(
      sample_total > 0,
      100 * absolute_transcripts / sample_total,
      NA_real_
    )
  ) %>%
  ungroup() %>%
  filter(is.finite(relative_percent))

# Check that every included sample was normalized to 100%.
relative_sample_check <- relative_by_sample %>%
  group_by(Sample) %>%
  summarise(percent_sum = sum(relative_percent), .groups = "drop")

bad_relative_samples <- relative_sample_check %>%
  filter(abs(percent_sum - 100) > 1e-6)

if (nrow(bad_relative_samples) > 0) {
  warning(
    "Some samples did not normalize to 100%: ",
    paste(bad_relative_samples$Sample, collapse = ", ")
  )
}

# Average the within-sample percentages so each sample contributes equally,
# regardless of its total extracellular-CAZyme transcript abundance.
relative_family_taxon <- relative_by_sample %>%
  group_by(CAZyme_family, Taxonomic_group) %>%
  summarise(
    mean_relative_percent = mean(relative_percent, na.rm = TRUE),
    sd_relative_percent = sd(relative_percent, na.rm = TRUE),
    n_samples = n_distinct(Sample),
    .groups = "drop"
  )

relative_summary <- relative_family_taxon %>%
  select(CAZyme_family, Taxonomic_group, mean_relative_percent) %>%
  pivot_wider(
    names_from = Taxonomic_group,
    values_from = mean_relative_percent,
    values_fill = 0
  ) %>%
  rename(
    fungal_mean_percent = Fungal,
    nonfungal_mean_percent = `Non-fungal`
  ) %>%
  mutate(
    total_mean_percent = fungal_mean_percent + nonfungal_mean_percent
  ) %>%
  filter(total_mean_percent > 0) %>%
  arrange(desc(total_mean_percent)) %>%
  mutate(
    total_fraction = total_mean_percent / sum(total_mean_percent),
    fungal_fraction = fungal_mean_percent / total_mean_percent,
    nonfungal_fraction = nonfungal_mean_percent / total_mean_percent,
    fungal_percent_within_family = 100 * fungal_fraction,
    nonfungal_percent_within_family = 100 * nonfungal_fraction
  )

relative_grand_total <- sum(relative_summary$total_mean_percent)

# The total should remain 100% after averaging the sample-normalized values.
if (abs(relative_grand_total - 100) > 1e-6) {
  warning(
    "Mean within-sample percentages sum to ",
    signif(relative_grand_total, 8),
    "% rather than 100%."
  )
}

# Apply the same separated family-wedge and fungal side-slice geometry.
relative_summary <- relative_summary %>%
  mutate(
    xmin = lag(cumsum(total_mean_percent), default = 0),
    xmax = cumsum(total_mean_percent),
    wedge_width = xmax - xmin,
    gap = wedge_width * GAP_PROPORTION,
    family_xmin = xmin + gap / 2,
    family_xmax = xmax - gap / 2,
    family_width = family_xmax - family_xmin,
    fungal_xmin = family_xmin,
    fungal_xmax = family_xmin + family_width * fungal_fraction,
    nonfungal_xmin = fungal_xmax,
    nonfungal_xmax = family_xmax
  )

relative_observed_families <- relative_summary$CAZyme_family
relative_cazyme_levels <- c(
  intersect(
    setdiff(names(fill_cols), "Other"),
    relative_observed_families
  ),
  if ("Other" %in% relative_observed_families) "Other"
)

relative_summary <- relative_summary %>%
  mutate(
    CAZyme_family = factor(
      CAZyme_family,
      levels = relative_cazyme_levels
    )
  )

relative_plot_colors <- fill_cols[relative_cazyme_levels]

relative_hatch_lines <- bind_rows(lapply(seq_len(nrow(relative_summary)), function(i) {
  row_i <- relative_summary[i, ]
  fungal_width <- row_i$fungal_xmax - row_i$fungal_xmin

  if (row_i$fungal_fraction <= 0 || fungal_width <= 0) {
    return(tibble())
  }

  fungal_global_fraction <- row_i$fungal_mean_percent / relative_grand_total
  n_lines <- max(
    5,
    min(18, ceiling(5 + 65 * fungal_global_fraction))
  )

  make_diagonal_hatch(
    xmin = row_i$fungal_xmin,
    xmax = row_i$fungal_xmax,
    ymin = FUNGAL_EXPLODE_OFFSET,
    ymax = 1 + FUNGAL_EXPLODE_OFFSET,
    n_lines = n_lines
  )
}))

# Include variability and sample count in the relative-data export.
write_csv(
  relative_summary %>%
    mutate(CAZyme_family = as.character(CAZyme_family)) %>%
    left_join(
      relative_family_taxon %>%
        select(
          CAZyme_family,
          Taxonomic_group,
          sd_relative_percent,
          n_samples
        ) %>%
        pivot_wider(
          names_from = Taxonomic_group,
          values_from = c(sd_relative_percent, n_samples),
          values_fill = 0
        ),
      by = "CAZyme_family"
    ) %>%
    transmute(
      CAZyme_family,
      mean_total_relative_percent = total_mean_percent,
      mean_fungal_relative_percent = fungal_mean_percent,
      mean_nonfungal_relative_percent = nonfungal_mean_percent,
      fungal_percent_within_family,
      nonfungal_percent_within_family,
      fungal_sd_across_samples = sd_relative_percent_Fungal,
      nonfungal_sd_across_samples = `sd_relative_percent_Non-fungal`,
      fungal_n_samples = n_samples_Fungal,
      nonfungal_n_samples = `n_samples_Non-fungal`
    ),
  paste0(OUT_RELATIVE_STEM, "_data.csv")
)

p_relative <- ggplot() +
  geom_rect(
    data = relative_summary %>% filter(nonfungal_fraction > 0),
    aes(
      xmin = nonfungal_xmin,
      xmax = nonfungal_xmax,
      ymin = 0,
      ymax = 1,
      fill = CAZyme_family
    ),
    color = "white",
    linewidth = 0.65,
    alpha = 1
  ) +
  geom_rect(
    data = relative_summary %>% filter(fungal_fraction > 0),
    aes(
      xmin = fungal_xmin,
      xmax = fungal_xmax,
      ymin = FUNGAL_EXPLODE_OFFSET,
      ymax = 1 + FUNGAL_EXPLODE_OFFSET,
      fill = CAZyme_family
    ),
    color = "white",
    linewidth = 0.65,
    alpha = 1
  ) +
  geom_segment(
    data = relative_hatch_lines,
    aes(x = x, xend = xend, y = y, yend = yend),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.38,
    alpha = 0.72,
    lineend = "butt"
  ) +
  scale_fill_manual(
    values = relative_plot_colors,
    breaks = relative_cazyme_levels,
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(0, relative_grand_total),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0, 1.13),
    expand = c(0, 0)
  ) +
  coord_polar(theta = "x", start = -pi / 2, clip = "off") +
  labs(
    title = "",
    subtitle = paste0(
      " "
    ),
    fill = "CAZyme family"
  ) +
  guides(
    fill = guide_legend(
      nrow = 4,
      byrow = TRUE,
      title.position = "top"
    )
  ) +
  theme_void(base_size = 15) +
  theme(
    plot.title = element_text(
      size = 19,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 6)
    ),
    plot.subtitle = element_text(
      size = 12,
      hjust = 0.5,
      color = "grey25",
      margin = margin(b = 10)
    ),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key.size = grid::unit(0.58, "cm"),
    plot.margin = margin(12, 18, 12, 18)
  )

print(p_relative)

ggsave(
  paste0(OUT_RELATIVE_STEM, ".png"),
  plot = p_relative,
  width = 11,
  height = 10,
  units = "in",
  dpi = 400,
  bg = "white"
)

grDevices::svg(
  filename = paste0(OUT_RELATIVE_STEM, ".svg"),
  width = 11,
  height = 10,
  pointsize = 12,
  bg = "white"
)
print(p_relative)
grDevices::dev.off()

message("Saved: ", paste0(OUT_RELATIVE_STEM, ".png"))
message("Saved: ", paste0(OUT_RELATIVE_STEM, ".svg"))
message("Saved: ", paste0(OUT_RELATIVE_STEM, "_data.csv"))


