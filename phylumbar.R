# ============================================================
# Fungal and prokaryotic transcripts by phylum
# Absolute abundance and within-group relative abundance
#
# Outputs:
#   fungal_phyla_absolute_by_station.png/.svg
#   fungal_phyla_relative_by_station.png/.svg
#   prokaryotic_phyla_absolute_by_station.png/.svg
#   prokaryotic_phyla_relative_by_station.png/.svg
#
# Each figure has PS1, PS2, PS3, and PS5 in one column/four rows,
# one shared x-axis title, and one shared legend at the bottom.
# ============================================================

library(data.table)
library(ggplot2)
library(scales)
library(stringr)

# ----------------------------
# 1. Settings
# ----------------------------

#DATA_DIR <- "~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/RNA/Ribo0/IS_conversion"
#setwd(DATA_DIR)

INFILE <- "gene_counts_length_IS_by_gene_tax.tsv"
STATIONS <- c("PS1", "PS2", "PS3", "PS5")

# Display scaling for absolute-transcript plots. The underlying values and
# exported CSV files remain in unscaled transcripts per mL.
FUNGAL_DIVISOR <- 1e7
FUNGAL_EXPONENT <- 7
PROK_DIVISOR <- 1e8
PROK_EXPONENT <- 8

# Prokaryotic phyla whose maximum relative abundance across all samples is
# below 0.5% are combined as Other_phyla. Set this to 0 to retain every phylum.
PROK_COLLAPSE_THRESHOLD <- 0.005

# Named phylum colors from the earlier script.
phyla_colors <- c(
  "Acidobacteriota" = "lightblue2",
  "Actinomycetota" = "darkorange",
  "Bacillota" = "indianred1",
  "Bacteroidota" = "midnightblue",
  "Candidatus Heimdallarchaeota" = "purple2",
  "Chloroflexota" = "darkgreen",
  "Cyanobacteriota" = "green2",
  "Fidelibacterota" = "mediumpurple4",
  "Methanobacteriota" = "gold3",
  "Myxococcota" = "blue2",
  "Nitrososphaerota" = "sienna2",
  "Nitrospinota" = "yellow",
  "Other_phyla" = "grey8",
  "Planctomycetota" = "red3",
  "Pseudomonadota" = "deepskyblue3",
  "Spirochaetota" = "lightgreen",
  "Thermodesulfobacteriota" = "aquamarine2",
  "Thermoplasmatota" = "hotpink2",
  "Unclassified" = "grey50",
  "Verrucomicrobiota" = "maroon",
  # Fungi
  "Ascomycota" = "#87ceeb",
  "Chytridiomycota" = "gold2",
  "Basidiomycota" = "blue2",
  "Mucoromycota" = "purple2",
  "Zoopagomycota" = "hotpink2",
  "Blastocladiomycota" = "green2",
  "Microsporidia" = "maroon",
  "Cryptomycota" = "darkgreen",
  "Olpidiomycota" = "red2"
)

# ----------------------------
# 2. Read data and identify columns
# ----------------------------

if (!file.exists(INFILE)) stop("Input file not found: ", INFILE)

dt <- fread(
  INFILE,
  sep = "\t",
  header = TRUE,
  fill = TRUE,
  quote = "",
  na.strings = c("", "NA")
)

sample_cols <- grep("^PS[1235][-._]cast", names(dt), value = TRUE)
if (length(sample_cols) == 0) stop("No PS sample columns were found.")

taxonomy_candidates <- c(
  "assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
  "LCA_phylum", "LCA_class", "LCA_order", "LCA_family",
  "LCA_genus", "LCA_species"
)
taxonomy_cols <- intersect(taxonomy_candidates, names(dt))

if (length(taxonomy_cols) == 0) {
  stop("No expected taxonomy columns were found.")
}

if (!"LCA_phylum" %in% names(dt)) {
  stop("The table must contain LCA_phylum for phylum-level plots.")
}

# Convert expression columns safely to numeric.
dt[, (sample_cols) := lapply(
  .SD,
  function(x) suppressWarnings(as.numeric(as.character(x)))
), .SDcols = sample_cols]

# ----------------------------
# 3. Identify fungal and prokaryotic genes
# ----------------------------

contains_pattern <- function(pattern) {
  Reduce(
    `|`,
    lapply(taxonomy_cols, function(column_name) {
      grepl(
        pattern,
        as.character(dt[[column_name]]),
        ignore.case = TRUE,
        perl = TRUE
      )
    })
  )
}

is_fungal <- contains_pattern("(^|[;|, ])fungi($|[;|, ])")
is_bacterial <- contains_pattern("(^|[;|, ])bacteria($|[;|, ])")
is_archaeal <- contains_pattern("(^|[;|, ])archaea($|[;|, ])")

dt[, Group := "Other"]
dt[is_fungal, Group := "Fungi"]
dt[(is_bacterial | is_archaeal) & !is_fungal, Group := "Prokaryotes"]

dt[, Phylum := trimws(as.character(LCA_phylum))]
dt[is.na(Phylum) | Phylum == "", Phylum := "Unclassified"]

message("Fungal genes: ", dt[Group == "Fungi", .N])
message("Prokaryotic genes: ", dt[Group == "Prokaryotes", .N])

# ----------------------------
# 4. Sample metadata and ordering
# ----------------------------

sample_meta <- data.table(Sample = sample_cols)
sample_meta[, Station := str_extract(Sample, "^PS[1235]")]
sample_meta[, Cast := str_extract(Sample, "cast[0-9]+")]
sample_meta[, Depth_m := as.numeric(
  str_extract(Sample, "[0-9]+(?=m(?:[-._]|$))")
)]
sample_meta[, Replicate := str_extract(Sample, "R[12]")]
sample_meta[, SampleLabel := fifelse(
  is.na(Replicate),
  paste0(Cast, "-", Depth_m, "m"),
  paste0(Cast, "-", Depth_m, "m-", Replicate)
)]
sample_meta <- sample_meta[
  Station %in% STATIONS & !is.na(Depth_m)
]
sample_meta[, Station := factor(Station, levels = STATIONS)]

# Deep-to-shallow factor levels make shallow samples appear at the top of a
# horizontal ggplot bar chart.
setorder(sample_meta, Station, -Depth_m, Cast, Replicate)
sample_levels <- unique(sample_meta$Sample)
sample_label_lookup <- setNames(sample_meta$SampleLabel, sample_meta$Sample)

# ----------------------------
# 5. Aggregate genes by phylum before converting to long format
# ----------------------------

aggregate_group <- function(group_name, remove_unclassified = FALSE) {
  x <- dt[Group == group_name]

  if (remove_unclassified) {
    x <- x[tolower(Phylum) != "unclassified"]
  }

  if (nrow(x) == 0) stop("No rows found for ", group_name)

  wide <- x[
    , lapply(.SD, sum, na.rm = TRUE),
    by = Phylum,
    .SDcols = sample_cols
  ]

  long <- melt(
    wide,
    id.vars = "Phylum",
    measure.vars = sample_cols,
    variable.name = "Sample",
    value.name = "transcripts_per_mL"
  )

  long <- merge(long, sample_meta, by = "Sample", all.x = TRUE)
  long <- long[
    Station %in% STATIONS &
      !is.na(Depth_m) &
      !is.na(transcripts_per_mL)
  ]

  long
}

fungal_long <- aggregate_group("Fungi", remove_unclassified = FALSE)
prok_long <- aggregate_group("Prokaryotes", remove_unclassified = FALSE)

# ----------------------------
# 6. Collapse rare prokaryotic phyla and calculate percentages
# ----------------------------

add_relative_percent <- function(x) {
  x[, sample_total := sum(transcripts_per_mL, na.rm = TRUE), by = Sample]
  x[, relative_percent := fifelse(
    sample_total > 0,
    100 * transcripts_per_mL / sample_total,
    0
  )]
  x
}

fungal_long <- add_relative_percent(fungal_long)
prok_long <- add_relative_percent(prok_long)

if (PROK_COLLAPSE_THRESHOLD > 0) {
  prok_max <- prok_long[
    , .(max_fraction = max(relative_percent / 100, na.rm = TRUE)),
    by = Phylum
  ]

  rare_prok_phyla <- prok_max[
    is.finite(max_fraction) & max_fraction < PROK_COLLAPSE_THRESHOLD,
    Phylum
  ]

  message(
    "Prokaryotic phyla collapsed into Other_phyla: ",
    ifelse(length(rare_prok_phyla) == 0, "none", paste(rare_prok_phyla, collapse = ", "))
  )

  prok_long[Phylum %in% rare_prok_phyla, Phylum := "Other_phyla"]
  prok_long <- prok_long[
    , .(transcripts_per_mL = sum(transcripts_per_mL, na.rm = TRUE)),
    by = .(Sample, Station, Cast, Depth_m, Replicate, SampleLabel, Phylum)
  ]
  prok_long <- add_relative_percent(prok_long)
}

# Remove zero-height segments, which do not contribute to either plot.
fungal_long <- fungal_long[transcripts_per_mL > 0]
prok_long <- prok_long[transcripts_per_mL > 0]

# Save exact unscaled data used by the plots.
fwrite(fungal_long, "fungal_phylum_transcripts_and_percent_plot_data.csv")
fwrite(prok_long, "prokaryotic_phylum_transcripts_and_percent_plot_data.csv")

# ----------------------------
# 7. Color helper
# ----------------------------

make_phylum_palette <- function(phyla) {
  phyla <- unique(as.character(phyla))
  known <- phyla[phyla %in% names(phyla_colors)]
  missing <- setdiff(phyla, names(phyla_colors))

  palette <- phyla_colors[known]

  if (length(missing) > 0) {
    fallback <- setNames(
      grDevices::hcl.colors(length(missing), palette = "Dark 3"),
      missing
    )
    palette <- c(palette, fallback)
    message("Fallback colors assigned to: ", paste(missing, collapse = ", "))
  }

  palette[phyla]
}

# ----------------------------
# 8. Plotting and saving helper
# ----------------------------

save_png_svg <- function(plot_object, filename_stem, width = 10, height = 18) {
  ggsave(
    paste0(filename_stem, ".png"),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 400,
    bg = "white"
  )

  # Base R SVG output; svglite is not required.
  grDevices::svg(
    filename = paste0(filename_stem, ".svg"),
    width = width,
    height = height,
    pointsize = 12,
    bg = "white"
  )
  print(plot_object)
  grDevices::dev.off()
}

make_phylum_plot <- function(
    plot_dt,
    group_label,
    value_column,
    absolute_divisor = NULL,
    absolute_exponent = NULL,
    relative = FALSE,
    output_stem) {

  plot_df <- copy(plot_dt)
  plot_df[, Station := factor(as.character(Station), levels = STATIONS)]
  plot_df[, Sample := factor(as.character(Sample), levels = sample_levels)]

  # Put named phyla in the earlier palette order; any fallback phyla follow.
  observed <- unique(as.character(plot_df$Phylum))
  phylum_levels <- c(
    intersect(names(phyla_colors), observed),
    setdiff(sort(observed), names(phyla_colors))
  )
  plot_df[, Phylum := factor(as.character(Phylum), levels = phylum_levels)]
  palette <- make_phylum_palette(phylum_levels)

  if (relative) {
    plot_df[, plot_value := get(value_column)]
    x_scale <- scale_x_continuous(
      limits = c(0, 100),
      breaks = seq(0, 100, 20),
      labels = label_number(suffix = "%", accuracy = 1),
      expand = expansion(mult = c(0, 0))
    )
    x_title <- paste0("Relative ", tolower(group_label), " transcript abundance (%)")
  } else {
    plot_df[, plot_value := get(value_column) / absolute_divisor]
    x_scale <- scale_x_continuous(
      limits = c(0, NA),
      breaks = breaks_pretty(n = 6),
      labels = label_number(accuracy = 0.1, trim = TRUE),
      expand = expansion(mult = c(0, 0.02))
    )
    x_title <- as.expression(bquote(
      .(group_label)~"transcripts per mL (" * 10^.(absolute_exponent) * ")"
    ))
  }

  p <- ggplot(
    plot_df,
    aes(x = plot_value, y = Sample, fill = Phylum)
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
    x_scale +
    scale_fill_manual(
      values = palette,
      breaks = phylum_levels,
      drop = FALSE,
      na.value = "grey60"
    ) +
    labs(
      x = x_title,
      y = NULL,
      fill = "Phylum"
    ) +
    guides(
      fill = guide_legend(
        ncol = 5,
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
      panel.spacing.y = grid::unit(1, "lines"),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_text(size = 13, face = "bold"),
      legend.text = element_text(size = 11),
      legend.key.size = grid::unit(0.6, "cm"),
      plot.margin = margin(10, 12, 10, 10)
    )

  save_png_svg(p, output_stem)
  p
}

# ----------------------------
# 9. Create the four figures
# ----------------------------

fungal_absolute_plot <- make_phylum_plot(
  plot_dt = fungal_long,
  group_label = "Fungal",
  value_column = "transcripts_per_mL",
  absolute_divisor = FUNGAL_DIVISOR,
  absolute_exponent = FUNGAL_EXPONENT,
  relative = FALSE,
  output_stem = "fungal_phyla_absolute_by_station"
)

fungal_relative_plot <- make_phylum_plot(
  plot_dt = fungal_long,
  group_label = "Fungal",
  value_column = "relative_percent",
  relative = TRUE,
  output_stem = "fungal_phyla_relative_by_station"
)

prokaryotic_absolute_plot <- make_phylum_plot(
  plot_dt = prok_long,
  group_label = "Prokaryotic",
  value_column = "transcripts_per_mL",
  absolute_divisor = PROK_DIVISOR,
  absolute_exponent = PROK_EXPONENT,
  relative = FALSE,
  output_stem = "prokaryotic_phyla_absolute_by_station"
)

prokaryotic_relative_plot <- make_phylum_plot(
  plot_dt = prok_long,
  group_label = "Prokaryotic",
  value_column = "relative_percent",
  relative = TRUE,
  output_stem = "prokaryotic_phyla_relative_by_station"
)

print(fungal_absolute_plot)
print(fungal_relative_plot)
print(prokaryotic_absolute_plot)
print(prokaryotic_relative_plot)

message("Finished. PNG, SVG, and plotting-data CSV files were saved in: ", normalizePath(getwd()))

