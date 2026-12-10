# ============================================================
# Fungal extracellular-CAZyme alluvial plots
#
# Fungal phylum -> CAZyme family -> substrate -> oxygen group
#
# Outputs:
#   1. Mean absolute transcripts per mL
#   2. Relative abundance across ALL fungal extracellular-CAZyme
#      transcript abundance in the dataset
#
# In the relative plot, oxygen-group heights reflect their
# total fungal extracellular-CAZyme transcript abundance.
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)

if (!requireNamespace("ggalluvial", quietly = TRUE)) {
  stop(
    "Install ggalluvial once with:\n",
    "install.packages(\"ggalluvial\")"
  )
}

if (!requireNamespace("ggrepel", quietly = TRUE)) {
  stop(
    "Install ggrepel once with:\n",
    "install.packages(\"ggrepel\")"
  )
}

library(ggalluvial)

# ----------------------------
# 1. Files and settings
# ----------------------------

COUNTS_FILE <- "gene_counts_length_IS_by_gene_tax_extracellular_CAZymes_annotated.tsv"

DBCAN_FILE <- "dbcan5_ribo0_all_overview.tools2or3_noGT_extracellular_overlap_noGH72.tsv"

METADATA_FILE <- "sample_metadata.csv"

ABSOLUTE_PNG <- "fungal_extracellular_CAZyme_alluvial_absolute.png"
ABSOLUTE_SVG <- "fungal_extracellular_CAZyme_alluvial_absolute.svg"

RELATIVE_PNG <- "fungal_extracellular_CAZyme_alluvial_relative.png"
RELATIVE_SVG <- "fungal_extracellular_CAZyme_alluvial_relative.svg"

PLOT_DATA_CSV <- "fungal_extracellular_CAZyme_alluvial_plot_data.csv"

OTHER_ABSOLUTE_PNG <- "fungal_Other_CAZyme_families_alluvial_absolute.png"
OTHER_ABSOLUTE_SVG <- "fungal_Other_CAZyme_families_alluvial_absolute.svg"

OTHER_RELATIVE_PNG <- "fungal_Other_CAZyme_families_alluvial_relative.png"
OTHER_RELATIVE_SVG <- "fungal_Other_CAZyme_families_alluvial_relative.svg"

OTHER_PLOT_DATA_CSV <- "fungal_Other_CAZyme_families_alluvial_plot_data.csv"

# Categories below these overall fractions are grouped as "Other".
CAZYME_COLLAPSE_THRESHOLD <- 0.02
SUBSTRATE_COLLAPSE_THRESHOLD <- 0.01

# Labels below this fraction of the plotted total are moved outside boxes.
LABEL_THRESHOLD <- 0.01

# Divide absolute values by 10^6 only for display.
ABSOLUTE_DIVISOR <- 1e6
ABSOLUTE_EXPONENT <- 6

FIGURE_WIDTH <- 20
FIGURE_HEIGHT <- 10

fungal_phylum_colors <- c(
  "Ascomycota" = "#87ceeb",
  "Chytridiomycota" = "gold2",
  "Basidiomycota" = "blue2",
  "Mucoromycota" = "purple2",
  "Zoopagomycota" = "hotpink2",
  "Blastocladiomycota" = "green2",
  "Microsporidia" = "maroon",
  "Cryptomycota" = "darkgreen",
  "Olpidiomycota" = "red2",
  "Unclassified fungal phylum" = "grey50"
)

oxygen_order <- c(
  "Surface",
  "Upper Oxycline",
  "Oxycline",
  "Interface",
  "Anoxic",
  "Lower Oxycline",
  "Deep"
)

# ----------------------------
# 2. Read and validate files
# ----------------------------

required_files <- c(COUNTS_FILE, DBCAN_FILE, METADATA_FILE)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "Missing required file(s): ",
    paste(missing_files, collapse = ", ")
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

metadata <- read_csv(
  METADATA_FILE,
  show_col_types = FALSE,
  name_repair = "unique"
)

names(metadata) <- str_remove(names(metadata), "^\\ufeff")

if (!all(c("sample_name", "Category") %in% names(metadata))) {
  stop(
    "sample_metadata.csv must contain sample_name and Category columns."
  )
}

if (!all(c("Gene.ID", "Substrate") %in% names(dbcan))) {
  stop(
    "The dbCAN table must contain Gene.ID and Substrate columns."
  )
}

if (!all(c("Gene", "LCA_phylum", "Recommend.Results") %in% names(counts))) {
  stop(
    "The annotated count table must contain Gene, LCA_phylum, and ",
    "Recommend.Results columns."
  )
}

# ----------------------------
# 3. Standardize sample names
# ----------------------------

make_sample_key <- function(x) {
  x %>%
    as.character() %>%
    str_replace_all("-", ".") %>%
    str_remove("_S[0-9]+$") %>%
    str_replace_all("\\.+", ".")
}

metadata_clean <- metadata %>%
  transmute(
    sample_name = as.character(sample_name),
    sample_key = make_sample_key(sample_name),
    Oxygen_group = trimws(as.character(Category)),
    Oxygen_group = str_replace_all(Oxygen_group, "_", " "),
    Oxygen_group = str_squish(Oxygen_group)
  ) %>%
  filter(
    !is.na(sample_key),
    !is.na(Oxygen_group),
    Oxygen_group != ""
  ) %>%
  distinct(sample_key, .keep_all = TRUE)

sample_cols <- names(counts)[
  str_detect(names(counts), "^PS[1235][-._]cast")
]

if (length(sample_cols) == 0) {
  stop("No PS1, PS2, PS3, or PS5 expression columns were found.")
}

sample_lookup <- tibble(
  Sample_column = sample_cols,
  sample_key = make_sample_key(sample_cols)
) %>%
  left_join(metadata_clean, by = "sample_key")

unmatched_samples <- sample_lookup %>%
  filter(is.na(Oxygen_group)) %>%
  pull(Sample_column)

if (length(unmatched_samples) > 0) {
  warning(
    "Samples not matched to metadata and omitted: ",
    paste(unmatched_samples, collapse = ", ")
  )
}

# ----------------------------
# 4. Keep fungal genes and annotations
# ----------------------------

taxonomy_columns <- intersect(
  c(
    "assigned_name",
    "LCA_superkingdom",
    "LCA_domain",
    "LCA_kingdom",
    "LCA_phylum",
    "LCA_class",
    "LCA_order",
    "LCA_family",
    "LCA_genus",
    "LCA_species"
  ),
  names(counts)
)

fungal_counts <- counts %>%
  mutate(
    across(
      all_of(taxonomy_columns),
      ~ replace_na(as.character(.x), "")
    )
  ) %>%
  filter(
    if_any(
      all_of(taxonomy_columns),
      ~ str_detect(
        .x,
        regex("(^|[;|, ])Fungi($|[;|, ])", ignore_case = TRUE)
      )
    )
  ) %>%
  mutate(
    Phylum = trimws(as.character(LCA_phylum)),

    Phylum = if_else(
      is.na(Phylum) | Phylum == "",
      "Unclassified fungal phylum",
      Phylum
    ),

    CAZyme = trimws(as.character(Recommend.Results)),

    CAZyme = na_if(CAZyme, "-"),

    CAZyme = str_split_fixed(CAZyme, "\\|", 2)[, 1],

    CAZyme = str_replace(CAZyme, "_.*$", "")
  ) %>%
  filter(!is.na(CAZyme), CAZyme != "")

if (nrow(fungal_counts) == 0) {
  stop("No fungal rows were identified.")
}

# Combine multiple dbCAN entries for the same gene before joining.
substrate_by_gene <- dbcan %>%
  transmute(
    Gene = trimws(as.character(Gene.ID)),

    Substrate = trimws(as.character(Substrate)),

    Substrate = if_else(
      is.na(Substrate) | Substrate == "" | Substrate == "-",
      "Unknown substrate",
      Substrate
    )
  ) %>%
  group_by(Gene) %>%
  summarise(
    Substrate = paste(unique(Substrate), collapse = "|"),
    .groups = "drop"
  )

# ----------------------------
# 5. Create long expression table
# ----------------------------

long <- fungal_counts %>%
  select(Gene, Phylum, CAZyme, all_of(sample_cols)) %>%
  mutate(
    across(
      all_of(sample_cols),
      ~ suppressWarnings(parse_number(as.character(.x)))
    )
  ) %>%
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "Sample_column",
    values_to = "transcripts_per_mL"
  ) %>%
  left_join(sample_lookup, by = "Sample_column") %>%
  left_join(substrate_by_gene, by = "Gene") %>%
  mutate(
    Substrate = replace_na(Substrate, "Unknown substrate")
  ) %>%
  filter(
    !is.na(Oxygen_group),
    !is.na(transcripts_per_mL),
    transcripts_per_mL > 0
  )

# If one gene has multiple substrate annotations, divide its transcript
# abundance evenly among those substrates so abundance is not duplicated.
long_allocated <- long %>%
  separate_rows(Substrate, sep = "\\s*[|;]\\s*") %>%
  mutate(
    Substrate = trimws(Substrate),

    Substrate = if_else(
      is.na(Substrate) | Substrate == "" | Substrate == "-",
      "Unknown substrate",
      Substrate
    )
  ) %>%
  distinct(
    Gene,
    Sample_column,
    sample_key,
    Oxygen_group,
    Phylum,
    CAZyme,
    Substrate,
    .keep_all = TRUE
  ) %>%
  group_by(Gene, Sample_column) %>%
  mutate(
    n_substrates = n_distinct(Substrate),

    allocated_transcripts_per_mL =
      transcripts_per_mL / n_substrates
  ) %>%
  ungroup()

# ----------------------------
# 6. Average abundance by oxygen group
# ----------------------------

sample_flow <- long_allocated %>%
  group_by(
    sample_key,
    Oxygen_group,
    Phylum,
    CAZyme,
    Substrate
  ) %>%
  summarise(
    transcripts_per_mL = sum(
      allocated_transcripts_per_mL,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# Include all samples in each oxygen group in the denominator.
# This means values are mean transcript abundance per sample in that group.
samples_per_group <- sample_lookup %>%
  filter(!is.na(Oxygen_group)) %>%
  distinct(sample_key, Oxygen_group) %>%
  count(Oxygen_group, name = "n_samples")

flow_df <- sample_flow %>%
  group_by(Oxygen_group, Phylum, CAZyme, Substrate) %>%
  summarise(
    summed_transcripts_per_mL = sum(
      transcripts_per_mL,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  left_join(samples_per_group, by = "Oxygen_group") %>%
  mutate(
    mean_transcripts_per_mL =
      summed_transcripts_per_mL / n_samples
  )

# ----------------------------
# 7. Collapse rare CAZyme families/substrates
# ----------------------------

collapse_rare <- function(data, column, threshold, other_label) {

  if (threshold <= 0) {
    return(data)
  }

  totals <- data %>%
    group_by(.data[[column]]) %>%
    summarise(
      weight = sum(mean_transcripts_per_mL, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      fraction = weight / sum(weight)
    )

  rare_values <- totals[[column]][
    totals$fraction < threshold
  ]

  column_symbol <- rlang::sym(column)

  data %>%
    mutate(
      !!column_symbol := if_else(
        .data[[column]] %in% rare_values,
        other_label,
        as.character(.data[[column]])
      )
    )
}

# Keep the original data for the separate Other-CAZyme figure.
flow_uncollapsed <- flow_df

cazyme_totals <- flow_uncollapsed %>%
  group_by(CAZyme) %>%
  summarise(
    weight = sum(mean_transcripts_per_mL, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    fraction = weight / sum(weight)
  )

other_cazyme_families <- cazyme_totals %>%
  filter(fraction < CAZYME_COLLAPSE_THRESHOLD) %>%
  pull(CAZyme)

message(
  "Families represented by Other CAZyme: ",
  paste(sort(other_cazyme_families), collapse = ", ")
)

# Main figure: collapse rare CAZyme families and substrates.
flow_df <- flow_uncollapsed %>%
  collapse_rare(
    column = "CAZyme",
    threshold = CAZYME_COLLAPSE_THRESHOLD,
    other_label = "Other CAZyme"
  ) %>%
  collapse_rare(
    column = "Substrate",
    threshold = SUBSTRATE_COLLAPSE_THRESHOLD,
    other_label = "Other substrate"
  ) %>%
  group_by(Phylum, CAZyme, Substrate, Oxygen_group) %>%
  summarise(
    mean_transcripts_per_mL = sum(
      mean_transcripts_per_mL,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(mean_transcripts_per_mL > 0)

# Separate plot for families grouped into Other CAZyme.
other_flow_df <- flow_uncollapsed %>%
  filter(CAZyme %in% other_cazyme_families) %>%
  collapse_rare(
    column = "Substrate",
    threshold = SUBSTRATE_COLLAPSE_THRESHOLD,
    other_label = "Other substrate"
  ) %>%
  group_by(Phylum, CAZyme, Substrate, Oxygen_group) %>%
  summarise(
    mean_transcripts_per_mL = sum(
      mean_transcripts_per_mL,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(mean_transcripts_per_mL > 0)

# ----------------------------
# 8. Calculate global relative abundance
# ----------------------------

# This is the one denominator used for relative abundance.
# It includes all fungal extracellular-CAZyme transcript abundance
# across every oxygen group.
total_extracellular_cazyme_abundance <- sum(
  flow_df$mean_transcripts_per_mL,
  na.rm = TRUE
)

add_relative_and_order <- function(data, total_abundance) {

  observed_oxygen <- unique(data$Oxygen_group)

  oxygen_levels <- c(
    intersect(oxygen_order, observed_oxygen),
    setdiff(sort(observed_oxygen), oxygen_order)
  )

  data %>%
    group_by(Oxygen_group) %>%
    mutate(
      oxygen_group_total = sum(
        mean_transcripts_per_mL,
        na.rm = TRUE
      )
    ) %>%
    ungroup() %>%
    mutate(
      # Every flow is a percentage of total fungal extracellular-CAZyme
      # abundance across all oxygen groups.
      relative_percent =
        100 * mean_transcripts_per_mL / total_abundance,

      Oxygen_group = factor(
        Oxygen_group,
        levels = oxygen_levels
      )
    )
}

flow_df <- add_relative_and_order(
  flow_df,
  total_abundance = total_extracellular_cazyme_abundance
)

# Uses the same denominator as the main plot, so this plot remains
# directly comparable to total fungal extracellular-CAZyme abundance.
other_flow_df <- add_relative_and_order(
  other_flow_df,
  total_abundance = total_extracellular_cazyme_abundance
)

write_csv(flow_df, PLOT_DATA_CSV)
write_csv(other_flow_df, OTHER_PLOT_DATA_CSV)

# ----------------------------
# 9. Complete fungal phylum palette
# ----------------------------

phylum_levels <- unique(c(
  as.character(flow_df$Phylum),
  as.character(other_flow_df$Phylum)
))

missing_phyla <- setdiff(
  phylum_levels,
  names(fungal_phylum_colors)
)

if (length(missing_phyla) > 0) {
  fallback_colors <- setNames(
    grDevices::hcl.colors(
      length(missing_phyla),
      palette = "Dark 3"
    ),
    missing_phyla
  )

  fungal_phylum_colors <- c(
    fungal_phylum_colors,
    fallback_colors
  )
}

plot_palette <- fungal_phylum_colors[phylum_levels]

# ----------------------------
# 10. Alluvial plotting function
# ----------------------------

make_alluvial_plot <- function(data, relative = FALSE) {

  plot_df <- data %>%
    mutate(
      plot_weight = if (relative) {
        # Relative abundance across ALL fungal extracellular CAZyme genes.
        relative_percent
      } else {
        # Absolute mean transcript abundance, displayed in units of 10^6.
        mean_transcripts_per_mL / ABSOLUTE_DIVISOR
      }
    ) %>%
    transmute(
      `Fungal phylum` = Phylum,
      `CAZyme family` = CAZyme,
      Substrate = Substrate,
      `Oxygen group` = Oxygen_group,
      plot_weight = plot_weight
    )

  if (!ggalluvial::is_alluvia_form(
    plot_df,
    axes = 1:4,
    silent = TRUE
  )) {
    stop("The summarized table is not in valid alluvial format.")
  }

  label_cutoff <- LABEL_THRESHOLD * sum(
    plot_df$plot_weight,
    na.rm = TRUE
  )

  if (relative) {

    y_scale <- scale_y_continuous(
      breaks = scales::breaks_pretty(n = 6),
      labels = scales::label_number(
        accuracy = 1,
        suffix = "%",
        trim = TRUE
      ),
      expand = expansion(mult = c(0.01, 0.02))
    )

    y_title <- "Relative abundance of fungal extracellular CAZyme transcripts (%)"

  } else {

    y_scale <- scale_y_continuous(
      breaks = scales::breaks_pretty(n = 5),
      labels = scales::label_number(
        accuracy = 0.1,
        trim = TRUE
      ),
      expand = expansion(mult = c(0.01, 0.02))
    )

    y_title <- as.expression(
      bquote(
        "Mean absolute transcripts per mL (" *
          10^.(ABSOLUTE_EXPONENT) *
          ")"
      )
    )
  }

  ggplot(
    plot_df,
    aes(
      axis1 = `Fungal phylum`,
      axis2 = `CAZyme family`,
      axis3 = Substrate,
      axis4 = `Oxygen group`,
      y = plot_weight
    )
  ) +
    ggalluvial::geom_alluvium(
      aes(fill = `Fungal phylum`),
      width = 0.30,
      alpha = 0.50,
      knot.pos = 0.45,
      color = NA
    ) +
    ggalluvial::geom_stratum(
      width = 0.30,
      fill = "grey95",
      color = "grey35",
      linewidth = 0.4
    ) +
    ggalluvial::stat_stratum(
      geom = "text",
      aes(
        label = ifelse(
          after_stat(count) >= label_cutoff,
          as.character(after_stat(stratum)),
          ""
        )
      ),
      size = 4,
      color = "black"
    ) +
    ggrepel::geom_text_repel(
      stat = "stratum",
      aes(
        label = ifelse(
          after_stat(count) < label_cutoff,
          as.character(after_stat(stratum)),
          ""
        )
      ),
      direction = "y",
      nudge_x = 0.18,
      hjust = 0,
      size = 3.2,
      color = "black",
      box.padding = 0.20,
      point.padding = 0.08,
      min.segment.length = 0,
      segment.color = "grey35",
      segment.linewidth = 0.35,
      max.overlaps = Inf,
      max.iter = 10000,
      seed = 123,
      show.legend = FALSE
    ) +
    scale_x_discrete(
      limits = c(
        "Fungal phylum",
        "CAZyme family",
        "Substrate",
        "Oxygen group"
      ),
      expand = c(0.12, 0.12)
    ) +
    scale_fill_manual(
      values = plot_palette,
      drop = FALSE
    ) +
    y_scale +
    labs(
      x = NULL,
      y = y_title,
      fill = "Fungal phylum"
    ) +
    theme_classic(base_size = 16) +
    theme(
      axis.text.x = element_text(
        size = 15,
        face = "bold",
        color = "black"
      ),
      axis.text.y = element_text(
        size = 12,
        color = "black"
      ),
      axis.title.y = element_text(
        size = 16,
        face = "bold"
      ),
      axis.ticks.x = element_blank(),
      legend.position = "none",
      panel.grid = element_blank(),
      plot.margin = margin(15, 100, 15, 55)
    )
}

# ----------------------------
# 11. Make plots
# ----------------------------

absolute_plot <- make_alluvial_plot(
  flow_df,
  relative = FALSE
)

relative_plot <- make_alluvial_plot(
  flow_df,
  relative = TRUE
)

other_absolute_plot <- make_alluvial_plot(
  other_flow_df,
  relative = FALSE
)

other_relative_plot <- make_alluvial_plot(
  other_flow_df,
  relative = TRUE
)

print(absolute_plot)
print(relative_plot)
print(other_absolute_plot)
print(other_relative_plot)

# ----------------------------
# 12. Save PNG and SVG files
# ----------------------------

save_png_svg <- function(plot_object, png_file, svg_file) {

  ggsave(
    png_file,
    plot = plot_object,
    width = FIGURE_WIDTH,
    height = FIGURE_HEIGHT,
    units = "in",
    dpi = 400,
    bg = "white"
  )

  grDevices::svg(
    filename = svg_file,
    width = FIGURE_WIDTH,
    height = FIGURE_HEIGHT,
    pointsize = 12,
    bg = "white"
  )

  print(plot_object)

  grDevices::dev.off()
}

save_png_svg(
  absolute_plot,
  ABSOLUTE_PNG,
  ABSOLUTE_SVG
)

save_png_svg(
  relative_plot,
  RELATIVE_PNG,
  RELATIVE_SVG
)

save_png_svg(
  other_absolute_plot,
  OTHER_ABSOLUTE_PNG,
  OTHER_ABSOLUTE_SVG
)

save_png_svg(
  other_relative_plot,
  OTHER_RELATIVE_PNG,
  OTHER_RELATIVE_SVG
)

message("Fungal genes retained: ", nrow(fungal_counts))
message("Final alluvial flows: ", nrow(flow_df))
message("Other-CAZyme alluvial flows: ", nrow(other_flow_df))

message(
  "Saved main absolute/relative PNG and SVG files, Other-CAZyme ",
  "absolute/relative PNG and SVG files, and both plotting-data CSV files."
)
