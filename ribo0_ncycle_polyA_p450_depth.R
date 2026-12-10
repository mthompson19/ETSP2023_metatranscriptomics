#!/usr/bin/env Rscript

# ============================================================
# Denitrification gene and single P450nor depth profiles
#
# Top axes:
#   1. ribo0 narG and norB
#   2. polyA P450nor transcript k137_72633822.p1
#
# Bottom axes:
#   1. Oxygen
#   2. Chlorophyll a
#
# At repeated station/depth combinations:
#   1. Sum IDs per gene within each sample.
#   2. Average the sample totals.
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(scales)
library(grid)
library(gtable)

MODE <- "separate"

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

DATA_DIR <- "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/IS_conversion"

GENE_FILE <- file.path(
  DATA_DIR,
  "gene_counts_length_IS_by_gene_tax.tsv"
)

IDS_DIR <- paste0(
  "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/",
  "hmmer_rocker_interpro_eggnog/per_gene/confirmed_by_annotation"
)

OUTPUT_DIR <- file.path(
  DATA_DIR,
  "both_p450nor_ribo0_denit"
)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------

STATIONS <- c("PS1", "PS2", "PS3", "PS5")

#DENIT_GENES <- c("narg", "nirk", "nirs", "norb", "nosz")

DENIT_GENES <- c("narg", "norb")


P450_IDS <- c("k137_72633822.p1")
RIBO_P450_ID <- "k137_2964600.p3"
P450_KEYS <- c(P450_IDS, RIBO_P450_ID)
POLYA_FILE <- "/work/mat19/ETSP23/polyA_RNA/all_polyA/gene_counts_length_polyA_IS_by_gene_tax.tsv"

P450_COLOR <- "#E41A1C"
OXYGEN_COLOR <- "#0072B2"
CHLA_COLOR <- "#009E73"

GENE_COLORS <- c(
  narg = "#332288",
  nirk = "#CC6677",
  nirs = "#882255",
  norb = "#DDCC77",
  nosz = "#8A2BE2",  # vivid blue-violet
  p450nor_sum = P450_COLOR,
  "k137_11768533.p5" = "#E41A1C",
  "k137_72633822.p1" = P450_COLOR,
  "k137_2964600.p3" = "#8A2BE2"
)

GENE_LABELS <- c(
  narg = "narG",
  nirk = "nirK",
  nirs = "nirS",
  norb = "norB",
  nosz = "nosZ",
  p450nor_sum = "P450nor: sum of two transcripts",
  "k137_11768533.p5" = "P450nor: k137_11768533.p5",
  "k137_72633822.p1" = "P450nor Exophiala xenobiotica",
  "k137_2964600.p3" = "P450nor Purpureocillium lilacinum"
)

FIGURE_WIDTH <- 18
FULL_HEIGHT <- 10
ZOOM_HEIGHT <- 9

BASE_FONT_SIZE <- 18
AXIS_TITLE_SIZE <- 19
AXIS_NUMBER_SIZE <- 14
STATION_SIZE <- 18

# ------------------------------------------------------------
# Read count table
# ------------------------------------------------------------

gene_df <- read_tsv(
  GENE_FILE,
  show_col_types = FALSE,
  name_repair = "minimal"
)

if (!"Gene" %in% names(gene_df)) {
  stop("The count table must contain a column named Gene.")
}

if (anyDuplicated(gene_df$Gene)) {
  stop(
    "Duplicate Gene IDs were found in the count table. ",
    "Resolve them before calculating abundances."
  )
}

sample_cols <- names(gene_df)[
  str_detect(names(gene_df), "^PS[1235][-.]cast")
]

if (length(sample_cols) == 0) {
  stop("No PS sample columns were found in the count table.")
}

# ------------------------------------------------------------
# Read annotation-confirmed denitrification IDs
# ------------------------------------------------------------

confirmed_calls <- bind_rows(
  lapply(DENIT_GENES, function(gene) {

    id_file <- file.path(IDS_DIR, paste0(gene, ".ids"))

    if (!file.exists(id_file)) {
      stop("Missing confirmed ID file: ", id_file)
    }

    ids <- read_lines(id_file, progress = FALSE)
    ids <- str_trim(ids)
    ids <- unique(ids[!is.na(ids) & ids != ""])

    if (length(ids) == 0) {
      stop("Confirmed ID file is empty: ", id_file)
    }

    tibble(
      Gene = ids,
      target_gene = gene
    )
  })
) |>
  distinct()

# Add exactly one ribo0 P450nor transcript. The other is read from polyA.
if (!RIBO_P450_ID %in% gene_df$Gene) stop("Ribo0 P450nor ID not found: ", RIBO_P450_ID)
confirmed_calls <- bind_rows(confirmed_calls, tibble(Gene = RIBO_P450_ID, target_gene = RIBO_P450_ID))

# Save ID matching information for quality control.
id_match_summary <- confirmed_calls |>
  mutate(found_in_count_table = Gene %in% gene_df$Gene) |>
  group_by(target_gene) |>
  summarise(
    requested_ids = n_distinct(Gene),
    matched_ids = n_distinct(Gene[found_in_count_table]),
    .groups = "drop"
  )

write_tsv(
  id_match_summary,
  file.path(OUTPUT_DIR, "gene_id_match_summary.tsv")
)

if (any(id_match_summary$matched_ids == 0)) {
  stop(
    "At least one gene has no matching IDs in the count table. ",
    "See gene_id_match_summary.tsv."
  )
}

print(id_match_summary)

# ------------------------------------------------------------
# Sum gene IDs within each sample
# ------------------------------------------------------------

selected_rows <- gene_df |>
  inner_join(confirmed_calls, by = "Gene")

sample_profiles <- selected_rows |>
  select(Gene, target_gene, all_of(sample_cols)) |>
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "sample_name",
    values_to = "raw_value",
    values_transform = list(raw_value = as.character)
  ) |>
  mutate(
    value = suppressWarnings(as.numeric(raw_value)),

    station = str_extract(
      sample_name,
      "^PS[1235]"
    ),

    depth = as.numeric(
      str_match(
        sample_name,
        regex(
          "cast[0-9]+[-._]([0-9]+)m",
          ignore_case = TRUE
        )
      )[, 2]
    )
  )

if (any(is.na(sample_profiles$value) | !is.finite(sample_profiles$value))) {
  stop(
    "Missing or nonnumeric abundance values were found among the ",
    "selected gene/sample rows. Check the input count table."
  )
}

unparsed_samples <- sample_profiles |>
  filter(is.na(station) | is.na(depth)) |>
  distinct(sample_name)

if (nrow(unparsed_samples) > 0) {
  write_tsv(
    unparsed_samples,
    file.path(OUTPUT_DIR, "unparsed_sample_names.tsv")
  )

  warning(
    nrow(unparsed_samples),
    " sample names could not be parsed. ",
    "See unparsed_sample_names.tsv."
  )
}

sample_profiles <- sample_profiles |>
  filter(
    station %in% STATIONS,
    !is.na(depth)
  ) |>
  group_by(
    target_gene,
    sample_name,
    station,
    depth
  ) |>
  summarise(
    abundance = sum(value),
    .groups = "drop"
  ) |>
  arrange(
    target_gene,
    station,
    depth,
    sample_name
  )

polya <- read_tsv(POLYA_FILE, show_col_types = FALSE, name_repair = "minimal")
if (!"Gene" %in% names(polya)) stop("polyA count table lacks Gene column")
if (anyDuplicated(polya$Gene[polya$Gene %in% P450_IDS])) stop("Duplicate selected polyA gene IDs")
missing_ids <- setdiff(P450_IDS, polya$Gene)
if (length(missing_ids)) stop("Missing polyA IDs: ", paste(missing_ids, collapse = ", "))
poly_cols <- names(polya)[str_detect(names(polya), "^PS[1235][-.]cast")]
if (!length(poly_cols)) stop("No recognizable polyA sample columns")
poly_profiles <- polya |>
  filter(Gene %in% P450_IDS) |>
  select(Gene, all_of(poly_cols)) |>
  pivot_longer(-Gene, names_to = "sample_name", values_to = "raw_value", values_transform = list(raw_value = as.character)) |>
  mutate(value = suppressWarnings(as.numeric(raw_value)),
         station = str_extract(sample_name, "^PS[1235]"),
         depth = as.numeric(str_match(sample_name, regex("cast[0-9]+[-._]([0-9]+)m", ignore_case = TRUE))[, 2]))
if (any(!is.finite(poly_profiles$value))) stop("Missing or nonnumeric polyA values")
if (any(is.na(poly_profiles$depth) | is.na(poly_profiles$station))) stop("Could not parse station/depth from one or more polyA sample names")
poly_profiles <- poly_profiles |>
  mutate(target_gene = if (MODE == "separate") Gene else "p450nor_sum") |>
  group_by(target_gene, sample_name, station, depth) |>
  summarise(abundance = sum(value), .groups = "drop")
sample_profiles <- bind_rows(sample_profiles, poly_profiles)

if (nrow(sample_profiles) == 0) {
  stop("No selected samples had recognizable station and depth names.")
}

write_tsv(
  sample_profiles,
  file.path(OUTPUT_DIR, "gene_abundance_per_sample.tsv")
)

# ------------------------------------------------------------
# Average repeated samples at the same station and depth
# ------------------------------------------------------------

depth_profiles <- sample_profiles |>
  group_by(
    target_gene,
    station,
    depth
  ) |>
  summarise(
    abundance = mean(abundance),
    n_samples = n(),
    .groups = "drop"
  ) |>
  mutate(
    station = factor(
      station,
      levels = STATIONS
    ),

    target_gene = factor(
      target_gene,
      levels = c(DENIT_GENES, P450_KEYS)
    )
  ) |>
  arrange(
    target_gene,
    station,
    depth
  )

write_tsv(
  depth_profiles,
  file.path(OUTPUT_DIR, "gene_abundance_station_depth_means.tsv")
)

# ------------------------------------------------------------
# Read oxygen and chlorophyll profiles
# ------------------------------------------------------------

read_station_profile <- function(station_name, variable_name) {

  filename <- file.path(
    DATA_DIR,
    paste0(station_name, "_", variable_name, ".csv")
  )

  if (!file.exists(filename)) {
    stop("Missing environmental profile: ", filename)
  }

  x <- read_csv(
    filename,
    show_col_types = FALSE,
    col_types = cols(.default = col_character()),
    name_repair = "unique",
    na = c("", "NA"),
    trim_ws = TRUE
  ) |>
    select(
      where(~ !all(is.na(.x) | trimws(as.character(.x)) == ""))
    )

  depth_col <- names(x)[tolower(names(x)) == "depth"]

  if (length(depth_col) != 1) {
    stop(filename, " must contain exactly one column named Depth.")
  }

  x |>
    rename(depth = all_of(depth_col)) |>
    mutate(
      depth = suppressWarnings(as.numeric(depth)),

      across(
        -depth,
        ~ suppressWarnings(parse_number(as.character(.x)))
      )
    ) |>
    pivot_longer(
      cols = -depth,
      names_to = "cast",
      values_to = "value"
    ) |>
    filter(
      !is.na(depth),
      !is.na(value),
      is.finite(value)
    ) |>
    group_by(depth) |>
    summarise(
      value = mean(value),
      .groups = "drop"
    ) |>
    mutate(
      station = factor(
        station_name,
        levels = STATIONS
      )
    ) |>
    arrange(depth)
}

oxygen_profile <- bind_rows(
  lapply(
    STATIONS,
    read_station_profile,
    variable_name = "oxygen"
  )
)

chla_profile <- bind_rows(
  lapply(
    STATIONS,
    read_station_profile,
    variable_name = "chla"
  )
)

# ------------------------------------------------------------
# Plot helper functions
# ------------------------------------------------------------

# Same power-of-ten approach as the original plotting code.
choose_divisor <- function(x) {

  x <- x[is.finite(x)]

  if (length(x) == 0 || max(x) <= 0) {
    return(
      list(
        value = 1,
        exponent = 0
      )
    )
  }

  exponent <- max(
    0,
    floor(log10(max(x))) - 1
  )

  list(
    value = 10^exponent,
    exponent = exponent
  )
}

positive_max <- function(x) {

  x <- x[is.finite(x)]

  if (length(x) == 0 || max(x) <= 0) {
    return(1)
  }

  max(x) * 1.05
}

# For the 500 m view, interpolate only when there is a measured
# point on each side of the boundary. Interpolated rows are lines only.
extend_to_boundary <- function(data, max_depth) {
  data |>
    group_by(station, target_gene) |>
    group_modify(function(.x, .y) {
      all_rows <- arrange(.x, depth)
      visible <- filter(all_rows, depth <= max_depth)
      deeper <- filter(all_rows, depth > max_depth)
      if (nrow(visible) == 0 || nrow(deeper) == 0 ||
          any(visible$depth == max_depth)) return(visible)
      shallow <- slice_tail(visible, n = 1)
      deep <- slice_head(deeper, n = 1)
      endpoint <- shallow
      endpoint$depth <- max_depth
      endpoint$abundance <- shallow$abundance +
        (deep$abundance - shallow$abundance) *
        (max_depth - shallow$depth) / (deep$depth - shallow$depth)
      bind_rows(visible, endpoint)
    }) |>
    ungroup()
}

# Move station strips above both top axes, preserving the panel alignment.
move_station_strips_to_top <- function(g) {
  strips <- which(grepl("^strip-t", g$layout$name))
  if (!length(strips)) stop("Station strips not found in plot layout.")
  old_rows <- unique(g$layout$t[strips])
  if (length(old_rows) != 1) stop("Station strips are not in a common row.")
  strip_height <- g$heights[old_rows]
  top_items <- which(grepl("^axis-t|^xlab-t", g$layout$name))
  if (!length(top_items)) stop("Top axis not found in plot layout.")
  insert_pos <- min(g$layout$t[top_items]) - 1
  g <- gtable::gtable_add_rows(g, strip_height, pos = insert_pos)
  strips <- which(grepl("^strip-t", g$layout$name))
  shifted_old_row <- unique(g$layout$t[strips])
  g$layout$t[strips] <- insert_pos + 1
  g$layout$b[strips] <- insert_pos + 1
  g$heights[shifted_old_row] <- grid::unit(0, "pt")
  g
}

# Create a separate faceted plot whose axis can be added
# to the main figure.
make_extra_axis_plot <- function(
    axis_max,
    axis_label,
    axis_color,
    position = c("top", "bottom"),
    accuracy = 0.1
) {

  position <- match.arg(position)

  p <- ggplot(
    tibble(
      station = factor(STATIONS, levels = STATIONS),
      x = 0,
      y = 0
    ),
    aes(x = x, y = y)
  ) +

    geom_blank() +

    facet_grid(
      . ~ station,
      drop = FALSE
    ) +

    scale_x_continuous(
      name = axis_label,
      position = position,
      limits = c(0, axis_max),
      breaks = breaks_pretty(n = 4),
      labels = label_number(
        accuracy = accuracy,
        trim = TRUE
      ),
      expand = expansion(mult = c(0, 0))
    ) +

    theme_classic(
      base_size = BASE_FONT_SIZE
    ) +

    theme(
      strip.text = element_blank(),
      strip.background = element_blank(),

      panel.spacing.x = unit(1, "lines"),

      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),

      axis.title.x = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = axis_color
      ),

      axis.text.x = element_text(
        size = AXIS_NUMBER_SIZE,
        color = axis_color
      ),

      axis.ticks.x = element_line(
        color = axis_color
      ),

      axis.line.x = element_line(
        color = axis_color
      ),

      plot.margin = margin(0, 12, 0, 12)
    )

  # The complete plot is converted here, after it has been built.
  ggplotGrob(p)
}

# Add an extra axis and align it with the station panels.
add_extra_axis <- function(main_grob, extra_grob, side) {

  if (!side %in% c("top", "bottom")) {
    stop("side must be 'top' or 'bottom'.")
  }

  axis_pattern <- if (side == "top") {
    "^axis-t"
  } else {
    "^axis-b"
  }

  title_name <- if (side == "top") {
    "xlab-t"
  } else {
    "xlab-b"
  }

  axis_ids <- which(
    grepl(axis_pattern, extra_grob$layout$name)
  )

  axis_ids <- axis_ids[
    order(extra_grob$layout$l[axis_ids])
  ]

  panel_ids <- which(
    grepl("^panel", main_grob$layout$name)
  )

  panel_ids <- panel_ids[
    order(main_grob$layout$l[panel_ids])
  ]

  panel_cols <- main_grob$layout$l[panel_ids]

  title_id <- which(
    extra_grob$layout$name == title_name
  )

  if (
    length(axis_ids) != length(panel_cols) ||
    length(title_id) != 1
  ) {
    stop(
      "Could not align the extra ",
      side,
      " axis with the station panels."
    )
  }

  axis_rows <- unique(
    extra_grob$layout$t[axis_ids]
  )

  if (length(axis_rows) != 1) {
    stop("Extra axis grobs do not occupy one common row.")
  }

  axis_height <- extra_grob$heights[axis_rows]

  title_height <- extra_grob$heights[
    extra_grob$layout$t[title_id]
  ]

  existing_axis <- which(
    grepl(axis_pattern, main_grob$layout$name)
  )

  existing_title <- which(
    main_grob$layout$name == title_name
  )

  if (
    length(existing_axis) == 0 ||
    length(existing_title) != 1
  ) {
    stop(
      "Could not find the existing ",
      side,
      " axis and title."
    )
  }

  if (side == "top") {

    insert_before <- min(
      c(
        main_grob$layout$t[existing_axis],
        main_grob$layout$t[existing_title]
      )
    ) - 1

    main_grob <- gtable_add_rows(
      main_grob,
      title_height,
      pos = insert_before
    )

    main_grob <- gtable_add_rows(
      main_grob,
      axis_height,
      pos = insert_before + 1
    )

    title_row <- insert_before + 1
    axis_row <- insert_before + 2

  } else {

    insert_after <- max(
      c(
        main_grob$layout$b[existing_axis],
        main_grob$layout$b[existing_title]
      )
    )

    main_grob <- gtable_add_rows(
      main_grob,
      axis_height,
      pos = insert_after
    )

    main_grob <- gtable_add_rows(
      main_grob,
      title_height,
      pos = insert_after + 1
    )

    axis_row <- insert_after + 1
    title_row <- insert_after + 2
  }

  for (i in seq_along(axis_ids)) {

    main_grob <- gtable_add_grob(
      main_grob,
      extra_grob$grobs[[axis_ids[i]]],
      t = axis_row,
      l = panel_cols[i],
      r = panel_cols[i],
      clip = "off"
    )
  }

  gtable_add_grob(
    main_grob,
    extra_grob$grobs[[title_id]],
    t = title_row,
    l = min(panel_cols),
    r = max(panel_cols),
    clip = "off"
  )
}

save_grob <- function(grob, output_stem, height) {

  png(
    filename = paste0(output_stem, ".png"),
    width = FIGURE_WIDTH,
    height = height,
    units = "in",
    res = 400,
    bg = "white"
  )

  grid.newpage()
  grid.draw(grob)
  dev.off()

  svg(
    filename = paste0(output_stem, ".svg"),
    width = FIGURE_WIDTH,
    height = height,
    bg = "white"
  )

  grid.newpage()
  grid.draw(grob)
  dev.off()
}

# ------------------------------------------------------------
# Create one four-axis depth-profile figure
# ------------------------------------------------------------

make_profile_figure <- function(
    max_depth,
    depth_breaks,
    output_stem,
    height
) {

  biological <- depth_profiles |>
    filter(
      depth >= 0,
      depth <= max_depth
    )

  line_biological <- if (max_depth == 500) {
    extend_to_boundary(depth_profiles, max_depth)
  } else biological

  denit <- biological |>
    filter(target_gene %in% DENIT_GENES)

  p450 <- biological |>
    filter(target_gene %in% P450_KEYS)

  oxygen <- oxygen_profile |>
    filter(
      depth >= 0,
      depth <= max_depth
    ) |>
    arrange(station, depth)

  chla <- chla_profile |>
    filter(
      depth >= 0,
      depth <= max_depth
    ) |>
    arrange(station, depth)

  if (nrow(denit) == 0 || nrow(p450) == 0) {
    stop(
      "No denitrification or P450nor data were found ",
      "within the requested depth range."
    )
  }

  if (nrow(oxygen) == 0 || nrow(chla) == 0) {
    stop(
      "No oxygen or chlorophyll data were found ",
      "within the requested depth range."
    )
  }

  # Separate power-of-ten multipliers for both gene axes.
  denit_divisor <- choose_divisor(denit$abundance)
  p450_divisor <- choose_divisor(p450$abundance)

  denit <- denit |>
    mutate(
      scaled_abundance = abundance / denit_divisor$value
    )

  p450 <- p450 |>
    mutate(
      scaled_abundance = abundance / p450_divisor$value
    )

  denit_max <- positive_max(line_biological$abundance[line_biological$target_gene %in% DENIT_GENES] / denit_divisor$value)
  p450_max <- positive_max(line_biological$abundance[line_biological$target_gene %in% P450_KEYS] / p450_divisor$value)
  oxygen_max <- positive_max(oxygen$value)
  chla_max <- positive_max(chla$value)

  # Transform independently scaled values to common plotting
  # coordinates. Their own axes display the original scales.
  denit <- denit |>
    mutate(
      x = scaled_abundance
    )

  p450 <- p450 |>
    mutate(
      x = scaled_abundance / p450_max * denit_max
    )

  oxygen <- oxygen |>
    mutate(
      x = value / oxygen_max * denit_max
    )

  chla <- chla |>
    mutate(
      x = value / chla_max * denit_max
    )

  biological_plot <- bind_rows(
    denit,
    p450
  ) |>
    arrange(
      station,
      target_gene,
      depth
    )

  line_plot <- line_biological |>
    mutate(x = if_else(
      target_gene %in% P450_KEYS,
      abundance / p450_divisor$value / p450_max * denit_max,
      abundance / denit_divisor$value
    )) |>
    arrange(station, target_gene, depth)

  denit_label <- as.expression(
    bquote(
      "Denitrification transcripts per mL " ~
        (10^.(denit_divisor$exponent))
    )
  )

  p450_label <- as.expression(
    bquote(
      "P450nor transcripts per mL " ~
        (10^.(p450_divisor$exponent))
    )
  )

  oxygen_label <- expression(
    "Oxygen (" * mu * "mol kg"^{-1} * ")"
  )

  chla_label <- expression(
    "Chlorophyll a (" * mu * "g L"^{-1} * ")"
  )

  main_plot <- ggplot() +

    geom_path(
      data = oxygen,
      aes(
        x = x,
        y = depth,
        group = station
      ),
      color = OXYGEN_COLOR,
      linewidth = 1
    ) +

    geom_path(
      data = chla,
      aes(
        x = x,
        y = depth,
        group = station
      ),
      color = CHLA_COLOR,
      linewidth = 1
    ) +

    geom_path(
      data = line_plot,
      aes(
        x = x,
        y = depth,
        color = target_gene,
        group = interaction(station, target_gene)
      ),
      linewidth = 1.15
    ) +

    geom_point(
      data = biological_plot,
      aes(
        x = x,
        y = depth,
        color = target_gene
      ),
      size = 2.5
    ) +

    facet_wrap(
      ~ station,
      nrow = 1,
      scales = "fixed",
      drop = FALSE
    ) +

    scale_color_manual(
      name = "Target",
      values = GENE_COLORS,
      breaks = c(DENIT_GENES, P450_KEYS),
      labels = GENE_LABELS[c(DENIT_GENES, P450_KEYS)],
      drop = FALSE
    ) +

    scale_y_reverse(
      name = "Depth (m)",
      limits = c(max_depth, 0),
      breaks = depth_breaks,
      expand = expansion(mult = c(0, 0))
    ) +

    scale_x_continuous(
      name = denit_label,
      position = "top",
      limits = c(0, denit_max),
      breaks = breaks_pretty(n = 4),

      labels = label_number(
        accuracy = 0.1,
        trim = TRUE
      ),

      expand = expansion(mult = c(0, 0)),

      sec.axis = sec_axis(
        transform = ~ . * oxygen_max / denit_max,
        name = oxygen_label,
        breaks = breaks_pretty(n = 4),

        labels = label_number(
          accuracy = 1,
          trim = TRUE
        )
      )
    ) +

    labs(
      title = "Denitrification genes and individual P450nor transcript"
    ) +

    theme_classic(
      base_size = BASE_FONT_SIZE
    ) +

    theme(
      plot.title = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        hjust = 0.5
      ),

      strip.background = element_rect(
        fill = "grey94",
        color = NA
      ),

      strip.text = element_text(
        size = STATION_SIZE,
        face = "bold",
        color = "black"
      ),

      panel.spacing.x = unit(1, "lines"),

      axis.title.y = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold"
      ),

      axis.text.y = element_text(
        size = AXIS_NUMBER_SIZE,
        color = "black"
      ),

      axis.title.x.top = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = "black"
      ),

      axis.text.x.top = element_text(
        size = AXIS_NUMBER_SIZE,
        color = "black"
      ),

      axis.title.x.bottom = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = OXYGEN_COLOR
      ),

      axis.text.x.bottom = element_text(
        size = AXIS_NUMBER_SIZE,
        color = OXYGEN_COLOR
      ),

      axis.ticks.x.bottom = element_line(
        color = OXYGEN_COLOR
      ),

      axis.line.x.bottom = element_line(
        color = OXYGEN_COLOR
      ),

      legend.position = "bottom",

      legend.title = element_text(
        size = AXIS_NUMBER_SIZE,
        face = "bold"
      ),

      legend.text = element_text(
        size = AXIS_NUMBER_SIZE
      ),

      plot.margin = margin(10, 12, 5, 12)
    )

  # Red P450nor axis above the denitrification axis.
  p450_axis <- make_extra_axis_plot(
    axis_max = p450_max,
    axis_label = p450_label,
    axis_color = P450_COLOR,
    position = "top",
    accuracy = 0.1
  )

  # Chlorophyll axis below the oxygen axis.
  chla_axis <- make_extra_axis_plot(
    axis_max = chla_max,
    axis_label = chla_label,
    axis_color = CHLA_COLOR,
    position = "bottom",
    accuracy = 0.1
  )

  combined <- ggplotGrob(main_plot)

  combined <- add_extra_axis(
    main_grob = combined,
    extra_grob = p450_axis,
    side = "top"
  )

  combined <- add_extra_axis(
    main_grob = combined,
    extra_grob = chla_axis,
    side = "bottom"
  )

  combined <- move_station_strips_to_top(combined)

  save_grob(
    grob = combined,
    output_stem = output_stem,
    height = height
  )
}

# ------------------------------------------------------------
# Make full-depth and upper-500-m figures
# ------------------------------------------------------------

make_profile_figure(
  max_depth = 4700,
  depth_breaks = seq(0, 4700, by = 1000),

  output_stem = file.path(
    OUTPUT_DIR,
    "denitrification_single_p450nor_oxygen_chla_full_depth"
  ),

  height = FULL_HEIGHT
)

make_profile_figure(
  max_depth = 500,
  depth_breaks = seq(0, 500, by = 100),

  output_stem = file.path(
    OUTPUT_DIR,
    "denitrification_single_p450nor_oxygen_chla_top500m"
  ),

  height = ZOOM_HEIGHT
)

message(
  "\nFinished. Outputs saved in: ",
  OUTPUT_DIR
)

