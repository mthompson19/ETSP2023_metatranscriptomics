# ============================================================
# Top-500 m fungal and prokaryotic transcript depth profiles
# with transcript abundance on the TOP axis and two separate
# BOTTOM axes: oxygen closest to the panel and chlorophyll a below it.
#
# Each output contains four station panels: PS1, PS2, PS3, and PS5.
# Environmental profiles are drawn first so they appear behind the
# transcript profile.
#
# Outputs:
#   fungal_transcripts_with_oxygen_and_chla_top500m.png/.svg
#   prokaryotic_transcripts_with_oxygen_and_chla_top500m.png/.svg
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(scales)

# ----------------------------
# 1. Paths and settings
# ----------------------------

# Uncomment and edit if R is not already working in the data directory.
# DATA_DIR <- "~/OneDrive - University of South Carolina/PengLab/MTfiles/ETSP23/RNA/Ribo0/IS_conversion"
# setwd(DATA_DIR)

GENE_FILE <- "gene_counts_length_IS_by_gene_tax.tsv"
STATIONS <- c("PS1", "PS2", "PS3", "PS5")
MAX_DEPTH <- 500
DEPTH_BREAKS <- seq(0, MAX_DEPTH, by = 100)

fungal_color <- "red3"
prok_color   <- "#000000"
oxygen_color <- "#0072B2"
chla_color   <- "#009E73"

FIGURE_WIDTH <- 18
FIGURE_HEIGHT <- 7.5

# Centralized font controls for every figure label.
BASE_FONT_SIZE   <- 18
AXIS_TITLE_SIZE  <- 20
AXIS_NUMBER_SIZE <- 15
STATION_SIZE     <- 18

# ----------------------------
# 2. Read and classify genes
# ----------------------------

gene_df <- read_tsv(
  GENE_FILE,
  show_col_types = FALSE,
  name_repair = "minimal"
)

sample_cols <- names(gene_df)[
  str_detect(names(gene_df), "^PS[1235][-._]cast")
]

if (length(sample_cols) == 0) {
  stop("No PS1, PS2, PS3, or PS5 sample columns were found in ", GENE_FILE)
}

taxonomy_cols <- intersect(
  c(
    "assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
    "LCA_phylum", "LCA_class", "LCA_order", "LCA_family",
    "LCA_genus", "LCA_species"
  ),
  names(gene_df)
)

if (length(taxonomy_cols) == 0) {
  stop("No expected taxonomy columns were found in ", GENE_FILE)
}

gene_df <- gene_df %>%
  mutate(across(all_of(taxonomy_cols), ~replace_na(as.character(.x), "")))

# Match complete taxonomy words rather than substrings.
has_taxon <- function(x, taxon) {
  str_detect(
    x,
    regex(
      paste0("(^|[^A-Za-z])", taxon, "([^A-Za-z]|$)"),
      ignore_case = TRUE
    )
  )
}

fungal_rows <- gene_df %>%
  filter(if_any(all_of(taxonomy_cols), ~has_taxon(.x, "Fungi")))

prok_rows <- gene_df %>%
  filter(
    if_any(
      all_of(taxonomy_cols),
      ~has_taxon(.x, "Bacteria") | has_taxon(.x, "Archaea")
    )
  )

if (nrow(fungal_rows) == 0) {
  stop("No fungal rows were identified. Check the taxonomy labels.")
}

if (nrow(prok_rows) == 0) {
  stop("No bacterial or archaeal rows were identified. Check the taxonomy labels.")
}

# ----------------------------
# 3. Sum transcripts within samples
# ----------------------------

make_transcript_profile <- function(df, group_name) {
  df %>%
    select(all_of(sample_cols)) %>%
    mutate(across(everything(), ~suppressWarnings(parse_number(as.character(.x))))) %>%
    summarise(across(everything(), ~sum(.x, na.rm = TRUE))) %>%
    pivot_longer(
      cols = everything(),
      names_to = "sample_name",
      values_to = "transcripts_per_mL"
    ) %>%
    mutate(
      station = str_extract(sample_name, "^PS[1235]"),
      # Accepts either PS1-cast10-1000m or PS1.cast10.1000m.
      depth = as.numeric(
        str_match(
          sample_name,
          regex("cast[0-9]+[-._]([0-9]+)m", ignore_case = TRUE)
        )[, 2]
      ),
      group = group_name
    ) %>%
    filter(station %in% STATIONS, !is.na(depth)) %>%
    group_by(group, station, depth) %>%
    summarise(
      transcripts_per_mL = mean(transcripts_per_mL, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(station = factor(station, levels = STATIONS)) %>%
    arrange(station, depth)
}

fungal_profile <- make_transcript_profile(fungal_rows, "Fungal")
prok_profile   <- make_transcript_profile(prok_rows, "Prokaryotic")

# ----------------------------
# 4. Read and average environmental profiles across casts
# ----------------------------

read_station_profile <- function(station_name, variable_name) {
  filename <- paste0(station_name, "_", variable_name, ".csv")

  if (!file.exists(filename)) {
    stop("Missing file: ", filename)
  }

  x <- read_csv(
    filename,
    show_col_types = FALSE,
    col_types = cols(.default = col_character()),
    name_repair = "unique",
    na = c("", "NA"),
    trim_ws = TRUE
  ) %>%
    select(where(~!all(is.na(.x) | trimws(as.character(.x)) == "")))

  depth_col <- names(x)[tolower(names(x)) == "depth"]

  if (length(depth_col) != 1) {
    stop(filename, " must contain exactly one column named Depth.")
  }

  x %>%
    rename(depth = all_of(depth_col)) %>%
    mutate(
      depth = suppressWarnings(as.numeric(depth)),
      across(-depth, ~suppressWarnings(parse_number(as.character(.x))))
    ) %>%
    pivot_longer(
      cols = -depth,
      names_to = "cast",
      values_to = "value"
    ) %>%
    filter(!is.na(depth), !is.na(value)) %>%
    group_by(depth) %>%
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(
      station = factor(station_name, levels = STATIONS),
      variable = variable_name
    ) %>%
    arrange(depth)
}

oxygen_profile <- bind_rows(
  lapply(STATIONS, read_station_profile, variable_name = "oxygen")
)

chla_profile <- bind_rows(
  lapply(STATIONS, read_station_profile, variable_name = "chla")
)

# ----------------------------
# 5. Plot helpers
# ----------------------------

# Choose one readable power-of-ten scale for all four stations of a group.
choose_divisor <- function(x) {
  max_x <- max(x, na.rm = TRUE)

  if (!is.finite(max_x) || max_x <= 0) {
    return(list(value = 1, exponent = 0))
  }

  exponent <- max(0, floor(log10(max_x)) - 1)
  list(value = 10^exponent, exponent = exponent)
}

# Extend each transcript line to exactly MAX_DEPTH. When measurements bracket
# 500 m, the endpoint is linearly interpolated between the nearest shallower
# and deeper samples. If there is no deeper sample, the last observed value is
# carried to 500 m. This endpoint is used for the line only, not as a point.
extend_transcript_line <- function(data, max_depth) {
  station_tables <- split(data, data$station, drop = TRUE)

  extended <- lapply(station_tables, function(station_data) {
    station_data <- station_data %>% arrange(depth)
    visible_data <- station_data %>% filter(depth <= max_depth)

    if (nrow(visible_data) == 0) {
      return(visible_data)
    }

    # Do not add another row when 500 m is an actual sampling depth.
    if (any(visible_data$depth == max_depth)) {
      return(visible_data)
    }

    shallow_row <- visible_data %>%
      slice_max(depth, n = 1, with_ties = FALSE)

    deep_row <- station_data %>%
      filter(depth > max_depth) %>%
      slice_min(depth, n = 1, with_ties = FALSE)

    endpoint <- shallow_row
    endpoint$depth <- max_depth

    if (nrow(deep_row) == 1) {
      depth_fraction <-
        (max_depth - shallow_row$depth) /
        (deep_row$depth - shallow_row$depth)

      endpoint$transcripts_per_mL <-
        shallow_row$transcripts_per_mL +
        depth_fraction *
        (deep_row$transcripts_per_mL - shallow_row$transcripts_per_mL)
    }

    bind_rows(visible_data, endpoint)
  })

  bind_rows(extended) %>%
    mutate(station = factor(as.character(station), levels = STATIONS)) %>%
    arrange(station, depth)
}

# Add a second, lower bottom axis to a faceted ggplot gtable.
# The regular ggplot secondary x axis is used for oxygen. This function adds
# the chlorophyll-a axis beneath it without requiring ggpubr or patchwork.
add_lower_bottom_axis <- function(main_plot, lower_axis_plot) {
  main_grob <- ggplotGrob(main_plot)
  lower_grob <- ggplotGrob(lower_axis_plot)

  lower_axis_ids <- which(grepl("^axis-b", lower_grob$layout$name))
  lower_axis_ids <- lower_axis_ids[
    order(lower_grob$layout$l[lower_axis_ids])
  ]

  lower_title_id <- which(lower_grob$layout$name == "xlab-b")

  panel_cols <- sort(unique(
    main_grob$layout$l[grepl("^panel", main_grob$layout$name)]
  ))

  if (length(lower_axis_ids) != length(panel_cols)) {
    stop("Could not align the chlorophyll axis with all station panels.")
  }

  main_bottom_ids <- which(
    grepl("^axis-b", main_grob$layout$name) |
      main_grob$layout$name == "xlab-b"
  )

  insert_after <- max(main_grob$layout$b[main_bottom_ids])

  lower_axis_row <- unique(lower_grob$layout$t[lower_axis_ids])
  lower_title_row <- unique(lower_grob$layout$t[lower_title_id])

  if (length(lower_axis_row) != 1 || length(lower_title_row) != 1) {
    stop("Could not identify the chlorophyll axis rows.")
  }

  main_grob <- gtable::gtable_add_rows(
    main_grob,
    lower_grob$heights[lower_axis_row],
    pos = insert_after
  )

  new_axis_row <- insert_after + 1

  for (i in seq_along(lower_axis_ids)) {
    main_grob <- gtable::gtable_add_grob(
      main_grob,
      grobs = lower_grob$grobs[[lower_axis_ids[i]]],
      t = new_axis_row,
      l = panel_cols[i],
      r = panel_cols[i],
      clip = "off",
      name = paste0("chlorophyll-axis-", i)
    )
  }

  main_grob <- gtable::gtable_add_rows(
    main_grob,
    lower_grob$heights[lower_title_row],
    pos = new_axis_row
  )

  new_title_row <- new_axis_row + 1

  main_grob <- gtable::gtable_add_grob(
    main_grob,
    grobs = lower_grob$grobs[[lower_title_id]],
    t = new_title_row,
    l = min(panel_cols),
    r = max(panel_cols),
    clip = "off",
    name = "chlorophyll-axis-title"
  )

  main_grob
}

save_grob_png_svg <- function(
    plot_grob,
    filename_stem,
    width = FIGURE_WIDTH,
    height = FIGURE_HEIGHT) {

  grDevices::png(
    filename = paste0(filename_stem, ".png"),
    width = width,
    height = height,
    units = "in",
    res = 400,
    bg = "white"
  )
  grid::grid.newpage()
  grid::grid.draw(plot_grob)
  grDevices::dev.off()

  # Base R SVG device: svglite is not required.
  grDevices::svg(
    filename = paste0(filename_stem, ".svg"),
    width = width,
    height = height,
    pointsize = 12,
    bg = "white"
  )
  grid::grid.newpage()
  grid::grid.draw(plot_grob)
  grDevices::dev.off()
}

make_three_axis_profile <- function(
    transcript_df,
    organism_label,
    transcript_color,
    output_stem) {

  # Actual observations shown as points.
  transcript_points_raw <- transcript_df %>%
    filter(depth >= 0, depth <= MAX_DEPTH)

  # Line data include an interpolated endpoint at exactly 500 m.
  transcript_line_raw <- transcript_df %>%
    filter(depth >= 0) %>%
    extend_transcript_line(max_depth = MAX_DEPTH)

  divisor_info <- choose_divisor(transcript_line_raw$transcripts_per_mL)
  divisor <- divisor_info$value
  exponent <- divisor_info$exponent

  # Restrict all three datasets before calculating their maxima. Therefore,
  # every x axis is rescaled to the observations in the upper 500 m rather
  # than retaining the scale from the full-depth profile.
  transcript_points <- transcript_points_raw %>%
    mutate(transcript_scaled = transcripts_per_mL / divisor)

  transcript_line <- transcript_line_raw %>%
    mutate(transcript_scaled = transcripts_per_mL / divisor)

  oxygen_top500 <- oxygen_profile %>%
    filter(depth >= 0, depth <= MAX_DEPTH)

  chla_top500 <- chla_profile %>%
    filter(depth >= 0, depth <= MAX_DEPTH)

  # Common scales across PS1, PS2, PS3, and PS5.
  transcript_max <- max(transcript_line$transcript_scaled, na.rm = TRUE) * 1.05
  oxygen_max <- max(oxygen_top500$value, na.rm = TRUE) * 1.05
  chla_max <- max(chla_top500$value, na.rm = TRUE) * 1.05

  if (!is.finite(transcript_max) || transcript_max <= 0) transcript_max <- 1
  if (!is.finite(oxygen_max) || oxygen_max <= 0) oxygen_max <- 1
  if (!is.finite(chla_max) || chla_max <= 0) chla_max <- 1

  # Transform oxygen and chlorophyll independently onto the transcript scale.
  # Their original values are restored by their separate bottom axes.
  oxygen_plot <- oxygen_top500 %>%
    mutate(x_on_transcript_scale = value / oxygen_max * transcript_max)

  chla_plot <- chla_top500 %>%
    mutate(x_on_transcript_scale = value / chla_max * transcript_max)

  transcript_axis_label <- as.expression(bquote(
    .(organism_label)~transcripts~per~mL~(10^.(exponent))
  ))

  oxygen_axis_label <- expression(
    "Oxygen (" * mu * "mol kg"^{-1} * ")"
  )

  chla_axis_label <- expression(
    "Chlorophyll a (" * mu * "g L"^{-1} * ")"
  )

  oxygen_breaks <- pretty(c(0, oxygen_max), n = 4)
  oxygen_breaks <- oxygen_breaks[
    oxygen_breaks >= 0 & oxygen_breaks <= oxygen_max
  ]

  chla_breaks <- pretty(c(0, chla_max), n = 4)
  chla_breaks <- chla_breaks[
    chla_breaks >= 0 & chla_breaks <= chla_max
  ]

  chla_break_positions <- chla_breaks / chla_max * transcript_max

  main_plot <- ggplot() +
    # Environmental profiles first, so they remain behind the transcripts.
    geom_path(
      data = oxygen_plot,
      aes(x = x_on_transcript_scale, y = depth, group = station),
      color = oxygen_color,
      linewidth = 1.0,
      na.rm = TRUE
    ) +
    geom_path(
      data = chla_plot,
      aes(x = x_on_transcript_scale, y = depth, group = station),
      color = chla_color,
      linewidth = 1.0,
      na.rm = TRUE
    ) +
    # Transcript profile on top of the environmental profiles.
    geom_path(
      data = transcript_line,
      aes(x = transcript_scaled, y = depth, group = station),
      color = transcript_color,
      linewidth = 1.1,
      na.rm = TRUE
    ) +
    geom_point(
      data = transcript_points,
      aes(x = transcript_scaled, y = depth),
      color = transcript_color,
      size = 2.7,
      na.rm = TRUE
    ) +
    facet_wrap(
      ~ station,
      nrow = 1,
      scales = "fixed",
      drop = FALSE,
      axes = "all_y",
      axis.labels = "all_y"
    ) +
    scale_y_reverse(
      name = "Depth (m)",
      limits = c(MAX_DEPTH, 0),
      breaks = DEPTH_BREAKS,
      expand = expansion(mult = c(0, 0))
    ) +
    scale_x_continuous(
      name = transcript_axis_label,
      position = "top",
      limits = c(0, transcript_max),
      breaks = breaks_pretty(n = 4),
      labels = label_number(accuracy = 0.1, trim = TRUE),
      expand = expansion(mult = c(0, 0)),
      sec.axis = sec_axis(
        transform = ~ . * oxygen_max / transcript_max,
        name = oxygen_axis_label,
        breaks = oxygen_breaks,
        labels = label_number(accuracy = 1, trim = TRUE)
      )
    ) +
    theme_classic(base_size = BASE_FONT_SIZE) +
    theme(
      # Placing the strip outside moves PS1/PS2/PS3/PS5 above the top axis.
      strip.placement = "outside",
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text.x = element_text(
        size = STATION_SIZE,
        face = "bold",
        color = "black",
        margin = margin(5, 5, 5, 5)
      ),
      panel.spacing.x = grid::unit(1.0, "lines"),
      panel.grid = element_blank(),

      axis.title.y = element_text(size = AXIS_TITLE_SIZE, face = "bold"),
      axis.text.y = element_text(size = AXIS_NUMBER_SIZE, color = "black"),
      axis.ticks.y = element_line(color = "black", linewidth = 0.6),
      axis.line.y.left = element_line(color = "black", linewidth = 0.7),

      axis.title.x.top = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = transcript_color,
        margin = margin(b = 7)
      ),
      axis.text.x.top = element_text(
        size = AXIS_NUMBER_SIZE,
        color = transcript_color
      ),
      axis.ticks.x.top = element_line(color = transcript_color, linewidth = 0.6),
      axis.line.x.top = element_line(color = transcript_color, linewidth = 0.7),

      axis.title.x.bottom = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = oxygen_color,
        margin = margin(t = 7)
      ),
      axis.text.x.bottom = element_text(
        size = AXIS_NUMBER_SIZE,
        color = oxygen_color
      ),
      axis.ticks.x.bottom = element_line(color = oxygen_color, linewidth = 0.6),
      axis.line.x.bottom = element_line(color = oxygen_color, linewidth = 0.7),

      plot.margin = margin(10, 12, 5, 12)
    )

  # This plot supplies only the second (lower) bottom axis for chlorophyll a.
  axis_data <- tibble(
    station = factor(STATIONS, levels = STATIONS),
    x = 0,
    y = 0
  )

  lower_axis_plot <- ggplot(axis_data, aes(x = x, y = y)) +
    geom_blank() +
    facet_grid(. ~ station, drop = FALSE) +
    scale_x_continuous(
      name = chla_axis_label,
      position = "bottom",
      limits = c(0, transcript_max),
      breaks = chla_break_positions,
      labels = label_number(accuracy = 0.1, trim = TRUE)(chla_breaks),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    theme_classic(base_size = BASE_FONT_SIZE) +
    theme(
      strip.text = element_blank(),
      strip.background = element_blank(),
      panel.spacing.x = grid::unit(1.0, "lines"),
      panel.grid = element_blank(),
      panel.border = element_blank(),

      axis.title.x.bottom = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = chla_color,
        margin = margin(t = 7)
      ),
      axis.text.x.bottom = element_text(
        size = AXIS_NUMBER_SIZE,
        color = chla_color
      ),
      axis.ticks.x.bottom = element_line(color = chla_color, linewidth = 0.6),
      axis.line.x.bottom = element_line(color = chla_color, linewidth = 0.7),

      axis.title.x.top = element_blank(),
      axis.text.x.top = element_blank(),
      axis.ticks.x.top = element_blank(),
      axis.line.x.top = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      plot.margin = margin(0, 12, 5, 12)
    )

  combined_grob <- add_lower_bottom_axis(main_plot, lower_axis_plot)

  save_grob_png_svg(
    plot_grob = combined_grob,
    filename_stem = output_stem
  )

  list(
    plot = main_plot,
    grob = combined_grob,
    divisor = divisor,
    exponent = exponent,
    transcript_max = transcript_max,
    oxygen_max = oxygen_max,
    chla_max = chla_max
  )
}

# ----------------------------
# 6. Make and save the two combined figures
# ----------------------------

fungal_three_axis <- make_three_axis_profile(
  transcript_df = fungal_profile,
  organism_label = "Fungal",
  transcript_color = fungal_color,
  output_stem = "fungal_transcripts_with_oxygen_and_chla_top500m"
)

prok_three_axis <- make_three_axis_profile(
  transcript_df = prok_profile,
  organism_label = "Prokaryotic",
  transcript_color = prok_color,
  output_stem = "prokaryotic_transcripts_with_oxygen_and_chla_top500m"
)

# Display both figures in RStudio when the script is run interactively.
if (interactive()) {
  grid::grid.newpage()
  grid::grid.draw(fungal_three_axis$grob)

  grid::grid.newpage()
  grid::grid.draw(prok_three_axis$grob)
}

message("Fungal genes included: ", nrow(fungal_rows))
message("Prokaryotic genes included: ", nrow(prok_rows))
message("Saved top-500 m fungal and prokaryotic PNG and SVG figures in: ", normalizePath(getwd()))

