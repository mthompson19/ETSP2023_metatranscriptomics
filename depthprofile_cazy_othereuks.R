# ============================================================
# Extracellular-CAZyme allocation depth profiles for fungi, prokaryotes,
# and non-fungal eukaryotes
# with oxygen and chlorophyll a
# on two separate bottom axes.
#
# Creates both full-depth (0-4700 m) and upper-500 m figures.
# The upper-500 m biological line is continued to 500 m by interpolation
# (or by carrying the last value when no deeper observation exists); the
# endpoint is used for the line only and is not drawn as a measured point.
#
# Required files in the working directory:
#   gene_counts_length_IS_by_gene_tax.tsv
#   gene_counts_length_IS_by_gene_tax_extracellular_CAZymes_annotated.tsv
#   PS1_oxygen.csv ... PS5_oxygen.csv
#   PS1_chla.csv   ... PS5_chla.csv
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(scales)

# Uncomment and edit only if R is not already in the data directory.
# DATA_DIR <- "~/path/to/data"
# setwd(DATA_DIR)

ALL_GENE_FILE <- "gene_counts_length_IS_by_gene_tax.tsv"
CAZYME_FILE <- "gene_counts_length_IS_by_gene_tax_extracellular_CAZymes_annotated.tsv"
STATIONS <- c("PS1", "PS2", "PS3", "PS5")

GROUPS <- c("Fungi", "Prokaryotes", "Other eukaryotes")
GROUP_COLORS <- c(
  "Fungi" = "red3",
  "Prokaryotes" = "#000000",
  "Other eukaryotes" = "#CC79A7"
)
OXYGEN_COLOR <- "#0072B2"
CHLA_COLOR <- "#009E73"

FIGURE_WIDTH <- 19
FULL_HEIGHT <- 8.5
ZOOM_HEIGHT <- 7.5

# Change these four values to enlarge/reduce all figure text consistently.
BASE_FONT_SIZE <- 18
AXIS_TITLE_SIZE <- 20
AXIS_NUMBER_SIZE <- 15
STATION_SIZE <- 18

# ----------------------------
# Read both gene tables and calculate group-specific allocation
# ----------------------------

all_gene_df <- read_tsv(
  ALL_GENE_FILE,
  show_col_types = FALSE,
  name_repair = "minimal"
)

cazyme_df <- read_tsv(
  CAZYME_FILE,
  show_col_types = FALSE,
  name_repair = "minimal"
)

expected_taxonomy <- c(
  "assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
  "LCA_phylum", "LCA_class", "LCA_order", "LCA_family",
  "LCA_genus", "LCA_species"
)

row_has_taxon <- function(data, taxon_pattern) {
  columns <- intersect(expected_taxonomy, names(data))
  if (length(columns) == 0) stop("No expected taxonomy columns found in a gene table.")
  Reduce(
    `|`,
    lapply(columns, function(column_name) {
      str_detect(
        replace_na(as.character(data[[column_name]]), ""),
        regex(
          paste0("(^|[^A-Za-z])(", taxon_pattern, ")([^A-Za-z]|$)"),
          ignore_case = TRUE
        )
      )
    })
  )
}

normalise_sample_key <- function(x) {
  x %>%
    str_replace_all("[.-]", "_") %>%
    str_replace_all("_+", "_") %>%
    str_to_lower()
}

all_sample_cols <- names(all_gene_df)[
  str_detect(names(all_gene_df), "^PS[1235][-._]cast")
]
cazyme_sample_cols <- names(cazyme_df)[
  str_detect(names(cazyme_df), "^PS[1235][-._]cast")
]
if (length(all_sample_cols) == 0 || length(cazyme_sample_cols) == 0) {
  stop("One or both input tables contain no PS sample columns.")
}

sample_map <- inner_join(
  tibble(
    all_column = all_sample_cols,
    sample_key = normalise_sample_key(all_sample_cols)
  ),
  tibble(
    cazyme_column = cazyme_sample_cols,
    sample_key = normalise_sample_key(cazyme_sample_cols)
  ),
  by = "sample_key"
)
if (nrow(sample_map) == 0) {
  stop("No sample columns matched between the all-gene and CAZyme tables.")
}
if (anyDuplicated(sample_map$sample_key)) {
  stop("Sample-name normalization produced duplicate sample keys.")
}

sum_selected_columns <- function(data, row_mask, columns) {
  vapply(
    columns,
    function(column_name) {
      sum(
        suppressWarnings(parse_number(as.character(data[[column_name]][row_mask]))),
        na.rm = TRUE
      )
    },
    numeric(1)
  )
}

make_allocation_rows <- function(group_name, all_mask, cazyme_mask) {
  denominator <- sum_selected_columns(all_gene_df, all_mask, sample_map$all_column)
  numerator <- sum_selected_columns(cazyme_df, cazyme_mask, sample_map$cazyme_column)

  tibble(
    sample_name = sample_map$all_column,
    group = group_name,
    all_group_transcripts = denominator,
    extracellular_cazyme_transcripts = numerator,
    value = if_else(
      all_group_transcripts > 0,
      100 * extracellular_cazyme_transcripts / all_group_transcripts,
      NA_real_
    )
  )
}

other_eukaryote_mask <- function(data) {
  is_eukaryote <- row_has_taxon(data, "Eukaryota|Eukarya")
  is_fungus <- row_has_taxon(data, "Fungi")
  is_prokaryote <- row_has_taxon(data, "Bacteria|Archaea")
  is_eukaryote & !is_fungus & !is_prokaryote
}

allocation_by_sample <- bind_rows(
  make_allocation_rows(
    "Fungi",
    row_has_taxon(all_gene_df, "Fungi"),
    row_has_taxon(cazyme_df, "Fungi")
  ),
  make_allocation_rows(
    "Prokaryotes",
    row_has_taxon(all_gene_df, "Bacteria|Archaea"),
    row_has_taxon(cazyme_df, "Bacteria|Archaea")
  ),
  make_allocation_rows(
    "Other eukaryotes",
    other_eukaryote_mask(all_gene_df),
    other_eukaryote_mask(cazyme_df)
  )
) %>%
  mutate(
    station = str_extract(sample_name, "^PS[1235]"),
    depth = as.numeric(
      str_match(
        sample_name,
        regex("cast[0-9]+[-._]([0-9]+)m", ignore_case = TRUE)
      )[, 2]
    )
  ) %>%
  filter(station %in% STATIONS, !is.na(depth), is.finite(value)) %>%
  mutate(group = factor(group, levels = GROUPS))

biological_profile <- allocation_by_sample %>%
  group_by(group, station, depth) %>%
  summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    station = factor(station, levels = STATIONS),
    group = factor(group, levels = GROUPS)
  ) %>%
  arrange(station, group, depth)

write_csv(
  allocation_by_sample,
  "extracellular_cazyme_allocation_fungi_prok_other_euk_by_sample.csv"
)

# ----------------------------
# Read and average oxygen/chlorophyll profiles across casts
# ----------------------------

read_station_profile <- function(station_name, variable_name) {
  filename <- paste0(station_name, "_", variable_name, ".csv")
  if (!file.exists(filename)) stop("Missing file: ", filename)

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
    pivot_longer(-depth, names_to = "cast", values_to = "value") %>%
    filter(!is.na(depth), !is.na(value)) %>%
    group_by(depth) %>%
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(station = factor(station_name, levels = STATIONS)) %>%
    arrange(depth)
}

oxygen_profile <- bind_rows(lapply(STATIONS, read_station_profile, "oxygen"))
chla_profile <- bind_rows(lapply(STATIONS, read_station_profile, "chla"))

# ----------------------------
# Plot helpers
# ----------------------------

extend_line_to_depth <- function(data, max_depth) {
  data %>%
    filter(depth >= 0) %>%
    group_by(station, group) %>%
    group_modify(function(.x, .y) {
      all_rows <- arrange(.x, depth)
      visible <- filter(all_rows, depth <= max_depth)
      if (nrow(visible) == 0 || any(visible$depth == max_depth)) return(visible)

      shallow <- slice_max(visible, depth, n = 1, with_ties = FALSE)
      deep <- all_rows %>%
        filter(depth > max_depth) %>%
        slice_min(depth, n = 1, with_ties = FALSE)

      endpoint <- shallow
      endpoint$depth <- max_depth
      if (nrow(deep) == 1) {
        fraction <- (max_depth - shallow$depth) / (deep$depth - shallow$depth)
        endpoint$value <- shallow$value + fraction * (deep$value - shallow$value)
      }
      bind_rows(visible, endpoint)
    }) %>%
    ungroup() %>%
    mutate(
      station = factor(as.character(station), levels = STATIONS),
      group = factor(as.character(group), levels = GROUPS)
    ) %>%
    arrange(station, group, depth)
}

add_lower_bottom_axis <- function(main_plot, lower_axis_plot) {
  main_grob <- ggplotGrob(main_plot)
  lower_grob <- ggplotGrob(lower_axis_plot)

  axis_ids <- which(grepl("^axis-b", lower_grob$layout$name))
  axis_ids <- axis_ids[order(lower_grob$layout$l[axis_ids])]
  title_id <- which(lower_grob$layout$name == "xlab-b")
  panel_cols <- sort(unique(main_grob$layout$l[grepl("^panel", main_grob$layout$name)]))

  if (length(axis_ids) != length(panel_cols) || length(title_id) != 1) {
    stop("Could not align the lower chlorophyll axis with the four panels.")
  }

  existing_bottom <- which(
    grepl("^axis-b", main_grob$layout$name) |
      main_grob$layout$name == "xlab-b"
  )
  insert_after <- max(main_grob$layout$b[existing_bottom])
  axis_row <- unique(lower_grob$layout$t[axis_ids])
  title_row <- unique(lower_grob$layout$t[title_id])

  main_grob <- gtable::gtable_add_rows(
    main_grob,
    lower_grob$heights[axis_row],
    pos = insert_after
  )
  new_axis_row <- insert_after + 1

  for (i in seq_along(axis_ids)) {
    main_grob <- gtable::gtable_add_grob(
      main_grob,
      lower_grob$grobs[[axis_ids[i]]],
      t = new_axis_row,
      l = panel_cols[i],
      r = panel_cols[i],
      clip = "off"
    )
  }

  main_grob <- gtable::gtable_add_rows(
    main_grob,
    lower_grob$heights[title_row],
    pos = new_axis_row
  )
  main_grob <- gtable::gtable_add_grob(
    main_grob,
    lower_grob$grobs[[title_id]],
    t = new_axis_row + 1,
    l = min(panel_cols),
    r = max(panel_cols),
    clip = "off"
  )
  main_grob
}

save_grob <- function(grob, stem, height) {
  png(
    paste0(stem, ".png"),
    width = FIGURE_WIDTH,
    height = height,
    units = "in",
    res = 400,
    bg = "white"
  )
  grid::grid.newpage()
  grid::grid.draw(grob)
  dev.off()

  svg(
    paste0(stem, ".svg"),
    width = FIGURE_WIDTH,
    height = height,
    pointsize = 12,
    bg = "white"
  )
  grid::grid.newpage()
  grid::grid.draw(grob)
  dev.off()
}

make_profile_figure <- function(max_depth, depth_breaks, output_stem, height, extend_zoom) {
  points_raw <- biological_profile %>% filter(depth >= 0, depth <= max_depth)
  line_raw <- if (extend_zoom) {
    extend_line_to_depth(biological_profile, max_depth)
  } else {
    biological_profile %>% filter(depth >= 0, depth <= max_depth)
  }

  oxygen_visible <- oxygen_profile %>% filter(depth >= 0, depth <= max_depth)
  chla_visible <- chla_profile %>% filter(depth >= 0, depth <= max_depth)

  points_plot <- points_raw %>% mutate(x = value)
  line_plot <- line_raw %>% mutate(x = value)

  biological_max <- max(line_plot$x, na.rm = TRUE) * 1.08
  oxygen_max <- max(oxygen_visible$value, na.rm = TRUE) * 1.05
  chla_max <- max(chla_visible$value, na.rm = TRUE) * 1.05
  if (!is.finite(biological_max) || biological_max <= 0) biological_max <- 1
  if (!is.finite(oxygen_max) || oxygen_max <= 0) oxygen_max <- 1
  if (!is.finite(chla_max) || chla_max <= 0) chla_max <- 1

  oxygen_plot <- oxygen_visible %>%
    mutate(x = value / oxygen_max * biological_max)
  chla_plot <- chla_visible %>%
    mutate(x = value / chla_max * biological_max)

  oxygen_breaks <- pretty(c(0, oxygen_max), n = 4)
  oxygen_breaks <- oxygen_breaks[oxygen_breaks >= 0 & oxygen_breaks <= oxygen_max]
  chla_breaks <- pretty(c(0, chla_max), n = 4)
  chla_breaks <- chla_breaks[chla_breaks >= 0 & chla_breaks <= chla_max]

  biological_label <- expression("Extracellular-CAZyme allocation (%)")
  oxygen_label <- expression("Oxygen (" * mu * "mol kg"^{-1} * ")")
  chla_label <- expression("Chlorophyll a (" * mu * "g L"^{-1} * ")")

  main_plot <- ggplot() +
    geom_path(
      data = oxygen_plot,
      aes(x = x, y = depth, group = station),
      color = OXYGEN_COLOR,
      linewidth = 1.0,
      na.rm = TRUE
    ) +
    geom_path(
      data = chla_plot,
      aes(x = x, y = depth, group = station),
      color = CHLA_COLOR,
      linewidth = 1.0,
      na.rm = TRUE
    ) +
    geom_path(
      data = line_plot,
      aes(x = x, y = depth, color = group, group = interaction(station, group)),
      linewidth = 1.15,
      na.rm = TRUE
    ) +
    geom_point(
      data = points_plot,
      aes(x = x, y = depth, color = group),
      size = 2.8,
      na.rm = TRUE
    ) +
    scale_color_manual(values = GROUP_COLORS, breaks = GROUPS, name = NULL) +
    facet_wrap(
      ~station,
      nrow = 1,
      scales = "fixed",
      drop = FALSE,
      axes = "all_y",
      axis.labels = "all_y"
    ) +
    scale_y_reverse(
      name = "Depth (m)",
      limits = c(max_depth, 0),
      breaks = depth_breaks,
      expand = expansion(mult = c(0, 0))
    ) +
    scale_x_continuous(
      name = biological_label,
      position = "top",
      limits = c(0, biological_max),
      breaks = breaks_pretty(n = 4),
      labels = label_number(accuracy = 0.1, trim = TRUE),
      expand = expansion(mult = c(0, 0)),
      sec.axis = sec_axis(
        transform = ~. * oxygen_max / biological_max,
        name = oxygen_label,
        breaks = oxygen_breaks,
        labels = label_number(accuracy = 1, trim = TRUE)
      )
    ) +
    theme_classic(base_size = BASE_FONT_SIZE) +
    theme(
      strip.placement = "outside",
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text.x = element_text(
        size = STATION_SIZE,
        face = "bold",
        color = "black",
        margin = margin(5, 5, 5, 5)
      ),
      panel.spacing.x = grid::unit(1, "lines"),
      axis.title.y = element_text(size = AXIS_TITLE_SIZE, face = "bold"),
      axis.text.y = element_text(size = AXIS_NUMBER_SIZE, color = "black"),
      axis.ticks.y = element_line(color = "black", linewidth = 0.6),
      axis.line.y.left = element_line(color = "black", linewidth = 0.7),
      axis.title.x.top = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = "black",
        margin = margin(b = 7)
      ),
      axis.text.x.top = element_text(size = AXIS_NUMBER_SIZE, color = "black"),
      axis.ticks.x.top = element_line(color = "black", linewidth = 0.6),
      axis.line.x.top = element_line(color = "black", linewidth = 0.7),
      axis.title.x.bottom = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = OXYGEN_COLOR,
        margin = margin(t = 7)
      ),
      axis.text.x.bottom = element_text(size = AXIS_NUMBER_SIZE, color = OXYGEN_COLOR),
      axis.ticks.x.bottom = element_line(color = OXYGEN_COLOR, linewidth = 0.6),
      axis.line.x.bottom = element_line(color = OXYGEN_COLOR, linewidth = 0.7),
      legend.position = "right",
      legend.text = element_text(size = AXIS_NUMBER_SIZE, face = "bold"),
      legend.key = element_blank(),
      plot.margin = margin(10, 12, 5, 12)
    )

  axis_data <- tibble(
    station = factor(STATIONS, levels = STATIONS),
    x = 0,
    y = 0
  )
  lower_axis_plot <- ggplot(axis_data, aes(x = x, y = y)) +
    geom_blank() +
    facet_grid(. ~station, drop = FALSE) +
    scale_x_continuous(
      name = chla_label,
      position = "bottom",
      limits = c(0, biological_max),
      breaks = chla_breaks / chla_max * biological_max,
      labels = label_number(accuracy = 0.1, trim = TRUE)(chla_breaks),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    theme_classic(base_size = BASE_FONT_SIZE) +
    theme(
      strip.text = element_blank(),
      strip.background = element_blank(),
      panel.spacing.x = grid::unit(1, "lines"),
      panel.border = element_blank(),
      axis.title.x.bottom = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = CHLA_COLOR,
        margin = margin(t = 7)
      ),
      axis.text.x.bottom = element_text(size = AXIS_NUMBER_SIZE, color = CHLA_COLOR),
      axis.ticks.x.bottom = element_line(color = CHLA_COLOR, linewidth = 0.6),
      axis.line.x.bottom = element_line(color = CHLA_COLOR, linewidth = 0.7),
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

  combined <- add_lower_bottom_axis(main_plot, lower_axis_plot)
  save_grob(combined, output_stem, height)
  combined
}

# ----------------------------
# Create full-depth and upper-500 m figures
# ----------------------------

full_depth_grob <- make_profile_figure(
  max_depth = 4700,
  depth_breaks = seq(0, 4700, by = 1000),
  output_stem = "extracellular_cazyme_allocation_fungi_prok_other_euk_oxygen_chla_full_depth",
  height = FULL_HEIGHT,
  extend_zoom = FALSE
)

top_500m_grob <- make_profile_figure(
  max_depth = 500,
  depth_breaks = seq(0, 500, by = 100),
  output_stem = "extracellular_cazyme_allocation_fungi_prok_other_euk_oxygen_chla_top500m",
  height = ZOOM_HEIGHT,
  extend_zoom = TRUE
)

if (interactive()) {
  grid::grid.newpage()
  grid::grid.draw(full_depth_grob)
  grid::grid.newpage()
  grid::grid.draw(top_500m_grob)
}

message("Matched samples used: ", nrow(sample_map))
message("Saved full-depth and top-500 m PNG/SVG figures in: ", normalizePath(getwd()))

