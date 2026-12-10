#============================================================
# Annotation-confirmed functional-gene transcript depth profiles
# with oxygen and chlorophyll a on separate bottom axes.
#
# Uses final .ids files from:
#   gene_consensus_final/per_gene/confirmed_by_annotation/
#
# These IDs were retained only when eggNOG and/or InterPro
# supported the ROCker/HMMER target assignment.
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(ggplot2)
library(scales)

# ----------------------------
# Paths and figure settings
# ----------------------------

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
  "annotation_confirmed_functional_gene_depth_profiles_updated"
)

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

STATIONS <- c("PS1", "PS2", "PS3", "PS5")

OXYGEN_COLOR <- "#0072B2"
CHLA_COLOR <- "#009E73"

FIGURE_WIDTH <- 18
FULL_HEIGHT <- 9
ZOOM_HEIGHT <- 8

BASE_FONT_SIZE <- 18
AXIS_TITLE_SIZE <- 20
AXIS_NUMBER_SIZE <- 15
STATION_SIZE <- 18

# ----------------------------
# Functional group definitions
# ----------------------------
# There are no anammox-specific markers (hzsA/B/C or hzo) in
# your confirmed-ID directory, so ammonia oxidation is separate.

PROFILE_GROUPS <- list(
  hao_only = c("hao"),

  norb_only = c("norb"),

  ammonia_oxidation = c(
    "amoa",
    "hao"
  ),

  nitrate_reduction_nitrite_oxidation = c(
    "narg",
    "narg_nxra"
  ),

  denitrification = c(
    "nirk",
    "nirs",
    "norb",
    "nosz"
  ),

  denitrification_nonorb = c(
    "nirk",
    "nirs",
    "nosz"
  ),

  nir_nosz = c("nirk", "nirs", "nosz"),

  nitrogen_fixation_and_dnra = c(
    "nifh",
    "nrfa"
  ),

  sulfur_transformations = c(
    "dsra",
    "dsrb",
    "soxb"
  ),

  fungal_nitric_oxide_reduction = c(
    "p450nor"
  ),

  ureolysis = c(
    "urec"
  ),

  ketosynthase = c(
    "ksalpha"
  ),

  beta_lactam_resistance = c(
    "blaa",
    "blac",
    "oxa",
    "tem",
    "mbl",
    "mbl_s1_s2",
    "mbl_s3"
  ),

  tetracycline_resistance = c(
    "tetm",
    "oxyt"
  ),

  rna_polymerase_control = c(
    "rpob"
  )
)

GENE_COLORS <- c(

  # Ammonia oxidation
  amoa = "#D55E00",
  hao = "#E69F00",

  # Nitrate reduction / nitrite oxidation
  narg = "#332288",
  narg_nxra = "#88CCEE",

  # Denitrification
  nirk = "#CC6677",
  nirs = "#882255",
  norb = "#DDCC77",
  nosz = "#8A2BE2",

  # Nitrogen fixation and DNRA
  nifh = "#D55E00",
  nrfa = "#CC3311",

  # Sulfur transformations
  dsra = "#661100",
  dsrb = "#AA6E28",
  soxb = "#999933",

  # Fungal nitric-oxide reduction, ureolysis, ketosynthase, control
  p450nor = "#CC79A7",
  urec = "#8C564B",
  ksalpha = "#9467BD",
  rpob = "#000000",

  # Beta-lactam resistance
  blaa = "#E41A1C",
  blac = "#FF7F00",
  oxa = "#A65628",
  tem = "#F781BF",
  mbl = "#999999",
  mbl_s1_s2 = "#666666",
  mbl_s3 = "#252525",

  # Tetracycline resistance
  tetm = "#1B9E77",
  oxyt = "#7570B3"
)

# ----------------------------
# Read count table
# ----------------------------

gene_df <- read_tsv(
  GENE_FILE,
  show_col_types = FALSE,
  name_repair = "minimal"
)

if (!"Gene" %in% names(gene_df)) {
  stop("The count table must contain a column named Gene.")
}

sample_cols <- names(gene_df)[
  str_detect(names(gene_df), "^PS[1235][-.]cast")
]

if (length(sample_cols) == 0) {
  stop("No PS sample columns found in ", GENE_FILE)
}

# ----------------------------
# Read all annotation-confirmed .ids files
# ----------------------------

id_files <- list.files(
  IDS_DIR,
  pattern = "\\.ids$",
  full.names = TRUE
)

if (length(id_files) == 0) {
  stop("No .ids files found in: ", IDS_DIR)
}

confirmed_calls <- bind_rows(
  lapply(id_files, function(id_file) {

    target_gene <- str_remove(basename(id_file), "\\.ids$")

    ids <- read_lines(id_file, progress = FALSE)
    ids <- str_trim(ids)
    ids <- ids[ids != ""]

    tibble(
      protein_id = ids,
      target_gene = target_gene
    )
  })
) %>%
  distinct()

if (nrow(confirmed_calls) == 0) {
  stop("No IDs were read from the confirmed .ids files.")
}

message(
  "Read ", nrow(confirmed_calls),
  " annotation-confirmed gene assignments from ",
  length(id_files), " ID files."
)

# ----------------------------
# Make biological profiles
# ----------------------------

make_gene_profile <- function(target_genes) {

  selected_calls <- confirmed_calls %>%
    filter(target_gene %in% target_genes)

  if (nrow(selected_calls) == 0) {
    return(tibble())
  }

  selected_rows <- gene_df %>%
    inner_join(
      selected_calls,
      by = c("Gene" = "protein_id")
    )

  if (nrow(selected_rows) == 0) {
    return(tibble())
  }

  selected_rows %>%
    select(target_gene, all_of(sample_cols)) %>%
    mutate(
      across(
        all_of(sample_cols),
        ~ suppressWarnings(parse_number(as.character(.x)))
      )
    ) %>%
    pivot_longer(
      cols = all_of(sample_cols),
      names_to = "sample_name",
      values_to = "value"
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
    filter(
      station %in% STATIONS,
      !is.na(depth),
      !is.na(value)
    ) %>%
    group_by(target_gene, station, depth) %>%
    summarise(
      value = sum(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      station = factor(station, levels = STATIONS),
      target_gene = factor(
        target_gene,
        levels = target_genes[target_genes %in% unique(target_gene)]
      )
    ) %>%
    arrange(target_gene, station, depth)
}

# ----------------------------
# Read oxygen and chlorophyll a
# ----------------------------

read_station_profile <- function(station_name, variable_name) {

  filename <- file.path(
    DATA_DIR,
    paste0(station_name, "_", variable_name, ".csv")
  )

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
    select(where(~ !all(is.na(.x) | trimws(as.character(.x)) == "")))

  depth_col <- names(x)[tolower(names(x)) == "depth"]

  if (length(depth_col) != 1) {
    stop(filename, " must contain exactly one column named Depth.")
  }

  x %>%
    rename(depth = all_of(depth_col)) %>%
    mutate(
      depth = suppressWarnings(as.numeric(depth)),
      across(
        -depth,
        ~ suppressWarnings(parse_number(as.character(.x)))
      )
    ) %>%
    pivot_longer(-depth, names_to = "cast", values_to = "value") %>%
    filter(!is.na(depth), !is.na(value)) %>%
    group_by(depth) %>%
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(station = factor(station_name, levels = STATIONS)) %>%
    arrange(depth)
}

oxygen_profile <- bind_rows(
  lapply(STATIONS, read_station_profile, "oxygen")
)

chla_profile <- bind_rows(
  lapply(STATIONS, read_station_profile, "chla")
)

# ----------------------------
# Plot helper functions
# ----------------------------

choose_divisor <- function(x) {

  maximum <- max(x, na.rm = TRUE)

  if (!is.finite(maximum) || maximum <= 0) {
    return(list(value = 1, exponent = 0))
  }

  exponent <- max(0, floor(log10(maximum)) - 1)

  list(value = 10^exponent, exponent = exponent)
}

extend_line_to_depth <- function(data, max_depth) {

  data %>%
    filter(depth >= 0) %>%
    group_by(station, target_gene) %>%
    group_modify(function(.x, .y) {

      all_rows <- arrange(.x, depth)
      visible <- filter(all_rows, depth <= max_depth)

      if (nrow(visible) == 0 || any(visible$depth == max_depth)) {
        return(visible)
      }

      shallow <- slice_max(
        visible,
        depth,
        n = 1,
        with_ties = FALSE
      )

      deep <- all_rows %>%
        filter(depth > max_depth) %>%
        slice_min(depth, n = 1, with_ties = FALSE)

      # Without a deeper measurement there is no basis for extension.
      if (nrow(deep) == 0) return(visible)

      endpoint <- shallow
      endpoint$depth <- max_depth

      if (nrow(deep) == 1) {
        fraction <- (max_depth - shallow$depth) /
          (deep$depth - shallow$depth)

        endpoint$value <- shallow$value +
          fraction * (deep$value - shallow$value)
      }

      bind_rows(visible, endpoint)
    }) %>%
    ungroup() %>%
    mutate(
      station = factor(as.character(station), levels = STATIONS)
    )
}

add_lower_bottom_axis <- function(main_plot, lower_axis_plot) {

  main_grob <- ggplotGrob(main_plot)
  lower_grob <- ggplotGrob(lower_axis_plot)

  axis_ids <- which(grepl("^axis-b", lower_grob$layout$name))
  axis_ids <- axis_ids[order(lower_grob$layout$l[axis_ids])]

  title_id <- which(lower_grob$layout$name == "xlab-b")

  panel_cols <- sort(
    unique(main_grob$layout$l[grepl("^panel", main_grob$layout$name)])
  )

  if (
    length(axis_ids) != length(panel_cols) ||
    length(title_id) != 1
  ) {
    stop("Could not align the chlorophyll axis with station panels.")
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

  gtable::gtable_add_grob(
    main_grob,
    lower_grob$grobs[[title_id]],
    t = new_axis_row + 1,
    l = min(panel_cols),
    r = max(panel_cols),
    clip = "off"
  )
}

save_grob <- function(grob, output_stem, height) {

  png(
    paste0(output_stem, ".png"),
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
    paste0(output_stem, ".svg"),
    width = FIGURE_WIDTH,
    height = height,
    pointsize = 12,
    bg = "white"
  )

  grid::grid.newpage()
  grid::grid.draw(grob)
  dev.off()
}

# ----------------------------
# Make one functional-group plot
# ----------------------------

make_profile_figure <- function(
    biological_profile,
    group_title,
    max_depth,
    depth_breaks,
    output_stem,
    height,
    extend_zoom
) {

  points_raw <- biological_profile %>%
    filter(depth >= 0, depth <= max_depth)

  line_raw <- if (extend_zoom) {
    extend_line_to_depth(biological_profile, max_depth)
  } else {
    biological_profile %>%
      filter(depth >= 0, depth <= max_depth)
  }

  oxygen_visible <- oxygen_profile %>%
    filter(depth >= 0, depth <= max_depth)

  chla_visible <- chla_profile %>%
    filter(depth >= 0, depth <= max_depth)

  divisor_info <- choose_divisor(line_raw$value)
  divisor <- divisor_info$value
  exponent <- divisor_info$exponent

  points_plot <- points_raw %>%
    mutate(x = value / divisor)

  line_plot <- line_raw %>%
    mutate(x = value / divisor)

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
  oxygen_breaks <- oxygen_breaks[
    oxygen_breaks >= 0 & oxygen_breaks <= oxygen_max
  ]

  chla_breaks <- pretty(c(0, chla_max), n = 4)
  chla_breaks <- chla_breaks[
    chla_breaks >= 0 & chla_breaks <= chla_max
  ]

  present_genes <- levels(droplevels(line_plot$target_gene))
  present_colors <- GENE_COLORS[present_genes]

  biological_label <- as.expression(
    bquote("Transcripts per mL " ~ (10^.(exponent)))
  )

  oxygen_label <- expression(
    "Oxygen (" * mu * "mol kg"^{-1} * ")"
  )

  chla_label <- expression(
    "Chlorophyll a (" * mu * "g L"^{-1} * ")"
  )

  main_plot <- ggplot() +

    geom_path(
      data = oxygen_plot,
      aes(x = x, y = depth, group = station),
      color = OXYGEN_COLOR,
      linewidth = 1.0
    ) +

    geom_path(
      data = chla_plot,
      aes(x = x, y = depth, group = station),
      color = CHLA_COLOR,
      linewidth = 1.0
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
      data = points_plot,
      aes(x = x, y = depth, color = target_gene),
      size = 2.5
    ) +

    facet_wrap(
      ~station,
      nrow = 1,
      scales = "fixed",
      drop = FALSE,
      axes = "all_y",
      axis.labels = "all_y"
    ) +

    scale_color_manual(
      name = "Target gene",
      values = present_colors,
      drop = FALSE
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
        transform = ~ . * oxygen_max / biological_max,
        name = oxygen_label,
        breaks = oxygen_breaks,
        labels = label_number(accuracy = 1, trim = TRUE)
      )
    ) +

    labs(title = group_title) +

    theme_classic(base_size = BASE_FONT_SIZE) +

    theme(
      plot.title = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        hjust = 0.5,
        margin = margin(b = 10)
      ),
      strip.placement = "outside",
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text.x = element_text(
        size = STATION_SIZE,
        face = "bold",
        color = "black"
      ),
      panel.spacing.x = grid::unit(1, "lines"),
      axis.title.y = element_text(size = AXIS_TITLE_SIZE, face = "bold"),
      axis.text.y = element_text(size = AXIS_NUMBER_SIZE, color = "black"),
      axis.title.x.top = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = "black"
      ),
      axis.text.x.top = element_text(size = AXIS_NUMBER_SIZE, color = "black"),
      axis.title.x.bottom = element_text(
        size = AXIS_TITLE_SIZE,
        face = "bold",
        color = OXYGEN_COLOR
      ),
      axis.text.x.bottom = element_text(
        size = AXIS_NUMBER_SIZE,
        color = OXYGEN_COLOR
      ),
      axis.ticks.x.bottom = element_line(color = OXYGEN_COLOR),
      axis.line.x.bottom = element_line(color = OXYGEN_COLOR),
      legend.position = "bottom",
      legend.title = element_text(size = AXIS_NUMBER_SIZE, face = "bold"),
      legend.text = element_text(size = AXIS_NUMBER_SIZE),
      plot.margin = margin(10, 12, 5, 12)
    )

  lower_axis_plot <- ggplot(
    tibble(
      station = factor(STATIONS, levels = STATIONS),
      x = 0,
      y = 0
    ),
    aes(x = x, y = y)
  ) +

    geom_blank() +

    facet_grid(. ~ station, drop = FALSE) +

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
        color = CHLA_COLOR
      ),
      axis.text.x.bottom = element_text(
        size = AXIS_NUMBER_SIZE,
        color = CHLA_COLOR
      ),
      axis.ticks.x.bottom = element_line(color = CHLA_COLOR),
      axis.line.x.bottom = element_line(color = CHLA_COLOR),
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
}

# ----------------------------
# Create every functional group
# ----------------------------

for (group_name in names(PROFILE_GROUPS)) {

  message("\nMaking profiles for: ", group_name)

  biological_profile <- make_gene_profile(
    PROFILE_GROUPS[[group_name]]
  )

  if (nrow(biological_profile) == 0) {
    warning("No confirmed IDs found for: ", group_name)
    next
  }

  message(
    "Included genes: ",
    paste(unique(biological_profile$target_gene), collapse = ", ")
  )

  group_title <- str_replace_all(group_name, "_", " ")

  make_profile_figure(
    biological_profile = biological_profile,
    group_title = group_title,
    max_depth = 4700,
    depth_breaks = seq(0, 4700, by = 1000),
    output_stem = file.path(
      OUTPUT_DIR,
      paste0(group_name, "_oxygen_chla_full_depth")
    ),
    height = FULL_HEIGHT,
    extend_zoom = FALSE
  )

  make_profile_figure(
    biological_profile = biological_profile,
    group_title = group_title,
    max_depth = 500,
    depth_breaks = seq(0, 500, by = 100),
    output_stem = file.path(
      OUTPUT_DIR,
      paste0(group_name, "_oxygen_chla_top500m")
    ),
    height = ZOOM_HEIGHT,
    extend_zoom = TRUE
  )
}

message("\nFinished. Figures saved in: ", OUTPUT_DIR)

