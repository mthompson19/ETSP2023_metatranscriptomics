# Extracellular ribo0 CAZymes: absolute abundance, top-three other-eukaryote
# genes, and kingdom composition (pooled % and mean per-sample %).
# Run: Rscript ribo0_cazy_abundance_kingdom_profiles.R
# Only the supplied extracellular annotation gene IDs are selected.
# No new dbCAN, localization, DEG, or significance filtering is performed.
# Figure styling: powers of ten in abundance titles, one-decimal ticks,
# grey station labels without outlines, and no captions or explanatory notes.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(scales)
})
if (packageVersion("ggplot2") < "3.5.0") stop("ggplot2 >= 3.5.0 is required.")
if (!requireNamespace("gtable", quietly = TRUE)) stop("Install gtable.")

BASE_DIR <- "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/all_annotation"
CAZY_FILE <- file.path(BASE_DIR, "CAZymes",
  "dbcan5_ribo0_all_overview.tools2or3_noGT_extracellular_overlap.tsv")
COUNTS_FILE <- file.path(BASE_DIR, "../IS_conversion/gene_counts_length_IS_by_gene_tax.tsv")
ENVIRONMENT_DIR <- file.path(BASE_DIR, "../IS_conversion")
OUTDIR <- file.path(BASE_DIR, "CAZymes", "ribo0_cazy_abundance_kingdom_profiles")
USE_COUNT_CACHE <- TRUE
CHUNK_SIZE <- 25000L
INCLUDE_ENVIRONMENT <- TRUE
DPI <- 300
BASE_SIZE <- 16
STATIONS <- c("PS1", "PS2", "PS3", "PS5")
GROUPS <- c("Prokaryotes", "Other eukaryotes", "Fungi")
GROUP_COLORS <- c("Prokaryotes" = "black", "Other eukaryotes" = "#D55E00", "Fungi" = "red3")
OXYGEN_COLOR <- "#0072B2"
CHLA_COLOR <- "#009E73"
FUNGAL_PHYLA <- c("Ascomycota", "Chytridiomycota", "Basidiomycota", "Mucoromycota",
  "Zoopagomycota", "Blastocladiomycota", "Microsporidia", "Cryptomycota", "Olpidiomycota")
TAX_COLS <- c("assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
  "LCA_phylum", "LCA_class", "LCA_order", "LCA_family", "LCA_genus", "LCA_species")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
stem <- function(suffix) file.path(OUTDIR, paste0("ribo0_extracellular_CAZymes_", suffix))


abundance_axis <- function(limit, title) {
  if (length(limit) != 1 || !is.finite(limit) || limit <= 0) {
    stop("Abundance axis limit must be a finite positive number.")
  }
  exponent <- floor(log10(limit))
  multiplier <- 10^exponent
  scaled_max <- limit / multiplier
  scaled_ticks <- unique(round(pretty(c(0, scaled_max), n = 4), 1))
  scaled_ticks <- scaled_ticks[scaled_ticks >= 0 & scaled_ticks <= scaled_max]
  list(
    exponent = exponent,
    breaks = scaled_ticks * multiplier,
    labels = formatC(scaled_ticks, format = "f", digits = 1),
    title = bquote(.(title) * " (" * 10^.(exponent) * " transcripts per mL)")
  )
}

sample_metadata <- function(samples) {
  out <- tibble(Sample = samples) %>% mutate(
    Station = factor(str_extract(Sample, "^PS[1235]"), levels = STATIONS),
    Depth = as.numeric(str_match(Sample, "cast[0-9]+[-._]([0-9]+(?:\\.[0-9]+)?)m")[, 2])
  )
  if (anyNA(out$Station) || anyNA(out$Depth)) stop("Cannot parse sample station/depth.")
  out %>% arrange(Station, Depth, Sample)
}

taxon <- function(x, pattern) {
  available <- intersect(TAX_COLS, names(x))
  if (!length(available)) stop("No recognized taxonomy columns in input table.")
  Reduce(`|`, lapply(available, function(col) {
    str_detect(replace_na(as.character(x[[col]]), ""),
      regex(paste0("(^|[^A-Za-z])(", pattern, ")([^A-Za-z]|$)"), ignore_case = TRUE))
  }))
}

read_environment <- function(directory, kind) {
  if (!INCLUDE_ENVIRONMENT) return(tibble())
  bind_rows(lapply(STATIONS, function(station) {
    path <- file.path(directory, paste0(station, "_", kind, ".csv"))
    if (!file.exists(path)) return(tibble())
    x <- read_csv(path, col_types = cols(.default = col_character()), progress = FALSE)
    depth_col <- names(x)[tolower(trimws(names(x))) == "depth"]
    if (length(depth_col) != 1) stop("Expected one Depth column in ", path)
    value_cols <- setdiff(names(x), depth_col)
    if (!length(value_cols)) stop("No measurements in ", path)
    out <- x %>% transmute(Depth = suppressWarnings(as.numeric(.data[[depth_col]])),
      across(all_of(value_cols), ~suppressWarnings(parse_number(.x)))) %>%
      pivot_longer(-Depth, names_to = "Cast", values_to = "Value") %>%
      filter(is.finite(Depth), Depth >= 0, is.finite(Value)) %>%
      group_by(Depth) %>% summarise(Value = mean(Value), .groups = "drop") %>%
      mutate(Station = factor(station, levels = STATIONS)) %>% arrange(Depth)
    if (!nrow(out)) stop("No valid environmental data in ", path)
    out
  }))
}

positive_limit <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x) || max(x) <= 0) 1 else max(x) * 1.08
}

# A separate ggplot supplies axis grobs only. All curves are in the main plot,
# so every axis shares exactly the same panel columns and horizontal span.
axis_scaffold <- function(main_max, value_max, title, color, side, scientific = TRUE) {
  if (scientific) {
    spec <- abundance_axis(value_max, title)
    ticks <- spec$breaks
    labels <- spec$labels
    title <- spec$title
  } else {
    ticks <- pretty(c(0, value_max), n = 4)
    ticks <- ticks[ticks >= 0 & ticks <= value_max]
    labels <- label_number()(ticks)
  }
  p <- ggplot(tibble(Station = factor(STATIONS, levels = STATIONS), x = 0, y = 0), aes(x, y)) +
    geom_blank() + facet_wrap(~Station, nrow = 1, drop = FALSE) +
    scale_x_continuous(name = title, position = side,
      limits = c(0, main_max), breaks = ticks / value_max * main_max,
      labels = labels, expand = expansion(mult = c(0, 0))) +
    theme_classic(base_size = BASE_SIZE) + theme(
      panel.spacing.x = grid::unit(1, "lines"),
      axis.text.x = element_text(color = color),
      axis.title.x = element_text(color = color, face = "bold"),
      axis.line.x = element_line(color = color),
      axis.ticks.x = element_line(color = color)
    )
  if (side == "top") p <- p + theme(axis.title.x.top = element_text(margin = margin(b = 6)))
  if (side == "bottom") p <- p + theme(axis.title.x.bottom = element_text(margin = margin(t = 6)))
  p
}

add_axis <- function(g, scaffold, side = c("top", "bottom")) {
  side <- match.arg(side)
  if (!inherits(scaffold, "ggplot")) stop("Axis scaffold must be a complete ggplot object.")
  extra <- ggplotGrob(scaffold)
  axis_pattern <- if (side == "top") "^axis-t" else "^axis-b"
  title_name <- if (side == "top") "xlab-t" else "xlab-b"
  axes <- which(grepl(axis_pattern, extra$layout$name))
  axes <- axes[order(extra$layout$l[axes])]
  title <- which(extra$layout$name == title_name)
  panels <- sort(unique(g$layout$l[grepl("^panel", g$layout$name)]))
  axis_row <- unique(extra$layout$t[axes])
  if (length(axes) != length(panels) || length(title) != 1 || length(axis_row) != 1) {
    stop("Cannot align additional ", side, " axis with the station panels.")
  }
  existing <- which(grepl(axis_pattern, g$layout$name) | g$layout$name == title_name)
  if (!length(existing)) stop("Cannot find existing ", side, " axis rows.")
  if (side == "top") {
    position <- min(g$layout$t[existing]) - 1
    heights <- grid::unit.c(extra$heights[extra$layout$t[title]], extra$heights[axis_row])
    g <- gtable::gtable_add_rows(g, heights, pos = position)
    title_row <- position + 1
    new_axis_row <- position + 2
  } else {
    position <- max(g$layout$b[existing])
    heights <- grid::unit.c(extra$heights[axis_row], extra$heights[extra$layout$t[title]])
    g <- gtable::gtable_add_rows(g, heights, pos = position)
    new_axis_row <- position + 1
    title_row <- position + 2
  }
  for (i in seq_along(axes)) {
    g <- gtable::gtable_add_grob(g, extra$grobs[[axes[i]]],
      t = new_axis_row, l = panels[i], r = panels[i], clip = "off")
  }
  gtable::gtable_add_grob(g, extra$grobs[[title]], t = title_row,
    l = min(panels), r = max(panels), clip = "off")
}

save_figure <- function(g, stem) {
  png(paste0(stem, ".png"), width = 19, height = 10, units = "in", res = DPI, bg = "white")
  tryCatch({grid::grid.newpage(); grid::grid.draw(g)}, finally = dev.off())
  svg(paste0(stem, ".svg"), width = 19, height = 10, bg = "white")
  tryCatch({grid::grid.newpage(); grid::grid.draw(g)}, finally = dev.off())
}

profile_figure <- function(profile, oxygen, chla, max_depth, separate_fungi, label, stem) {
  # Use all sampled depths to keep axis scales identical between full-depth
  # and upper-500-m versions of the same plot mode.
  main_groups <- if (separate_fungi) c("Prokaryotes", "Other eukaryotes") else GROUPS
  main_max <- positive_limit(profile$Abundance[profile$Group %in% main_groups])
  fungal_max <- positive_limit(profile$Abundance[profile$Group == "Fungi"])
  oxygen_max <- if (nrow(oxygen)) positive_limit(oxygen$Value) else 1
  chla_max <- if (nrow(chla)) positive_limit(chla$Value) else 1
  profile <- profile %>% arrange(Station, Group, Depth) %>% group_by(Station, Group) %>%
    mutate(Segment = cumsum(!is.finite(Abundance))) %>% ungroup() %>%
    mutate(Panel_x = if_else(separate_fungi & Group == "Fungi",
                            Abundance / fungal_max * main_max, Abundance))
  write_csv(profile, paste0(stem, "_plotted_data.csv"))
  write_csv(tibble(Axis = c("Primary top", "Fungal upper top", "Oxygen bottom", "Chlorophyll lower bottom"),
    Maximum = c(main_max, if (separate_fungi) fungal_max else NA_real_,
                if (nrow(oxygen)) oxygen_max else NA_real_, if (nrow(chla)) chla_max else NA_real_)),
    paste0(stem, "_axis_limits.csv"))
  p <- ggplot()
  if (nrow(oxygen)) p <- p + geom_path(data = oxygen,
    aes(Value / oxygen_max * main_max, Depth, group = Station),
    color = OXYGEN_COLOR, linewidth = .8)
  if (nrow(chla)) p <- p + geom_path(data = chla,
    aes(Value / chla_max * main_max, Depth, group = Station),
    color = CHLA_COLOR, linewidth = .8)
  legend_labels <- setNames(GROUPS, GROUPS)
  p <- p + geom_path(data = profile,
      aes(Panel_x, Depth, color = Group, group = interaction(Station, Group, Segment)),
      linewidth = 1.1, na.rm = TRUE) +
    geom_point(data = filter(profile, Depth <= max_depth), aes(Panel_x, Depth, color = Group),
      size = 2.5, na.rm = TRUE) +
    facet_wrap(~Station, nrow = 1, drop = FALSE, axes = "all_y", axis.labels = "all_y") +
    scale_color_manual(values = GROUP_COLORS, breaks = GROUPS,
      labels = function(z) unname(legend_labels[z]), name = NULL) +
    scale_y_reverse(breaks = if (max_depth <= 500) seq(0, max_depth, 100) else seq(0, max_depth, 1000),
      expand = expansion(mult = c(0, 0))) +
    labs(title = label, y = "Depth (m)") +
    theme_classic(base_size = BASE_SIZE) + theme(
      strip.placement = "outside",
      strip.background = element_rect(fill = "grey85", color = NA),
      strip.text = element_text(face = "bold", size = BASE_SIZE, margin = margin(5, 5, 5, 5)),
      axis.text = element_text(color = "black"),
      axis.title = element_text(face = "bold"),
      panel.spacing.x = grid::unit(1, "lines"),
      legend.position = "right", plot.margin = margin(12, 16, 8, 12)
    )
  top_title <- if (separate_fungi) "Prokaryote / other-eukaryote abundance" else "Abundance"
  top_spec <- abundance_axis(main_max, top_title)
  oxygen_axis <- if (nrow(oxygen)) sec_axis(~. * oxygen_max / main_max,
    name = expression("Oxygen (" * mu * "mol kg"^{-1} * ")"),
    breaks = breaks_pretty(n = 4), labels = label_number(accuracy = 1)) else waiver()
  p <- p + scale_x_continuous(name = top_spec$title, position = "top", limits = c(0, main_max),
    breaks = top_spec$breaks, labels = top_spec$labels,
    expand = expansion(mult = c(0, 0)), sec.axis = oxygen_axis) +
    coord_cartesian(ylim = c(max_depth, 0))
  if (nrow(oxygen)) p <- p + theme(
    axis.title.x.bottom = element_text(color = OXYGEN_COLOR, margin = margin(t = 6)),
    axis.text.x.bottom = element_text(color = OXYGEN_COLOR),
    axis.line.x.bottom = element_line(color = OXYGEN_COLOR),
    axis.ticks.x.bottom = element_line(color = OXYGEN_COLOR))
  g <- ggplotGrob(p)
  if (separate_fungi) {
    scaffold <- axis_scaffold(main_max, fungal_max,
      "Fungal abundance", GROUP_COLORS[["Fungi"]], "top")
    g <- add_axis(g, scaffold, "top")
  }
  if (nrow(chla)) {
    scaffold <- axis_scaffold(main_max, chla_max,
      expression("Chlorophyll a (" * mu * "g L"^{-1} * ")"), CHLA_COLOR, "bottom", scientific = FALSE)
    g <- add_axis(g, scaffold, "bottom")
  }
  save_figure(g, stem)
}



read_annotations <- function(path) {
  if (!file.exists(path)) stop("CAZyme annotation file not found: ", path)
  x <- read_tsv(path, col_types = cols(.default = col_character()),
    quote = "", name_repair = "minimal", progress = FALSE)
  if (nrow(problems(x))) stop("Malformed annotation rows; check that the file is tab-separated.")
  if (anyDuplicated(names(x))) stop("Duplicate annotation column names.")
  normalized <- tolower(gsub("[^A-Za-z0-9]", "", names(x)))
  j <- which(normalized %in% c("gene", "geneid", "proteinid"))
  if (!length(j)) stop("Cannot identify Gene.ID in CAZyme annotation file.")
  names(x)[j[1]] <- "Gene"
  x$Gene <- trimws(x$Gene)
  if (anyNA(x$Gene) || any(x$Gene == "")) stop("Empty annotation gene IDs.")
  duplicate_rows <- x %>% count(Gene, name = "Annotation_rows") %>% filter(Annotation_rows > 1)
  write_tsv(duplicate_rows, paste0(stem("duplicate_annotation_ids"), ".tsv"))
  # A multi-domain or repeated annotation must not multiply a gene's abundance.
  if (nrow(duplicate_rows)) x <- x %>% group_by(Gene) %>% summarise(
    across(everything(), ~paste(sort(unique(.x[!is.na(.x) & nzchar(.x)])), collapse = ";")),
    .groups = "drop")
  if (!nrow(x)) stop("The CAZyme annotation file contains no genes.")
  x
}

read_count_subset <- function(path, wanted) {
  if (!file.exists(path)) stop("IS abundance table not found: ", path)
  wanted <- sort(unique(wanted))
  info <- file.info(path)
  signature <- list(path = normalizePath(path), size = unname(info$size),
                    modified = as.numeric(info$mtime))
  cache_path <- paste0(stem("counts_subset_cache"), ".rds")
  if (USE_COUNT_CACHE && file.exists(cache_path)) {
    cached <- readRDS(cache_path)
    if (identical(cached$signature, signature) && identical(cached$wanted, wanted)) {
      message("Using the cached IS count subset.")
      return(cached$data)
    }
  }
  header <- names(read_tsv(path, n_max = 0, col_types = cols(.default = col_character()),
    quote = "", name_repair = "minimal", progress = FALSE))
  if (anyDuplicated(header) || !"Gene" %in% header) stop("Counts table needs unique headers and a Gene column.")
  chunks <- list()
  found <- rep(FALSE, length(wanted))
  rows <- 0
  callback <- SideEffectChunkCallback$new(function(chunk, pos) {
    chunk$Gene <- trimws(chunk$Gene)
    idx <- match(chunk$Gene, wanted)
    keep <- !is.na(idx)
    if (any(keep)) {
      selected <- chunk[keep, , drop = FALSE]
      if (anyDuplicated(selected$Gene) || any(found[idx[keep]])) {
        stop("Duplicate selected gene in the IS count table.")
      }
      found[idx[keep]] <<- TRUE
      chunks[[length(chunks) + 1L]] <<- selected
    }
    rows <<- rows + nrow(chunk)
    if ((pos - 1) %% 1000000 == 0) message("IS rows scanned: ", format(rows, big.mark = ","))
  })
  invisible(read_tsv_chunked(path, callback, chunk_size = CHUNK_SIZE,
    col_types = cols(.default = col_character()), quote = "", progress = FALSE))
  if (!length(chunks)) stop("No CAZyme annotation gene IDs match the IS table.")
  x <- bind_rows(chunks)
  if (USE_COUNT_CACHE) saveRDS(list(signature = signature, wanted = wanted, data = x), cache_path)
  x
}

has_assignment <- function(x) {
  !is.na(x) & !tolower(trimws(x)) %in%
    c("", "-", "na", "n/a", "none", "null", "unknown", "unassigned", "unclassified", "not assigned")
}

save_plot <- function(p, output_stem, width = 10, height = 8) {
  ggsave(paste0(output_stem, ".png"), p, width = width, height = height,
    dpi = DPI, bg = "white", limitsize = FALSE)
  svg(paste0(output_stem, ".svg"), width = width, height = height, bg = "white")
  tryCatch(print(p), finally = dev.off())
}

kingdom_pie <- function(summary, metric, colors, output_stem) {
  d <- summary %>% transmute(Kingdom = Kingdom_plot, Percent = .data[[metric]]) %>%
    filter(is.finite(Percent), Percent > 0) %>%
    mutate(Kingdom = factor(Kingdom, levels = names(colors)),
           Slice_label = if_else(Percent >= 3, sprintf("%.1f%%", Percent), ""))
  if (!nrow(d)) return(invisible(NULL))
  label_map <- setNames(paste0(as.character(d$Kingdom), " (", sprintf("%.1f", d$Percent), "%)"),
                       as.character(d$Kingdom))
  p <- ggplot(d, aes(x = "", y = Percent, fill = Kingdom)) +
    geom_col(width = 1, color = "white", linewidth = .4) +
    geom_text(aes(label = Slice_label), position = position_stack(vjust = .5), size = 4) +
    coord_polar(theta = "y") +
    scale_fill_manual(values = colors, breaks = levels(droplevels(d$Kingdom)),
      labels = function(z) unname(label_map[z]), name = NULL) +
    theme_void(base_size = BASE_SIZE) +
    theme(legend.position = "right", plot.margin = margin(10, 10, 10, 10))
  save_plot(p, output_stem, width = 12, height = max(7, .32 * nrow(d) + 1))
}

kingdom_profile <- function(d, metric, oxygen, chla, max_depth, colors, output_stem) {
  # All percentages are compositions of the selected extracellular CAZyme pool.
  d <- d %>% mutate(Percent = .data[[metric]]) %>% arrange(Station, Kingdom_plot, Depth) %>%
    group_by(Station, Kingdom_plot) %>% mutate(Segment = cumsum(!is.finite(Percent))) %>% ungroup()
  oxygen_max <- if (nrow(oxygen)) positive_limit(oxygen$Value) else 1
  chla_max <- if (nrow(chla)) positive_limit(chla$Value) else 1
  p <- ggplot()
  if (nrow(oxygen)) p <- p + geom_path(data = oxygen,
    aes(Value / oxygen_max * 100, Depth, group = Station), color = OXYGEN_COLOR, linewidth = .6)
  if (nrow(chla)) p <- p + geom_path(data = chla,
    aes(Value / chla_max * 100, Depth, group = Station), color = CHLA_COLOR, linewidth = .6)
  p <- p + geom_path(data = d,
      aes(Percent, Depth, color = Kingdom_plot, group = interaction(Station, Kingdom_plot, Segment)),
      linewidth = 1.05, na.rm = TRUE) +
    geom_point(data = filter(d, Depth <= max_depth), aes(Percent, Depth, color = Kingdom_plot),
      size = 2.2, na.rm = TRUE) +
    facet_wrap(~Station, nrow = 1, drop = FALSE, axes = "all_y", axis.labels = "all_y") +
    scale_color_manual(values = colors, name = NULL) +
    scale_y_reverse(breaks = if (max_depth <= 500) seq(0, max_depth, 100) else seq(0, max_depth, 1000),
      expand = expansion(mult = c(0, 0))) +
    labs(y = "Depth (m)") + theme_classic(base_size = BASE_SIZE) + theme(
      strip.placement = "outside", strip.background = element_rect(fill = "grey85", color = NA),
      strip.text = element_text(face = "bold", margin = margin(5, 5, 5, 5)),
      axis.text = element_text(color = "black"), axis.title = element_text(face = "bold"),
      panel.spacing.x = grid::unit(1, "lines"), legend.position = "right",
      plot.margin = margin(12, 16, 8, 12))
  oxygen_axis <- if (nrow(oxygen)) sec_axis(~. * oxygen_max / 100,
    name = expression("Oxygen (" * mu * "mol kg"^{-1} * ")"),
    breaks = breaks_pretty(n = 4), labels = label_number(accuracy = 1)) else waiver()
  top_label <- if (metric == "Total_percent") "Total kingdom abundance (%)" else "Mean kingdom abundance (%)"
  p <- p + scale_x_continuous(name = top_label, position = "top", limits = c(0, 100),
    breaks = seq(0, 100, 25), labels = label_number(accuracy = .1),
    expand = expansion(mult = c(0, 0)), sec.axis = oxygen_axis) +
    coord_cartesian(ylim = c(max_depth, 0))
  if (nrow(oxygen)) p <- p + theme(
    axis.title.x.bottom = element_text(color = OXYGEN_COLOR, margin = margin(t = 6)),
    axis.text.x.bottom = element_text(color = OXYGEN_COLOR),
    axis.line.x.bottom = element_line(color = OXYGEN_COLOR),
    axis.ticks.x.bottom = element_line(color = OXYGEN_COLOR))
  g <- ggplotGrob(p)
  if (nrow(chla)) g <- add_axis(g, axis_scaffold(100, chla_max,
    expression("Chlorophyll a (" * mu * "g L"^{-1} * ")"), CHLA_COLOR, "bottom", scientific = FALSE), "bottom")
  save_figure(g, output_stem)
}

# ============================== RUN ==============================
annotation <- read_annotations(CAZY_FILE)
message("Unique extracellular CAZyme annotation genes: ", nrow(annotation))
counts <- read_count_subset(COUNTS_FILE, annotation$Gene)
writeLines(setdiff(annotation$Gene, counts$Gene), paste0(stem("genes_missing_IS_counts"), ".txt"))
write_tsv(counts, paste0(stem("IS_counts_subset"), ".tsv"))
message("Annotation genes found in IS counts: ", nrow(counts))
samples <- names(counts)[str_detect(names(counts), "^PS[1235][-._]cast")]
if (!length(samples)) stop("No PS sample columns in IS table.")
if (!all(c("LCA_kingdom", "LCA_phylum") %in% names(counts))) {
  stop("Counts table requires LCA_kingdom and LCA_phylum.")
}
wholly_missing <- Reduce(`&`, lapply(counts[samples], function(v) is.na(v) | trimws(v) %in% c("", "NA", "-")))
writeLines(counts$Gene[wholly_missing], paste0(stem("genes_without_abundance"), ".txt"))
counts <- counts[!wholly_missing, , drop = FALSE]
if (!nrow(counts)) stop("No CAZyme genes have abundance data.")
for (s in samples) {
  counts[[s]] <- suppressWarnings(as.numeric(counts[[s]]))
  if (any(!is.finite(counts[[s]]) | counts[[s]] < 0)) stop("Missing/invalid/negative abundance in ", s)
}
x <- counts %>% left_join(annotation, by = "Gene", suffix = c("", "_dbCAN"))
mat <- as.matrix(x[samples])
fungal <- taxon(x, "Fungi") | tolower(replace_na(x$LCA_phylum, "")) %in% tolower(FUNGAL_PHYLA)
prok <- taxon(x, "Bacteria|Archaea")
euk <- taxon(x, "Eukaryota|Eukarya")
if (any(prok & (fungal | euk))) stop("Conflicting prokaryotic/eukaryotic taxonomy.")
other_euk <- euk & !fungal & !prok
x$Broad_group <- case_when(prok ~ "Prokaryotes", fungal ~ "Fungi", other_euk ~ "Other eukaryotes", TRUE ~ "Unclassified")

# Preserve the original taxonomy, and apply the requested rule in a separate
# plotting column: eukaryotic + any assigned lower rank + no kingdom -> Protista.
# Lower ranks are phylum, class, order, family, genus, and species.
has_kingdom <- has_assignment(x$LCA_kingdom)
lower_taxonomy_cols <- intersect(
  c("LCA_phylum", "LCA_class", "LCA_order", "LCA_family", "LCA_genus", "LCA_species"), names(x))
has_lower_taxonomy <- Reduce(`|`, lapply(x[lower_taxonomy_cols], has_assignment),
                            init = rep(FALSE, nrow(x)))
protista <- euk & has_lower_taxonomy & !has_kingdom
x$Kingdom_plot <- case_when(
  has_kingdom ~ trimws(x$LCA_kingdom),
  protista ~ "Protista",
  TRUE ~ "Unclassified"
)
x$Kingdom_assignment <- case_when(
  has_kingdom ~ "Original LCA_kingdom",
  protista ~ "Eukaryotic with lower-rank taxonomy but no kingdom",
  TRUE ~ "No kingdom assignment"
)
x$Sum_across_samples <- rowSums(mat)
x$Mean_transcripts_per_mL <- rowMeans(mat)
write_tsv(x, paste0(stem("annotations_abundances_taxonomy"), ".tsv"))
write_csv(x %>% count(Broad_group, Kingdom_plot, name = "Number_of_genes"),
          paste0(stem("gene_counts_by_taxonomy"), ".csv"))
top3 <- x %>% filter(Broad_group == "Other eukaryotes", Sum_across_samples > 0) %>%
  arrange(desc(Sum_across_samples), Gene) %>% slice_head(n = 3) %>%
  mutate(Rank = row_number()) %>% select(Rank, Gene, Sum_across_samples, Mean_transcripts_per_mL,
    Kingdom_plot, any_of(TAX_COLS), any_of(setdiff(names(annotation), "Gene")))
write_tsv(top3, paste0(stem("top3_other_euk_genes_taxonomy"), ".tsv"))
print(as.data.frame(top3), row.names = FALSE)

meta <- sample_metadata(samples)
write_csv(meta, paste0(stem("sample_metadata"), ".csv"))
abundances <- bind_rows(lapply(GROUPS, function(g) tibble(
  Sample = samples, Group = g, Abundance = colSums(mat[x$Broad_group == g, , drop = FALSE])
))) %>% left_join(meta, by = "Sample")
write_csv(abundances, paste0(stem("abundance_by_sample"), ".csv"))
profiles <- abundances %>% group_by(Station, Depth, Group) %>% summarise(
  n_samples = n(), Abundance = mean(Abundance), .groups = "drop")
write_csv(profiles, paste0(stem("abundance_by_depth"), ".csv"))
oxygen <- read_environment(ENVIRONMENT_DIR, "oxygen")
chla <- read_environment(ENVIRONMENT_DIR, "chla")
if (nrow(oxygen)) write_csv(oxygen, paste0(stem("oxygen_profile_used"), ".csv")) else
  message("No oxygen profiles found; omitting oxygen overlay.")
if (nrow(chla)) write_csv(chla, paste0(stem("chla_profile_used"), ".csv")) else
  message("No chlorophyll profiles found; omitting chlorophyll overlay.")
for (separate_fungi in c(FALSE, TRUE)) {
  mode <- if (separate_fungi) "fungi_separate_top_axis" else "shared_axis"
  for (depth_view in c("full_depth", "top500m")) {
    max_depth <- if (depth_view == "top500m") 500 else max(meta$Depth)
    profile_figure(profiles, oxygen, chla, max_depth, separate_fungi,
      "ribo0 extracellular CAZymes", stem(paste0("abundance_", mode, "_", depth_view)))
  }
}

# ======================== KINGDOM COMPOSITION =====================
kingdom_mat <- rowsum(mat, group = x$Kingdom_plot, reorder = TRUE)
sample_totals <- colSums(kingdom_mat)
defined_samples <- sample_totals > 0
writeLines(samples[!defined_samples], paste0(stem("zero_total_samples"), ".txt"))
if (!any(defined_samples)) stop("All selected CAZyme abundances are zero; percentages are undefined.")
percent_mat <- matrix(NA_real_, nrow = nrow(kingdom_mat), ncol = ncol(kingdom_mat), dimnames = dimnames(kingdom_mat))
percent_mat[, defined_samples] <- 100 * sweep(kingdom_mat[, defined_samples, drop = FALSE],
                                             2, sample_totals[defined_samples], "/")
summary <- tibble(
  Kingdom_plot = rownames(kingdom_mat),
  Sum_across_samples = rowSums(kingdom_mat),
  Mean_transcripts_per_mL = rowMeans(kingdom_mat),
  Total_percent = 100 * rowSums(kingdom_mat) / sum(kingdom_mat),
  Mean_percent = rowMeans(percent_mat, na.rm = TRUE),
  Number_of_defined_samples = sum(defined_samples)
) %>% arrange(desc(Total_percent), Kingdom_plot)
write_csv(summary, paste0(stem("kingdom_composition_summary"), ".csv"))

kingdom_order <- summary$Kingdom_plot
kingdom_colors <- setNames(hue_pal()(length(kingdom_order)), kingdom_order)
fixed_colors <- c(fungi = "red3", protista = "#D55E00", metazoa = "#0072B2",
  viridiplantae = "#009E73", bacteria = "#332288", archaea = "#AA4499", unclassified = "grey65")
for (kingdom in kingdom_order) {
  key <- tolower(kingdom)
  if (key %in% names(fixed_colors)) kingdom_colors[kingdom] <- fixed_colors[[key]]
}
write_csv(tibble(Kingdom_plot = names(kingdom_colors), Color = unname(kingdom_colors)),
          paste0(stem("kingdom_colors"), ".csv"))
kingdom_pie(summary, "Total_percent", kingdom_colors, stem("kingdom_pie_total_percent"))
kingdom_pie(summary, "Mean_percent", kingdom_colors, stem("kingdom_pie_mean_percent"))

kingdom_samples <- as_tibble(kingdom_mat, rownames = "Kingdom_plot") %>%
  pivot_longer(-Kingdom_plot, names_to = "Sample", values_to = "Abundance") %>%
  mutate(Sample_total = unname(sample_totals[Sample]),
         Percent = if_else(Sample_total > 0, 100 * Abundance / Sample_total, NA_real_)) %>%
  left_join(meta, by = "Sample")
write_csv(kingdom_samples, paste0(stem("kingdom_abundance_percent_by_sample"), ".csv"))

# Each kingdom has an explicit row in every sample, including measured zeros.
# At a given station/depth, total % pools abundances across the samples;
# mean % averages their percentages, omitting only undefined zero-total samples.
kingdom_depth <- kingdom_samples %>% group_by(Station, Depth, Kingdom_plot) %>% summarise(
  Number_of_samples = n(), Number_of_defined_samples = sum(is.finite(Percent)),
  Sum_abundance = sum(Abundance), Mean_abundance = mean(Abundance),
  Sum_sample_totals = sum(Sample_total),
  Total_percent = if (Sum_sample_totals > 0) 100 * Sum_abundance / Sum_sample_totals else NA_real_,
  Mean_percent = if (all(is.na(Percent))) NA_real_ else mean(Percent, na.rm = TRUE),
  .groups = "drop")
write_csv(kingdom_depth, paste0(stem("kingdom_abundance_percent_by_depth"), ".csv"))
for (metric in c("Total_percent", "Mean_percent")) {
  for (depth_view in c("full_depth", "top500m")) {
    max_depth <- if (depth_view == "top500m") 500 else max(meta$Depth)
    kingdom_profile(kingdom_depth, metric, oxygen, chla, max_depth, kingdom_colors,
      stem(paste0("kingdom_", tolower(metric), "_", depth_view)))
  }
}

# Composition checks include Unclassified, so each defined composition sums to 100%.
stopifnot(abs(sum(summary$Total_percent) - 100) < 1e-6,
          abs(sum(summary$Mean_percent) - 100) < 1e-6)
checks <- kingdom_depth %>% group_by(Station, Depth) %>% summarise(
  Total_sum = if (all(is.na(Total_percent))) NA_real_ else sum(Total_percent),
  Mean_sum = if (all(is.na(Mean_percent))) NA_real_ else sum(Mean_percent), .groups = "drop")
stopifnot(all(abs(checks$Total_sum - 100) < 1e-6, na.rm = TRUE),
          all(abs(checks$Mean_sum - 100) < 1e-6, na.rm = TRUE))
write_csv(checks, paste0(stem("kingdom_percentage_checks"), ".csv"))
message("Finished. Figures and tables: ", normalizePath(OUTDIR))

