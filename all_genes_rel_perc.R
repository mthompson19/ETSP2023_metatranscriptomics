# All-gene IS transcript composition depth profiles for ribo0 and polyA.
# Run: Rscript all_genes_relative_percent_profiles.R
# Per sample: 100 * group transcript abundance / ALL gene transcript abundance.
# Groups: fungi, prokaryotes and other eukaryotes. Unclassified transcripts
# remain in the denominator and are exported separately.
# Percentages are calculated per sample, then averaged at equal station/depth.
# Full-depth and top-500-m PNG/SVG figures; no captions or explanatory notes.
# The large count tables are streamed in chunks. Cached group totals are reused
# when the source file and taxonomy classification settings have not changed.
# Assumes the input IS table has one row per gene.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(scales)
})
if (packageVersion("ggplot2") < "3.5.0") stop("ggplot2 >= 3.5.0 is required.")
if (!requireNamespace("gtable", quietly = TRUE)) stop("Install the gtable package.")

# ============================ SETTINGS ============================
RIBO_DIR <- "/work/mat19/ETSP23/ribo0_RNA/all_ribo0"
POLYA_DIR <- "/work/mat19/ETSP23/polyA_RNA/all_polyA"
DATASETS <- list(
  ribo0_all_genes = list(
    input = file.path(RIBO_DIR, "IS_conversion/gene_counts_length_IS_by_gene_tax.tsv"),
    environment_dir = file.path(RIBO_DIR, "IS_conversion"),
    outdir = file.path(RIBO_DIR, "IS_conversion/all_gene_relative_percent_profiles")
  ),
  polyA_all_genes = list(
    input = file.path(POLYA_DIR, "gene_counts_length_polyA_IS_by_gene_tax.tsv"),
    environment_dir = file.path(POLYA_DIR, "physchem"),
    outdir = file.path(POLYA_DIR, "all_gene_relative_percent_profiles")
  )
)
RUN_DATASETS <- c("ribo0_all_genes", "polyA_all_genes")
# For ribo0 only:
# RUN_DATASETS <- "ribo0_all_genes"
USE_TOTALS_CACHE <- TRUE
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

read_all_gene_percentages <- function(path, stem) {
  if (!file.exists(path)) stop("All-gene IS table not found: ", path)
  # Cache totals, not the millions of gene records. Changes to the source file
  # or classification settings automatically invalidate this cache.
  info <- file.info(path)
  signature <- list(path = normalizePath(path), size = unname(info$size),
    modified = as.numeric(info$mtime), fungal_phyla = FUNGAL_PHYLA,
    taxonomy_columns = TAX_COLS, groups = GROUPS, taxonomy_rule_version = 1L)
  cache_path <- paste0(stem, "_totals_cache.rds")
  cached <- if (USE_TOTALS_CACHE && file.exists(cache_path)) readRDS(cache_path) else NULL
  all_groups <- c(GROUPS, "Unclassified")
  if (!is.null(cached) && identical(cached$signature, signature)) {
    message("Using cached all-gene transcript totals.")
    totals <- cached$totals
    sample_totals <- cached$sample_totals
    gene_counts <- cached$gene_counts
    rows_read <- cached$rows_read
    samples <- cached$samples
  } else {
    nms <- names(read_tsv(path, n_max = 0, col_types = cols(.default = col_character()),
      name_repair = "minimal", progress = FALSE))
    if (anyDuplicated(nms)) stop("Duplicate headers in ", path)
    normalized <- tolower(gsub("[^A-Za-z0-9]", "", nms))
    id_index <- which(normalized %in% c("gene", "geneid", "proteinid", "acc", "targetid"))
    if (!length(id_index)) stop("Cannot find the gene-ID column in ", path)
    id <- nms[id_index[1]]
    samples <- nms[str_detect(nms, "^PS[1235][-._]cast")]
    if (!length(samples)) stop("No sample abundance columns in ", path)
    tax_cols <- intersect(TAX_COLS, nms)
    if (!length(tax_cols)) stop("No recognized taxonomy columns in ", path)
    selected <- unique(c(id, tax_cols, samples))
    types <- do.call(cols_only, setNames(rep(list(col_character()), length(selected)), selected))
    totals <- matrix(0, nrow = length(all_groups), ncol = length(samples),
      dimnames = list(all_groups, samples))
    sample_totals <- setNames(rep(0, length(samples)), samples)
    gene_counts <- setNames(rep(0, length(all_groups)), all_groups)
    rows_read <- 0
    callback <- SideEffectChunkCallback$new(function(chunk, pos) {
      names(chunk)[names(chunk) == id] <- "Gene"
      chunk$Gene <- trimws(chunk$Gene)
      if (anyNA(chunk$Gene) || any(chunk$Gene == "") || anyDuplicated(chunk$Gene)) {
        stop("Empty/duplicate gene IDs within the chunk starting at row ", pos)
      }
      mat <- do.call(cbind, lapply(samples, function(s) {
        v <- suppressWarnings(as.numeric(chunk[[s]]))
        bad <- !is.finite(v) | v < 0
        if (any(bad)) stop("Missing, nonnumeric or negative abundance in ", s,
          " near row ", pos, ". Example IDs: ", paste(head(chunk$Gene[bad], 5), collapse = ", "))
        v
      }))
      colnames(mat) <- samples
      fungal <- taxon(chunk, "Fungi")
      if ("LCA_phylum" %in% names(chunk)) fungal <- fungal |
        tolower(replace_na(chunk$LCA_phylum, "")) %in% tolower(FUNGAL_PHYLA)
      prok <- taxon(chunk, "Bacteria|Archaea")
      if (any(prok & fungal)) stop("Conflicting fungal/prokaryotic taxonomy near row ", pos)
      other_euk <- taxon(chunk, "Eukaryota|Eukarya") & !fungal & !prok
      masks <- list("Prokaryotes" = prok, "Other eukaryotes" = other_euk,
        "Fungi" = fungal, "Unclassified" = !(prok | other_euk | fungal))
      for (g in all_groups) {
        totals[g, ] <<- totals[g, ] + colSums(mat[masks[[g]], , drop = FALSE])
        gene_counts[g] <<- gene_counts[g] + sum(masks[[g]])
      }
      sample_totals <<- sample_totals + colSums(mat)
      rows_read <<- rows_read + nrow(chunk)
      if ((pos - 1) %% 1000000 == 0) {
        message("All-gene rows scanned: ", format(rows_read, big.mark = ","))
      }
    })
    message("Scanning the full IS table in chunks: ", path)
    invisible(read_tsv_chunked(path, callback, chunk_size = CHUNK_SIZE,
      col_types = types, quote = "", progress = FALSE))
    if (!rows_read) stop("All-gene table contains no data rows.")
    if (USE_TOTALS_CACHE) saveRDS(list(signature = signature, totals = totals,
      sample_totals = sample_totals, gene_counts = gene_counts,
      rows_read = rows_read, samples = samples), cache_path)
  }
  if (!any(sample_totals > 0)) stop("All transcript abundances are zero; percentages are undefined.")
  if (any(abs(colSums(totals) - sample_totals) > 1e-8 * pmax(1, sample_totals))) {
    stop("Classified plus unclassified transcript totals differ from the full-table totals.")
  }
  meta <- sample_metadata(samples)
  audit <- tibble(
    Sample = samples,
    Total_transcripts_per_mL = as.numeric(sample_totals),
    Unclassified_transcripts_per_mL = as.numeric(totals["Unclassified", ]),
    Classified_transcripts_per_mL = as.numeric(sample_totals - totals["Unclassified", ]),
    Unclassified_percent = if_else(sample_totals > 0,
      100 * totals["Unclassified", ] / sample_totals, NA_real_)
  ) %>% left_join(meta, by = "Sample")
  percentages <- bind_rows(lapply(GROUPS, function(g) tibble(
    Sample = samples, Group = g,
    Group_transcripts_per_mL = as.numeric(totals[g, ]),
    Total_transcripts_per_mL = as.numeric(sample_totals),
    Percent = if_else(sample_totals > 0, 100 * totals[g, ] / sample_totals, NA_real_)
  ))) %>% left_join(meta, by = "Sample")
  check <- percentages %>% group_by(Sample) %>% summarise(
    Classified_percent = if (all(is.na(Percent))) NA_real_ else sum(Percent),
    .groups = "drop") %>% left_join(audit %>% select(Sample, Unclassified_percent), by = "Sample")
  if (any(abs(check$Classified_percent + check$Unclassified_percent - 100) > 1e-6, na.rm = TRUE)) {
    stop("Taxonomic percentages do not sum to 100% including unclassified transcripts.")
  }
  write_csv(as_tibble(totals, rownames = "Group"), paste0(stem, "_group_transcript_totals.csv"))
  write_csv(tibble(Group = all_groups, Number_of_gene_rows = unname(gene_counts[all_groups])),
            paste0(stem, "_gene_counts.csv"))
  write_csv(tibble(Source_file = normalizePath(path), Gene_rows_scanned = rows_read),
            paste0(stem, "_source.csv"))
  list(percentages = percentages, meta = meta, audit = audit, check = check)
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
axis_scaffold <- function(main_max, value_max, title, color, side) {
  ticks <- pretty(c(0, value_max), n = 4)
  ticks <- ticks[ticks >= 0 & ticks <= value_max]
  labels <- label_number()(ticks)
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

percent_profile <- function(profile, oxygen, chla, max_depth, output_stem) {
  profile <- profile %>% arrange(Station, Group, Depth) %>% group_by(Station, Group) %>%
    mutate(Segment = cumsum(!is.finite(Percent))) %>% ungroup()
  oxygen_max <- if (nrow(oxygen)) positive_limit(oxygen$Value) else 1
  chla_max <- if (nrow(chla)) positive_limit(chla$Value) else 1
  p <- ggplot()
  if (nrow(oxygen)) p <- p + geom_path(data = oxygen,
    aes(Value / oxygen_max * 100, Depth, group = Station), color = OXYGEN_COLOR, linewidth = .8)
  if (nrow(chla)) p <- p + geom_path(data = chla,
    aes(Value / chla_max * 100, Depth, group = Station), color = CHLA_COLOR, linewidth = .8)
  p <- p + geom_path(data = profile,
      aes(Percent, Depth, color = Group, group = interaction(Station, Group, Segment)),
      linewidth = 1.1, na.rm = TRUE) +
    geom_point(data = filter(profile, Depth <= max_depth), aes(Percent, Depth, color = Group),
      size = 2.5, na.rm = TRUE) +
    facet_wrap(~Station, nrow = 1, drop = FALSE, axes = "all_y", axis.labels = "all_y") +
    scale_color_manual(values = GROUP_COLORS, breaks = GROUPS, name = NULL) +
    scale_y_reverse(breaks = if (max_depth <= 500) seq(0, max_depth, 100) else seq(0, max_depth, 1000),
      expand = expansion(mult = c(0, 0))) +
    labs(y = "Depth (m)") + theme_classic(base_size = BASE_SIZE) + theme(
      strip.placement = "outside",
      strip.background = element_rect(fill = "grey85", color = NA),
      strip.text = element_text(face = "bold", size = BASE_SIZE, margin = margin(5, 5, 5, 5)),
      axis.text = element_text(color = "black"), axis.title = element_text(face = "bold"),
      panel.spacing.x = grid::unit(1, "lines"), legend.position = "right",
      plot.margin = margin(12, 16, 8, 12))
  oxygen_axis <- if (nrow(oxygen)) sec_axis(~. * oxygen_max / 100,
    name = expression("Oxygen (" * mu * "mol kg"^{-1} * ")"),
    breaks = breaks_pretty(n = 4), labels = label_number(accuracy = 1)) else waiver()
  p <- p + scale_x_continuous(name = "Relative transcript abundance (%)", position = "top",
    limits = c(0, 100), breaks = seq(0, 100, 25), labels = label_number(accuracy = .1),
    expand = expansion(mult = c(0, 0)), sec.axis = oxygen_axis) +
    coord_cartesian(ylim = c(max_depth, 0))
  if (nrow(oxygen)) p <- p + theme(
    axis.title.x.bottom = element_text(color = OXYGEN_COLOR, margin = margin(t = 6)),
    axis.text.x.bottom = element_text(color = OXYGEN_COLOR),
    axis.line.x.bottom = element_line(color = OXYGEN_COLOR),
    axis.ticks.x.bottom = element_line(color = OXYGEN_COLOR))
  g <- ggplotGrob(p)
  if (nrow(chla)) g <- add_axis(g, axis_scaffold(100, chla_max,
    expression("Chlorophyll a (" * mu * "g L"^{-1} * ")"), CHLA_COLOR, "bottom"), "bottom")
  save_figure(g, output_stem)
}

# ============================== RUN ==============================
if (anyDuplicated(RUN_DATASETS) || !all(RUN_DATASETS %in% names(DATASETS))) {
  stop("RUN_DATASETS must contain unique names from DATASETS.")
}
for (dataset in RUN_DATASETS) {
  if (!file.exists(DATASETS[[dataset]]$input)) stop("Missing input for ", dataset, ": ",
    DATASETS[[dataset]]$input, "\nEdit SETTINGS or remove that dataset from RUN_DATASETS.")
}
for (dataset in RUN_DATASETS) {
  cfg <- DATASETS[[dataset]]
  message("\nProcessing ", dataset)
  dir.create(cfg$outdir, recursive = TRUE, showWarnings = FALSE)
  stem <- function(suffix) file.path(cfg$outdir, paste0(dataset, "_", suffix))
  obj <- read_all_gene_percentages(cfg$input, stem("input"))
  write_csv(obj$percentages, paste0(stem("relative_percent_by_sample"), ".csv"))
  write_csv(obj$audit, paste0(stem("denominators_and_unclassified"), ".csv"))
  write_csv(obj$check, paste0(stem("percentage_checks"), ".csv"))
  write_csv(obj$meta, paste0(stem("sample_metadata"), ".csv"))
  writeLines(obj$audit$Sample[obj$audit$Total_transcripts_per_mL == 0],
             paste0(stem("zero_total_samples"), ".txt"))
  profiles <- obj$percentages %>% group_by(Station, Depth, Group) %>% summarise(
    Number_of_samples = n(), Number_of_defined_samples = sum(is.finite(Percent)),
    Percent = if (all(is.na(Percent))) NA_real_ else mean(Percent, na.rm = TRUE), .groups = "drop")
  write_csv(profiles, paste0(stem("relative_percent_by_depth"), ".csv"))
  oxygen <- read_environment(cfg$environment_dir, "oxygen")
  chla <- read_environment(cfg$environment_dir, "chla")
  if (nrow(oxygen)) write_csv(oxygen, paste0(stem("oxygen_profile_used"), ".csv")) else
    message("No oxygen profiles found; omitting oxygen overlay.")
  if (nrow(chla)) write_csv(chla, paste0(stem("chla_profile_used"), ".csv")) else
    message("No chlorophyll profiles found; omitting chlorophyll overlay.")
  for (view in c("full_depth", "top500m")) {
    max_depth <- if (view == "top500m") 500 else max(obj$meta$Depth)
    percent_profile(profiles, oxygen, chla, max_depth, stem(paste0("relative_percent_", view)))
  }
  message("Finished ", dataset, ". Figures and tables: ", normalizePath(cfg$outdir))
}

