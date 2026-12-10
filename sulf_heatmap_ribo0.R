# SulfAtlas BLAST/HMM intersection, IS abundance subsets, allocation profiles,
# and square subfamily heatmaps. Run from all_annotation:
#   Rscript sulfatase_allocation_heatmaps.R
# Requires dplyr, tidyr, readr, stringr, ggplot2 >= 3.5.0, scales, gtable.
# Missing count-table IDs are reported and excluded from abundance plots.
# Uses extracellular ID lists already filtered with DeepLoc/DeepLocPro:
# Extracellular > 0.70 and >= 0.10 above all other localizations.
# Fragment hits are retained if they passed that localization filter.
# Allocation = extracellular sulfatase abundance / ALL group transcripts * 100.
# Intersection means the same gene has a hit in both methods, not that
# BLAST and HMM necessarily assign the same subfamily.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(scales)
})
if (packageVersion("ggplot2") < "3.5.0") stop("ggplot2 >= 3.5.0 is required.")

BASE_DIR <- "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/all_annotation"
BLAST_FILE <- file.path(BASE_DIR, "PF00884_vs_sulfatlas.tsv")
HMM_FILE <- file.path(BASE_DIR, "sulfatlashmm_results_116e7994-b6e1-4820-ab96-e85151195d07.csv")
COUNTS_FILE <- file.path(BASE_DIR, "../IS_conversion/gene_counts_length_IS_by_gene_tax.tsv")
EUK_EXTRACELLULAR_IDS <- file.path(BASE_DIR, "deeploc_sulfatases_eukaryotes",
                                  "sulfatase_euk_extracellular_gene_ids.txt")
PROK_EXTRACELLULAR_IDS <- file.path(BASE_DIR, "deeplocpro_sulfatases_prokaryotes",
                                   "sulfatase_prok_extracellular_gene_ids.txt")
OUTDIR <- file.path(BASE_DIR, "sulfatase_extracellular_allocation_heatmaps")
ENVIRONMENT_DIR <- file.path(BASE_DIR, "../IS_conversion")
METADATA_FILE <- NULL # Set to the full sample_metadata.csv path if needed.
METADATA_CANDIDATES <- c(
  file.path(BASE_DIR, "sample_metadata.csv"),
  file.path(BASE_DIR, "../sample_metadata.csv"),
  file.path(ENVIRONMENT_DIR, "sample_metadata.csv")
)
BLAST_EVALUE_MAX <- 1e-5
REQUIRE_SUBFAMILY_AGREEMENT <- FALSE
# No additional HMM E-value/coverage/confidence cutoff is imposed.
# All valid reported HMM assignments, including probable fragments, are kept.
TOP_N <- 30L
HEATMAP_CELL_PT <- 16
HEATMAP_LEGEND_TITLE_GAP_PT <- 40 # Increase to move the title farther left of the color bar.
CHUNK_SIZE <- 25000L
DPI <- 300
BASE_SIZE <- 16
ZERO_COLOR <- "grey55"
STATIONS <- c("PS1", "PS2", "PS3", "PS5")
OXYGEN_GROUPS <- c("Surface", "Upper_Oxycline", "Interface", "Anoxic", "Lower_Oxycline", "Deep")
OXYGEN_LABELS <- c(Surface = "Surface", Upper_Oxycline = "Upper Oxycline",
  Interface = "Interface", Anoxic = "Anoxic", Lower_Oxycline = "Lower Oxycline", Deep = "Deep")
OXYGEN_GROUP_COLORS <- c(Surface = "lightblue2", Upper_Oxycline = "orange2",
  Interface = "green3", Anoxic = "blue4", Lower_Oxycline = "hotpink2", Deep = "grey55")
HEATMAP_EXCLUDE_DEEP <- FALSE
HEATMAP_EXCLUDE_PS3_1000M <- FALSE
INCLUDE_ENVIRONMENT <- TRUE
OXYGEN_COLOR <- "#0072B2"
CHLA_COLOR <- "#009E73"
GROUP_COLORS <- c("All taxa" = "black", "Fungi" = "red3",
                 "Prokaryotes" = "#332288", "Other eukaryotes" = "#D55E00")
FUNGAL_PHYLA <- c("Ascomycota", "Chytridiomycota", "Basidiomycota",
  "Mucoromycota", "Zoopagomycota", "Blastocladiomycota", "Microsporidia",
  "Cryptomycota", "Olpidiomycota")
TAX_COLS <- c("assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
  "LCA_phylum", "LCA_class", "LCA_order", "LCA_family", "LCA_genus", "LCA_species")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
stem <- function(x) file.path(OUTDIR, paste0("ribo0_extracellular_sulfatase_", x))

resolve_file <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (!length(hit)) stop("File not found. Check the path(s) at the top of the script:\n",
                         paste(paths, collapse = "\n"))
  hit[1]
}

header <- function(path) {
  names(read_tsv(path, n_max = 0, col_types = cols(.default = col_character()),
                 name_repair = "minimal", progress = FALSE))
}

gene_column <- function(names) {
  normalized <- tolower(gsub("[^a-zA-Z0-9]", "", names))
  i <- which(normalized %in% c("gene", "geneid", "proteinid", "acc", "targetid"))
  if (!length(i)) stop("Cannot identify a gene-ID column. Columns: ", paste(names, collapse = ", "))
  names[i[1]]
}

sample_key <- function(x) tolower(gsub("_+", "_", gsub("[.-]", "_", x)))
sample_columns <- function(names) names[str_detect(names, "^PS[1235][-._]cast")]

taxon <- function(x, pattern) {
  available <- intersect(TAX_COLS, names(x))
  if (!length(available)) stop("No recognized taxonomy columns in an input table.")
  Reduce(`|`, lapply(available, function(col) {
    str_detect(replace_na(as.character(x[[col]]), ""),
      regex(paste0("(^|[^A-Za-z])(", pattern, ")([^A-Za-z]|$)"), ignore_case = TRUE))
  }))
}

group_masks <- function(x) {
  fungal <- taxon(x, "Fungi")
  if ("LCA_phylum" %in% names(x)) fungal <- fungal |
    tolower(replace_na(x$LCA_phylum, "")) %in% tolower(FUNGAL_PHYLA)
  prok <- taxon(x, "Bacteria|Archaea")
  if (any(fungal & prok)) stop("Conflicting fungal/prokaryotic taxonomy in input.")
  list(
    "All taxa" = rep(TRUE, nrow(x)),
    "Prokaryotes" = prok,
    "Fungi" = fungal,
    "Other eukaryotes" = taxon(x, "Eukaryota") & !fungal & !prok
  )
}

numeric_matrix <- function(x, samples, label) {
  values <- lapply(samples, function(s) {
    v <- suppressWarnings(as.numeric(x[[s]]))
    bad <- !is.finite(v) | v < 0
    if (any(bad)) stop("Missing, nonnumeric, or negative abundance in ", label,
      ", sample ", s, ". Example gene(s): ", paste(head(x$Gene[bad], 5), collapse = ", "),
      ". Missing abundance is not treated as zero.")
    v
  })
  m <- do.call(cbind, values)
  colnames(m) <- samples
  m
}

metadata <- function(samples) {
  out <- tibble(Sample = samples) %>% mutate(
    Station = factor(str_extract(Sample, "^PS[1235]"), levels = STATIONS),
    Cast = str_extract(Sample, "cast[0-9]+"),
    Depth = as.numeric(str_match(Sample, "cast[0-9]+[-._]([0-9]+(?:\\.[0-9]+)?)m")[, 2]),
    Replicate = str_remove(str_extract(Sample, "[-._]R[0-9]+(?=[-._]|$)"), "^[-._]"),
    Label = paste0(Cast, "-", Depth, "m", ifelse(is.na(Replicate), "", paste0("-", Replicate)))
  )
  if (anyNA(out$Depth)) stop("Cannot parse sample depth: ", paste(out$Sample[is.na(out$Depth)], collapse = ", "))
  out %>% arrange(Station, Depth, Sample)
}

save_grob <- function(grob, stem, width = 19, height = 9) {
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = DPI, bg = "white")
  tryCatch({grid::grid.newpage(); grid::grid.draw(grob)}, finally = dev.off())
  svg(paste0(stem, ".svg"), width = width, height = height, bg = "white")
  tryCatch({grid::grid.newpage(); grid::grid.draw(grob)}, finally = dev.off())
}

# Give every sample/family cell the same physical width and height,
# independently of the number of samples in each oxygen block. Save on a
# square canvas sized to fit the cells, labels, and legend without stretching.
save_square_heatmap <- function(p, stem, samples_per_group, n_family_rows) {
  grDevices::pdf(file = NULL)
  layout <- tryCatch({
    g <- ggplotGrob(p)
    panel_ids <- which(grepl("^panel", g$layout$name))
    panel_cols <- sort(unique(g$layout$l[panel_ids]))
    panel_rows <- unique(g$layout$t[panel_ids])
    if (length(panel_cols) != length(samples_per_group) || length(panel_rows) != 1) {
      stop("Cannot align heatmap panels for square cells.")
    }
    g$widths[panel_cols] <- grid::unit(as.numeric(samples_per_group) * HEATMAP_CELL_PT, "pt")
    # There is one physical cell row per displayed family; no annotation band.
    g$heights[panel_rows] <- grid::unit(n_family_rows * HEATMAP_CELL_PT, "pt")
    width <- grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE)
    height <- grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE)
    list(grob = g, side = max(width, height) + .15)
  }, finally = grDevices::dev.off())
  save_grob(layout$grob, stem, width = layout$side, height = layout$side)
}

canonical_sample_id <- function(x) {
  gsub("[^A-Za-z0-9]+", "", sub("_S[0-9]+$", "", as.character(x)))
}

oxygen_metadata <- function(meta, stem) {
  candidates <- if (!is.null(METADATA_FILE)) METADATA_FILE else METADATA_CANDIDATES
  path <- resolve_file(candidates)
  message("Oxygen-group metadata: ", path)
  m <- read_csv(path, col_types = cols(.default = col_character()),
                name_repair = "minimal", progress = FALSE)
  required <- c("sample_name", "Category", "station", "depth")
  if (!all(required %in% names(m))) stop("Metadata file must contain: ", paste(required, collapse = ", "))
  m <- m %>% filter(str_detect(sample_name, "^PS")) %>% transmute(
    Key = canonical_sample_id(sample_name), Oxygen = trimws(Category),
    Metadata_station = trimws(station), Metadata_depth = suppressWarnings(as.numeric(depth))
  ) %>% distinct()
  if (anyDuplicated(m$Key)) stop("Conflicting or repeated normalized sample IDs in ", path)
  mapped <- meta %>% mutate(Key = canonical_sample_id(Sample)) %>% left_join(m, by = "Key")
  if (anyNA(mapped$Oxygen)) stop("Samples not assigned an oxygen category in metadata: ",
                                paste(mapped$Sample[is.na(mapped$Oxygen)], collapse = ", "))
  mismatch <- is.na(mapped$Metadata_depth) | is.na(mapped$Metadata_station) |
    as.character(mapped$Station) != mapped$Metadata_station |
    mapped$Depth != mapped$Metadata_depth
  if (any(mismatch)) stop("Station/depth differs between sample names and oxygen metadata: ",
                         paste(mapped$Sample[mismatch], collapse = ", "))
  mapped <- mapped %>% mutate(Excluded_reason = case_when(
    HEATMAP_EXCLUDE_DEEP & Oxygen == "Deep" ~ "Deep category",
    HEATMAP_EXCLUDE_PS3_1000M & Station == "PS3" & Depth == 1000 ~ "PS3 1000 m",
    TRUE ~ ""
  ))
  unknown <- mapped$Excluded_reason == "" & !mapped$Oxygen %in% OXYGEN_GROUPS
  if (any(unknown)) stop("Unrecognized oxygen categories: ", paste(unique(mapped$Oxygen[unknown]), collapse = ", "))
  write_csv(mapped, paste0(stem, "_sample_assignments.csv"))
  keep <- mapped %>% filter(Excluded_reason == "") %>%
    mutate(Oxygen = factor(Oxygen, levels = OXYGEN_GROUPS))
  if (!nrow(keep)) stop("No samples remain for oxygen-group heatmaps.")
  sizes <- count(keep, Oxygen, name = "Number_of_samples", .drop = TRUE)
  write_csv(sizes, paste0(stem, "_sample_counts.csv"))
  print(sizes)
  keep
}

heatmap <- function(obj, oxygen_meta, fungal_only, stem) {
  mask <- if (fungal_only) obj$groups[["Fungi"]] else rep(TRUE, nrow(obj$data))
  family <- toupper(trimws(replace_na(obj$data$SulfAtlas_subfamily, "")))
  family[family %in% c("", "-", "NA")] <- "Unannotated"
  if (!any(mask)) {
    message("No fungal genes: skipping fungal heatmap.")
    return(invisible(NULL))
  }
  # First sum genes in each family within each retained sample.
  # Zeros are preserved; all retained samples contribute to each family total.
  summed <- rowsum(obj$matrix[mask, oxygen_meta$Sample, drop = FALSE],
                   group = family[mask], reorder = TRUE)
  totals <- rowSums(summed)
  ranked <- tibble(Family = rownames(summed), Total_transcripts = totals) %>%
    filter(Total_transcripts > 0) %>% arrange(desc(Total_transcripts), Family)
  write_csv(ranked, paste0(stem, "_family_ranking.csv"))
  if (!nrow(ranked)) {
    message("No positive abundance: skipping heatmap.")
    return(invisible(NULL))
  }
  selected <- head(ranked$Family, TOP_N)
  groups <- OXYGEN_GROUPS[OXYGEN_GROUPS %in% as.character(oxygen_meta$Oxygen)]
  # Rank rows globally, independently for all-taxa and fungi-only heatmaps.
  row_info <- head(ranked, TOP_N) %>% mutate(Abundance_rank = row_number())
  row_order <- row_info$Family
  write_csv(row_info, paste0(stem, "_selected_families.csv"))
  sample_meta <- oxygen_meta %>% arrange(Oxygen, Station, Depth, Sample) %>%
    mutate(Sample_label = gsub("[.-]", "_", sub("_S[0-9]+$", "", Sample)))
  sample_order <- sample_meta$Sample
  plot_data <- as_tibble(summed[row_order, sample_order, drop = FALSE], rownames = "Family") %>%
    pivot_longer(-Family, names_to = "Sample", values_to = "Absolute_transcripts_per_mL") %>%
    left_join(sample_meta %>% select(Sample, Oxygen, Station, Depth, Sample_label), by = "Sample") %>%
    left_join(row_info, by = "Family") %>% mutate(
      Family = factor(Family, levels = rev(row_order)),
      Sample = factor(Sample, levels = sample_order),
      Oxygen = factor(Oxygen, levels = groups),
      Log10_abundance_plus1 = log10(Absolute_transcripts_per_mL + 1),
      # Numeric data were validated above: NA here denotes genuine zeros only.
      Fill = if_else(Absolute_transcripts_per_mL > 0, Log10_abundance_plus1, NA_real_)
    )
  write_csv(plot_data, paste0(stem, "_data.csv"))
  write_csv(as_tibble(summed[row_order, sample_order, drop = FALSE], rownames = "Family"),
            paste0(stem, "_sample_abundance_matrix.csv"))
  write_csv(sample_meta, paste0(stem, "_sample_order.csv"))
  sizes <- table(sample_meta$Oxygen)
  group_labels <- setNames(unname(OXYGEN_LABELS[groups]), groups)
  p <- ggplot(plot_data, aes(Sample, Family, fill = Fill)) +
    geom_tile(color = "black", linewidth = .25, width = 1, height = 1) +
    facet_grid(. ~Oxygen, scales = "free_x", space = "free_x",
      labeller = labeller(Oxygen = as_labeller(group_labels))) +
    scale_x_discrete(labels = setNames(sample_meta$Sample_label, sample_meta$Sample),
      drop = TRUE, expand = expansion(add = .5)) +
    scale_y_discrete(limits = rev(row_order),
      expand = expansion(add = .5)) +
    scale_fill_viridis_c(option = "C", na.value = ZERO_COLOR, limits = c(0, NA),
      name = expression(log[10] * "(absolute transcripts per mL + 1)"),
      guide = guide_colorbar(title.position = "left", title.hjust = 0)) +
    labs(x = NULL, y = "SulfAtlas subfamily", title = NULL, subtitle = NULL, caption = NULL) +
    theme_minimal(base_size = BASE_SIZE) + theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 9, color = "black"),
      axis.text.y = element_text(size = 11, color = "black"),
      strip.text = element_text(face = "bold", size = 12),
      panel.spacing.x = grid::unit(.5, "lines"),
      panel.grid = element_blank(), legend.position = "bottom",
      plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank(),
      legend.title = element_text(hjust = 0, margin = margin(r = HEATMAP_LEGEND_TITLE_GAP_PT)),
      plot.margin = margin(15, 20, 15, 15))
  save_square_heatmap(p, stem, as.integer(sizes[groups]), length(selected))
  message("Globally abundance-ranked heatmap families displayed: ", length(selected),
          " (maximum requested: ", TOP_N, ")")
}

save_plot <- function(p, stem, width, height) {
  ggsave(paste0(stem, ".png"), p, width = width, height = height,
         dpi = DPI, bg = "white", limitsize = FALSE)
  svg(paste0(stem, ".svg"), width = width, height = height, bg = "white")
  tryCatch(print(p), finally = dev.off())
}

# Adds the chlorophyll bottom axis using the actual panel columns of the main
# grob. Pass whole ggplot objects here, never a standalone theme object.
add_lower_axis <- function(main, lower) {
  mg <- ggplotGrob(main)
  lg <- ggplotGrob(lower)
  axes <- which(grepl("^axis-b", lg$layout$name))
  axes <- axes[order(lg$layout$l[axes])]
  title <- which(lg$layout$name == "xlab-b")
  panels <- sort(unique(mg$layout$l[grepl("^panel", mg$layout$name)]))
  if (length(axes) != length(panels) || length(title) != 1) stop("Cannot align chlorophyll axes.")
  insert <- max(mg$layout$b[grepl("^axis-b", mg$layout$name) | mg$layout$name == "xlab-b"])
  axis_row <- unique(lg$layout$t[axes])
  if (length(axis_row) != 1) stop("Unexpected lower-axis layout.")
  mg <- gtable::gtable_add_rows(mg, lg$heights[axis_row], pos = insert)
  for (i in seq_along(axes)) mg <- gtable::gtable_add_grob(mg, lg$grobs[[axes[i]]],
    t = insert + 1, l = panels[i], r = panels[i], clip = "off")
  mg <- gtable::gtable_add_rows(mg, lg$heights[lg$layout$t[title]], pos = insert + 1)
  gtable::gtable_add_grob(mg, lg$grobs[[title]], t = insert + 2,
    l = min(panels), r = max(panels), clip = "off")
}

read_environment <- function(dirs, kind) {
  if (!INCLUDE_ENVIRONMENT) return(tibble())
  bind_rows(lapply(STATIONS, function(station) {
    candidates <- file.path(dirs, paste0(station, "_", kind, ".csv"))
    hit <- candidates[file.exists(candidates)]
    if (!length(hit)) return(tibble())
    x <- read_csv(hit[1], col_types = cols(.default = col_character()),
                  name_repair = "unique", progress = FALSE)
    d <- names(x)[tolower(trimws(names(x))) == "depth"]
    if (length(d) != 1) stop("Expected one Depth column: ", hit[1])
    cols <- setdiff(names(x), d)
    if (!length(cols)) stop("No environmental measurements: ", hit[1])
    out <- x %>% transmute(Depth = suppressWarnings(as.numeric(.data[[d]])),
      across(all_of(cols), ~suppressWarnings(parse_number(.x)))) %>%
      pivot_longer(-Depth, names_to = "Cast", values_to = "Value") %>%
      filter(is.finite(Depth), is.finite(Value), Depth >= 0) %>%
      group_by(Depth) %>% summarise(Value = mean(Value), .groups = "drop") %>%
      mutate(Station = factor(station, levels = STATIONS)) %>% arrange(Depth)
    if (!nrow(out)) stop("No valid environmental measurements: ", hit[1])
    out
  }))
}

profile_figure <- function(profile, groups, oxygen, chla, max_depth, stem) {
  profile <- profile %>% arrange(Station, Group, Depth) %>% group_by(Station, Group) %>%
    mutate(Segment = cumsum(!is.finite(Percent))) %>% ungroup()
  # Keep all data for paths; coordinate clipping interpolates across the 500-m
  # boundary without creating a measured point or extrapolating beyond data.
  peak <- suppressWarnings(max(profile$Percent, na.rm = TRUE))
  bio_max <- if (is.finite(peak) && peak > 0) peak * 1.08 else 1
  env_max <- function(x) if (!nrow(x)) 1 else max(c(1e-12, x$Value), na.rm = TRUE) * 1.05
  omax <- env_max(oxygen)
  cmax <- env_max(chla)
  p <- ggplot()
  if (nrow(oxygen)) p <- p + geom_path(data = oxygen,
    aes(x = Value / omax * bio_max, y = Depth, group = Station), color = OXYGEN_COLOR, linewidth = .8)
  if (nrow(chla)) p <- p + geom_path(data = chla,
    aes(x = Value / cmax * bio_max, y = Depth, group = Station), color = CHLA_COLOR, linewidth = .8)
  p <- p + geom_path(data = profile,
      aes(Percent, Depth, color = Group, group = interaction(Station, Group, Segment)),
      linewidth = 1.1, na.rm = TRUE) +
    geom_point(data = filter(profile, Depth <= max_depth), aes(Percent, Depth, color = Group),
               size = 2.5, na.rm = TRUE) +
    facet_wrap(~Station, nrow = 1, drop = FALSE, axes = "all_y", axis.labels = "all_y") +
    scale_color_manual(values = GROUP_COLORS, breaks = groups, name = NULL) +
    scale_y_reverse(breaks = if (max_depth <= 500) seq(0, max_depth, 100) else seq(0, max_depth, 1000),
                    expand = expansion(mult = c(0, 0))) +
    labs(y = "Depth (m)", caption = "Allocation is calculated per sample, then averaged at equal station/depth. A zero denominator is undefined. Lines are not extrapolated.") +
    theme_classic(base_size = BASE_SIZE) + theme(
      strip.placement = "outside", strip.background = element_rect(fill = "grey85", color = "black", linewidth = 0.5),
      strip.text = element_text(face = "bold", size = BASE_SIZE, margin = margin(b = 4)),
      axis.text = element_text(color = "black"), legend.position = "right",
      axis.title = element_text(face = "bold"), panel.spacing.x = grid::unit(1, "lines"),
      plot.margin = margin(10, 12, 5, 12)
    )
  extra_axis <- if (nrow(oxygen)) sec_axis(~. * omax / bio_max,
    name = expression("Oxygen (" * mu * "mol kg"^{-1} * ")"),
    breaks = breaks_pretty(n = 4), labels = label_number(accuracy = 1)) else waiver()
  p <- p + scale_x_continuous(name = "Extracellular-sulfatase allocation (%)", position = "top",
    limits = c(0, bio_max), breaks = breaks_pretty(n = 4), labels = label_scientific(digits = 2),
    expand = expansion(mult = c(0, 0)), sec.axis = extra_axis) +
    coord_cartesian(ylim = c(max_depth, 0))
  if (nrow(oxygen)) p <- p + theme(
    axis.title.x.bottom = element_text(color = OXYGEN_COLOR, margin = margin(t = 6)),
    axis.text.x.bottom = element_text(color = OXYGEN_COLOR),
    axis.line.x.bottom = element_line(color = OXYGEN_COLOR),
    axis.ticks.x.bottom = element_line(color = OXYGEN_COLOR))
  if (!nrow(chla)) {
    save_plot(p, stem, 19, 8.5)
  } else {
    ticks <- pretty(c(0, cmax), n = 4)
    ticks <- ticks[ticks >= 0 & ticks <= cmax]
    lower <- ggplot(tibble(Station = factor(STATIONS, levels = STATIONS), x = 0, y = 0), aes(x, y)) +
      geom_blank() + facet_grid(. ~Station, drop = FALSE) +
      scale_x_continuous(name = expression("Chlorophyll a (" * mu * "g L"^{-1} * ")"),
        limits = c(0, bio_max), breaks = ticks / cmax * bio_max,
        labels = label_number(accuracy = .1)(ticks), expand = expansion(mult = c(0, 0))) +
      theme_classic(base_size = BASE_SIZE) + theme(
        panel.spacing.x = grid::unit(1, "lines"),
        axis.title.x = element_text(color = CHLA_COLOR, face = "bold", margin = margin(t = 6)),
        axis.text.x = element_text(color = CHLA_COLOR),
        axis.line.x = element_line(color = CHLA_COLOR), axis.ticks.x = element_line(color = CHLA_COLOR))
    save_grob(add_lower_axis(p, lower), stem)
  }
}

clean_id <- function(x) trimws(sub("^>", "", as.character(x)))
strict_number <- function(x, label, allow_missing = FALSE) {
  v <- suppressWarnings(as.numeric(x))
  bad <- !is.finite(v) | v < 0
  if (!allow_missing && any(bad)) stop("Invalid numeric value in ", label)
  v
}

read_blast <- function(path) {
  # The original BLAST command emits 14 fields. A 13-field variant is also
  # accepted; column 12 is preserved verbatim rather than guessing whether
  # coverage was omitted or concatenated with the score in the export.
  first <- readLines(path, n = 1, warn = FALSE)
  if (!length(first)) stop("BLAST output is empty: ", path)
  nfields <- length(strsplit(first, "\t", fixed = TRUE)[[1]])
  core <- c("Gene", "BLAST_subject", "BLAST_pident", "BLAST_alignment_length",
    "BLAST_query_length", "BLAST_subject_length", "BLAST_qstart", "BLAST_qend",
    "BLAST_sstart", "BLAST_send", "BLAST_evalue")
  if (nfields == 14L) {
    nm <- c(core, "BLAST_bitscore", "BLAST_query_coverage", "BLAST_description")
  } else if (nfields == 13L) {
    nm <- c(core, "BLAST_score_field_raw", "BLAST_description")
    message("13 BLAST fields: preserving column 12 as raw text; ranking hits by E-value and alignment length.")
  } else stop("Expected 13 or 14 tab-separated BLAST fields; found ", nfields)
  x <- read_tsv(path, col_names = nm, col_types = cols(.default = col_character()),
                quote = "", progress = FALSE, name_repair = "minimal")
  if (nrow(problems(x))) stop("Malformed BLAST rows; check the tab-separated format.")
  x$Gene <- clean_id(x$Gene)
  if (anyNA(x$Gene) || any(x$Gene == "")) stop("BLAST contains missing gene IDs.")
  x$BLAST_evalue <- strict_number(x$BLAST_evalue, "BLAST E-value")
  x$BLAST_alignment_length <- strict_number(x$BLAST_alignment_length, "BLAST alignment length")
  x <- x %>% filter(BLAST_evalue <= BLAST_EVALUE_MAX) %>%
    mutate(BLAST_subfamily = str_extract(BLAST_subject, "(?<![A-Za-z0-9])S[0-9]+_[0-9]+(?![0-9])"))
  write_tsv(x, paste0(stem("BLAST_hits_used"), ".tsv"))
  x %>% arrange(Gene, BLAST_evalue, desc(BLAST_alignment_length), BLAST_subject) %>%
    distinct(Gene, .keep_all = TRUE)
}

read_hmm <- function(path) {
  first <- readLines(path, n = 1, warn = FALSE)
  if (!length(first)) stop("HMM output is empty.")
  delimiter <- if (grepl("\t", first, fixed = TRUE)) "\t" else ","
  x <- read_delim(path, delim = delimiter, col_types = cols(.default = col_character()),
    name_repair = "minimal", trim_ws = TRUE, progress = FALSE)
  if (nrow(problems(x))) stop("Malformed HMM rows; inspect the file delimiter.")
  required <- c("protein", "HMM", "e-value", "score")
  if (!all(required %in% names(x))) stop("HMM file needs columns: ", paste(required, collapse = ", "))
  names(x)[names(x) == "protein"] <- "Gene"
  x$Gene <- clean_id(x$Gene)
  x$HMM <- trimws(x$HMM)
  # Blank/no-hit entries do not count as a positive HMM assignment.
  valid <- !is.na(x$Gene) & x$Gene != "" & !is.na(x$HMM) &
    grepl("^S[0-9]+(_[0-9]+)?$", x$HMM)
  write_tsv(x[!valid, , drop = FALSE], paste0(stem("HMM_nonhit_rows"), ".tsv"))
  x <- x[valid, , drop = FALSE]
  x$`e-value` <- strict_number(x$`e-value`, "HMM E-value")
  score <- suppressWarnings(as.numeric(x$score))
  if (any(!is.finite(score))) stop("Invalid HMM score.")
  x$score <- score
  write_tsv(x, paste0(stem("HMM_hits_used"), ".tsv"))
  ambiguity <- x %>% group_by(Gene) %>% summarise(
    HMM_rows = n(), HMM_subfamilies = paste(sort(unique(HMM)), collapse = ";"),
    Number_of_subfamilies = n_distinct(HMM), .groups = "drop")
  write_tsv(ambiguity %>% filter(HMM_rows > 1), paste0(stem("HMM_multiple_hits"), ".tsv"))
  # One assignment per gene: lowest E-value, highest score, then HMM name.
  x <- x %>% arrange(Gene, `e-value`, desc(score), HMM) %>% distinct(Gene, .keep_all = TRUE)
  names(x)[names(x) != "Gene"] <- paste0("HMM_", names(x)[names(x) != "Gene"])
  x
}

message("Reading BLAST and HMM results...")
blast <- read_blast(resolve_file(BLAST_FILE))
hmm <- read_hmm(resolve_file(HMM_FILE))
common <- inner_join(blast, hmm, by = "Gene") %>% mutate(
  SulfAtlas_subfamily = HMM_HMM,
  BLAST_HMM_subfamily_agreement = if_else(is.na(BLAST_subfamily), NA,
                                        BLAST_subfamily == SulfAtlas_subfamily))
writeLines(setdiff(blast$Gene, hmm$Gene), paste0(stem("BLAST_only_gene_ids"), ".txt"))
writeLines(setdiff(hmm$Gene, blast$Gene), paste0(stem("HMM_only_gene_ids"), ".txt"))
write_tsv(common, paste0(stem("intersection_annotations"), ".tsv"))
write_tsv(common %>% filter(is.na(BLAST_HMM_subfamily_agreement) | !BLAST_HMM_subfamily_agreement),
          paste0(stem("subfamily_disagreement_or_unresolved"), ".tsv"))
writeLines(common$Gene, paste0(stem("intersection_gene_ids"), ".txt"))
if (REQUIRE_SUBFAMILY_AGREEMENT) common <- common %>% filter(BLAST_HMM_subfamily_agreement)
if (!nrow(common)) stop("No genes remain in the BLAST/HMM intersection.")
writeLines(common$Gene, paste0(stem("retained_gene_ids"), ".txt"))
message("BLAST genes: ", nrow(blast), "; HMM genes: ", nrow(hmm), "; retained: ", nrow(common))

# Use the already-filtered ID lists directly; prediction CSVs need not be merged.
read_gene_ids <- function(path) {
  ids <- clean_id(readLines(resolve_file(path), warn = FALSE))
  sort(unique(ids[!is.na(ids) & nzchar(ids)]))
}
euk_ids <- read_gene_ids(EUK_EXTRACELLULAR_IDS)
prok_ids <- read_gene_ids(PROK_EXTRACELLULAR_IDS)
if (length(intersect(euk_ids, prok_ids))) {
  stop("The same gene occurs in both eukaryotic and prokaryotic ID lists.")
}
localization_ids <- union(euk_ids, prok_ids)
annotation_intersection_n <- nrow(common)
writeLines(setdiff(localization_ids, common$Gene),
           paste0(stem("localization_ids_outside_annotation_intersection"), ".txt"))
common <- common %>% filter(Gene %in% localization_ids) %>% mutate(
  Localization_model = if_else(Gene %in% euk_ids, "DeepLoc2", "DeepLocPro"))
write_tsv(common, paste0(stem("extracellular_annotations_before_counts"), ".tsv"))
if (!nrow(common)) stop("No extracellular IDs match the BLAST/HMM intersection.")
message("Extracellular IDs: eukaryotes=", length(euk_ids),
        "; prokaryotes=", length(prok_ids),
        "; in annotation intersection=", nrow(common))

counts_path <- resolve_file(COUNTS_FILE)
nms <- header(counts_path)
if (anyDuplicated(nms)) stop("Duplicate column names in counts table.")
if (!"Gene" %in% nms) stop("Counts table requires Gene column.")
samples <- sample_columns(nms)
if (!length(samples)) stop("No sample columns detected.")
groups <- c("All taxa", "Prokaryotes", "Fungi", "Other eukaryotes")
denominator <- matrix(0, nrow = length(groups), ncol = length(samples),
  dimnames = list(groups, samples))
selected_chunks <- list()
found <- rep(FALSE, nrow(common))
total_rows <- 0L
callback <- SideEffectChunkCallback$new(function(chunk, pos) {
  chunk$Gene <- clean_id(chunk$Gene)
  if (anyNA(chunk$Gene) || any(chunk$Gene == "") || anyDuplicated(chunk$Gene)) {
    stop("Missing/duplicate IDs in counts chunk starting at row ", pos)
  }
  mat <- numeric_matrix(chunk, samples, paste0("counts near row ", pos))
  masks <- group_masks(chunk)
  for (g in groups) denominator[g, ] <<- denominator[g, ] +
    colSums(mat[masks[[g]], , drop = FALSE])
  j <- match(chunk$Gene, common$Gene)
  keep <- !is.na(j)
  if (any(keep)) {
    if (any(found[j[keep]])) stop("Duplicate retained gene across counts chunks.")
    found[j[keep]] <<- TRUE
    selected_chunks[[length(selected_chunks) + 1L]] <<- chunk[keep, , drop = FALSE]
  }
  total_rows <<- total_rows + nrow(chunk)
  if ((pos - 1) %% 1000000 == 0) message("Counts rows scanned: ", format(total_rows, big.mark = ","))
})
message("Scanning all genes once for denominators and the retained subset...")
invisible(read_tsv_chunked(counts_path, callback, chunk_size = CHUNK_SIZE,
  col_types = cols(.default = col_character()), quote = "",
  progress = FALSE))
writeLines(common$Gene[!found], paste0(stem("retained_genes_missing_counts"), ".txt"))
write_csv(as_tibble(denominator, rownames = "Group"), paste0(stem("all_gene_denominators"), ".csv"))
# Preserve the complete annotation intersection in the earlier reports;
# only genes with count records can contribute to allocation or heatmaps.
intersection_n <- nrow(common)
missing_counts_n <- sum(!found)
write_tsv(common[!found, , drop = FALSE],
          paste0(stem("retained_genes_missing_counts_annotations"), ".tsv"))
if (!any(found)) stop("None of the retained genes were found in the counts table.")
if (missing_counts_n > 0) {
  message("Excluding ", missing_counts_n,
          " genes absent from the counts table; IDs and annotations exported.")
}
common <- common[found, , drop = FALSE]
writeLines(common$Gene, paste0(stem("gene_ids_used_for_figures"), ".txt"))
x <- bind_rows(selected_chunks)
x <- common %>% left_join(x, by = "Gene")
message("Genes retained for abundance calculations and plots: ", nrow(x))
for (s in samples) x[[s]] <- as.numeric(x[[s]])
mask <- group_masks(x)
# Check that the localization model agrees with count-table taxonomy.
euk_mask <- taxon(x, "Eukaryota|Eukarya") | mask$Fungi
if (any((x$Localization_model == "DeepLocPro" & !mask$Prokaryotes) |
        (x$Localization_model == "DeepLoc2" & !euk_mask))) {
  stop("Localization ID lists conflict with count-table taxonomy.")
}
# Export exact count-table columns as well as annotated abundance tables.
write_tsv(x %>% select(all_of(nms)), paste0(stem("all_taxa_counts_subset"), ".tsv"))
write_tsv(x[mask$Fungi, , drop = FALSE] %>% select(all_of(nms)),
          paste0(stem("fungi_counts_subset"), ".tsv"))
writeLines(x$Gene[mask$Fungi], paste0(stem("fungi_gene_ids_used_for_figures"), ".txt"))
write_tsv(x,  paste0(stem("all_taxa_annotations_abundances"), ".tsv"))
write_tsv(x[mask$Fungi, , drop = FALSE], paste0(stem("fungi_annotations_abundances"), ".tsv"))
mat <- numeric_matrix(x, samples, "retained sulfatases")
obj <- list(data = x, matrix = mat, samples = samples, groups = mask)
meta <- metadata(samples)
write_csv(meta, paste0(stem("sample_metadata"), ".csv"))
allocation_data <- bind_rows(lapply(groups, function(g) {
  numerator <- colSums(mat[mask[[g]], , drop = FALSE])
  den <- denominator[g, ]
  tibble(Sample = samples, Group = g, Sulfatase_transcripts_per_mL = numerator,
    All_group_transcripts_per_mL = as.numeric(den),
    Percent = ifelse(den > 0, 100 * numerator / den, NA_real_))
})) %>% left_join(meta, by = "Sample")
if (any(allocation_data$Percent > 100 + 1e-6, na.rm = TRUE)) stop("Allocation exceeds 100%.")
write_csv(allocation_data, paste0(stem("allocation_by_sample"), ".csv"))
profiles <- allocation_data %>% group_by(Station, Depth, Group) %>% summarise(
  n_samples = n(), n_defined = sum(is.finite(Percent)),
  Percent = if (all(is.na(Percent))) NA_real_ else mean(Percent, na.rm = TRUE), .groups = "drop")
write_csv(profiles, paste0(stem("allocation_by_depth"), ".csv"))
summary_counts <- tibble(
  Stage = c("BLAST genes", "HMM genes", "Intersection after annotation filters",
            "DeepLoc2 extracellular IDs", "DeepLocPro extracellular IDs",
            "Extracellular genes in annotation intersection",
            "Extracellular genes missing counts", "Extracellular genes used for figures",
            "Fungal extracellular genes used for figures", "All counts rows scanned"),
  Number = c(nrow(blast), nrow(hmm), annotation_intersection_n,
             length(euk_ids), length(prok_ids), intersection_n, missing_counts_n,
             nrow(common), sum(mask$Fungi), total_rows))
write_csv(summary_counts, paste0(stem("summary_counts"), ".csv"))
print(summary_counts)

oxygen <- read_environment(ENVIRONMENT_DIR, "oxygen")
chla <- read_environment(ENVIRONMENT_DIR, "chla")
if (!nrow(oxygen)) message("No oxygen profiles found; omitting oxygen overlay.")
if (!nrow(chla)) message("No chlorophyll profiles found; omitting chlorophyll overlay.")
if (nrow(oxygen)) write_csv(oxygen, paste0(stem("oxygen_profile_used"), ".csv"))
if (nrow(chla)) write_csv(chla, paste0(stem("chla_profile_used"), ".csv"))
profile_sets <- list(all_taxa = "All taxa", fungi = "Fungi",
                     broad_groups = c("Prokaryotes", "Fungi", "Other eukaryotes"))
for (set in names(profile_sets)) {
  requested <- profile_sets[[set]]
  d <- profiles %>% filter(Group %in% requested)
  defined <- d %>% filter(is.finite(Percent)) %>% distinct(Group) %>% pull(Group)
  if (!length(defined)) next
  for (max_depth in unique(c(max(meta$Depth), 500))) {
    profile_figure(d, intersect(requested, defined), oxygen, chla, max_depth,
      stem(paste0("allocation_", set, if (max_depth == 500) "_top500m" else "_full_depth")))
  }
}
# Validate oxygen-category metadata only after saving abundance/allocation
# outputs. If metadata is missing, those outputs remain available.
heat_meta <- oxygen_metadata(meta, stem("heatmap_oxygen_metadata"))
heatmap(obj, heat_meta, FALSE, stem("top30_subfamily_heatmap_all_taxa"))
heatmap(obj, heat_meta, TRUE, stem("top30_subfamily_heatmap_fungi"))
message("Finished. Figures and tables: ", normalizePath(OUTDIR))


