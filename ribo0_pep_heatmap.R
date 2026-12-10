# Extracellular peptidases: allocation profiles and top-30 family heatmaps.
# Run: Rscript merops_allocation_heatmaps.R
# Processes ribo0 and polyA separately. Requires dplyr, tidyr, readr,
# stringr, ggplot2 >= 3.5.0, scales, gtable. No pheatmap is required.
#
# Allocation = 100 * extracellular MEROPS abundance for a taxonomic group
#                   / ALL transcript abundance for that same group and sample.
# This denominator is NOT restricted to MEROPS genes.
# Heatmaps rank families by summed abundance across retained samples.
# Each sample is a separate heatmap column, blocked by oxygen group.
# Colors show log10(absolute transcripts per mL + 1); true zeros are grey.
# Rows are ordered by descending total abundance across all retained samples.
# No DEG, FDR, or significance filters are performed.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(scales)
})

if (packageVersion("ggplot2") < "3.5.0") stop("ggplot2 >= 3.5.0 is required.")

# =========================== SETTINGS ===========================
DATASETS <- list(
  ribo0 = list(
    extracellular = "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/all_annotation/ribo0_active_MEROPS_extracellular_all_sample_abundances.tsv",
    environment_dir = "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/IS_conversion",
    all_genes = c(
      "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/IS_conversion/gene_counts_length_IS_by_gene_tax.tsv",
      "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/gene_counts_length_IS_by_gene_tax.tsv",
      "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/all_annotation/gene_counts_length_IS_by_gene_tax.tsv"
    )
  ),
  polyA = list(
    extracellular = "/work/mat19/ETSP23/polyA_RNA/all_polyA/all_annotations/MEROPS/polyA_active_MEROPS_extracellular_all_sample_abundances.tsv",
    environment_dir = "/work/mat19/ETSP23/polyA_RNA/all_polyA/physchem",
    all_genes = "/work/mat19/ETSP23/polyA_RNA/all_polyA/gene_counts_length_polyA_IS_by_gene_tax.tsv"
  )
)
# Heatmap metadata: same sample_name, Category, station, depth columns as the
# supplied ribo0 reference script. Set an explicit path per dataset if needed.
# If NULL, look for sample_metadata.csv in that dataset's folders and then cwd.
DATASETS$ribo0$oxygen_metadata <- NULL
DATASETS$polyA$oxygen_metadata <- NULL
OXYGEN_GROUPS <- c("Surface", "Upper_Oxycline", "Interface", "Anoxic", "Lower_Oxycline", "Deep")
OXYGEN_LABELS <- c(Surface = "Surface", Upper_Oxycline = "Upper Oxycline",
  Interface = "Interface", Anoxic = "Anoxic", Lower_Oxycline = "Lower Oxycline", Deep = "Deep")
OXYGEN_GROUP_COLORS <- c(Surface = "lightblue2", Upper_Oxycline = "orange2",
  Interface = "green3", Anoxic = "blue4", Lower_Oxycline = "hotpink2", Deep = "grey55")
HEATMAP_EXCLUDE_DEEP <- FALSE
HEATMAP_EXCLUDE_PS3_1000M <- FALSE
ZERO_COLOR <- "grey55"
TOP_N <- 30L
HEATMAP_CELL_PT <- 16
HEATMAP_LEGEND_TITLE_GAP_PT <- 40 # Increase to move the title farther left of the color bar.
# For one dataset only, uncomment one of these:
# DATASETS <- DATASETS["ribo0"]
# DATASETS <- DATASETS["polyA"]
CHUNK_SIZE <- 25000L
DPI <- 300
BASE_SIZE <- 16
STATIONS <- c("PS1", "PS2", "PS3", "PS5")
GROUP_COLORS <- c(
  "All taxa" = "black", "Prokaryotes" = "black", "Fungi" = "red3", "Other eukaryotes" = "#D55E00"
)
# All non-fungal eukaryotes, including Oomycota and Thraustochytriidae,
# remain together in Other eukaryotes.
PROFILE_SETS <- list(
  all_taxa = "All taxa",
  fungi = "Fungi",
  broad_groups = c("Prokaryotes", "Fungi", "Other eukaryotes")
)
FUNGAL_PHYLA <- c(
  "Ascomycota", "Chytridiomycota", "Basidiomycota", "Mucoromycota",
  "Zoopagomycota", "Blastocladiomycota", "Microsporidia",
  "Cryptomycota", "Olpidiomycota"
)
TAX_COLS <- c("assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
              "LCA_phylum", "LCA_class", "LCA_order", "LCA_family", "LCA_genus", "LCA_species")

# Each dataset's environment_dir above holds PS1_oxygen.csv ... PS5_oxygen.csv
# and PS1_chla.csv ... PS5_chla.csv. Files are read only from that dataset's
# specified folder so profiles from different datasets cannot be mixed.
INCLUDE_ENVIRONMENT <- TRUE
OXYGEN_COLOR <- "#0072B2"
CHLA_COLOR <- "#009E73"

# ============================ INPUT =============================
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

read_extracellular <- function(path, report_stem) {
  nms <- header(path)
  if (anyDuplicated(nms)) stop("Duplicate column names: ", path)
  id <- gene_column(nms)
  samples <- sample_columns(nms)
  if (!length(samples)) stop("No PS sample columns: ", path)
  selected <- unique(c(id, intersect(TAX_COLS, nms), "MEROPS_family", samples))
  if (!"MEROPS_family" %in% nms) stop("MEROPS_family is required for heatmaps: ", path)
  x <- read_tsv(path, col_select = all_of(selected),
    col_types = cols(.default = col_character()), name_repair = "minimal", progress = FALSE)
  names(x)[names(x) == id] <- "Gene"
  if (anyNA(x$Gene) || any(!nzchar(trimws(x$Gene))) || anyDuplicated(x$Gene)) {
    stop("Extracellular gene IDs must be nonempty and unique: ", path)
  }
  missing <- Reduce(`&`, lapply(x[samples], function(v) is.na(v) | trimws(v) %in% c("", "NA", "-")))
  writeLines(x$Gene[missing], paste0(report_stem, "_genes_without_abundance.txt"))
  if (any(missing)) message("Excluded ", sum(missing), " genes with wholly missing abundance; IDs exported.")
  x <- x[!missing, , drop = FALSE]
  if (!nrow(x)) stop("No extracellular genes with abundance data remain.")
  matrix <- numeric_matrix(x, samples, "extracellular table")
  list(data = x, matrix = matrix, samples = samples, groups = group_masks(x))
}

# The all-gene table may contain millions of rows. Only required columns are
# read, in chunks; retain group totals and check each extracellular gene against
# its all-gene abundance/taxonomy. Expected input: one counts row per gene.
allocation <- function(obj, all_file, report_stem) {
  nms <- header(all_file)
  if (anyDuplicated(nms)) stop("Duplicate column names: ", all_file)
  id <- gene_column(nms)
  all_samples <- sample_columns(nms)
  key <- sample_key(all_samples)
  target <- sample_key(obj$samples)
  if (anyDuplicated(key) || anyDuplicated(target)) stop("Duplicate normalized sample names.")
  idx <- match(target, key)
  if (anyNA(idx)) stop("All-gene table is missing samples: ", paste(obj$samples[is.na(idx)], collapse = ", "))
  matched <- all_samples[idx]
  write_csv(tibble(Extracellular_column = obj$samples, All_gene_column = matched),
            paste0(report_stem, "_sample_column_mapping.csv"))
  groups <- names(obj$groups)
  denominator <- matrix(0, length(groups), length(matched), dimnames = list(groups, obj$samples))
  found <- rep(FALSE, nrow(obj$data))
  rows_read <- 0
  selected <- unique(c(id, intersect(TAX_COLS, nms), matched))
  types <- do.call(cols_only, setNames(rep(list(col_character()), length(selected)), selected))
  callback <- SideEffectChunkCallback$new(function(chunk, pos) {
    names(chunk)[names(chunk) == id] <- "Gene"
    if (anyNA(chunk$Gene) || anyDuplicated(chunk$Gene)) stop("Missing or duplicate Gene IDs in all-gene chunk at row ", pos)
    mat <- numeric_matrix(chunk, matched, paste0("all-gene table near row ", pos))
    masks <- group_masks(chunk)
    for (g in groups) denominator[g, ] <<- denominator[g, ] + colSums(mat[masks[[g]], , drop = FALSE])
    hit <- match(chunk$Gene, obj$data$Gene)
    keep <- !is.na(hit)
    if (any(keep)) {
      j <- hit[keep]
      if (any(found[j])) stop("Duplicate extracellular gene in all-gene table across chunks.")
      found[j] <<- TRUE
      for (g in groups) {
        if (any(masks[[g]][keep] != obj$groups[[g]][j])) {
          stop("Taxonomy differs between extracellular and all-gene table for group ", g)
        }
      }
      expected <- obj$matrix[j, , drop = FALSE]
      observed <- mat[keep, , drop = FALSE]
      if (any(abs(observed - expected) > 1e-6 * pmax(1, abs(expected)))) {
        stop("Abundances differ between numerator and all-gene denominator. Use the same IS-normalized counts source.")
      }
    }
    rows_read <<- rows_read + nrow(chunk)
    if ((pos - 1) %% 1000000 == 0) message("All-gene rows scanned: ", format(rows_read, big.mark = ","))
  })
  invisible(read_tsv_chunked(all_file, callback, chunk_size = CHUNK_SIZE, col_types = types,
                   progress = FALSE, show_col_types = FALSE))
  writeLines(obj$data$Gene[!found], paste0(report_stem, "_genes_absent_from_all_gene_table.txt"))
  if (any(!found)) stop(sum(!found), " extracellular genes are absent from the all-gene table; see exported IDs.")
  numerator <- t(vapply(obj$groups, function(mask) colSums(obj$matrix[mask, , drop = FALSE]),
                        numeric(length(obj$samples))))
  rownames(numerator) <- groups
  out <- bind_rows(lapply(seq_along(groups), function(i) tibble(
    Sample = obj$samples, Group = groups[i],
    Extracellular_transcripts_per_mL = numerator[i, ],
    All_group_transcripts_per_mL = denominator[i, ],
    Percent = ifelse(denominator[i, ] > 0, 100 * numerator[i, ] / denominator[i, ], NA_real_)
  )))
  if (any(out$Percent > 100 + 1e-6, na.rm = TRUE)) stop("Allocation exceeds 100%; numerator/denominator mismatch.")
  out
}

# ======================== FIGURE OUTPUT =========================
save_plot <- function(p, stem, width, height) {
  ggsave(paste0(stem, ".png"), p, width = width, height = height,
         dpi = DPI, bg = "white", limitsize = FALSE)
  svg(paste0(stem, ".svg"), width = width, height = height, bg = "white")
  tryCatch(print(p), finally = dev.off())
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
  p <- p + scale_x_continuous(name = "Extracellular-peptidase allocation (%)", position = "top",
    limits = c(0, bio_max), breaks = breaks_pretty(n = 4), labels = label_number(accuracy = .1),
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

# Use the reference script's exact sample-key rule: drop terminal _S###,
# then remove punctuation while preserving cast/depth/replicate information.
canonical_sample_id <- function(x) {
  gsub("[^A-Za-z0-9]+", "", sub("_S[0-9]+$", "", as.character(x)))
}

oxygen_metadata <- function(meta, cfg, all_file, stem) {
  candidates <- if (!is.null(cfg$oxygen_metadata)) cfg$oxygen_metadata else unique(c(
    file.path(dirname(cfg$extracellular), "sample_metadata.csv"),
    file.path(dirname(all_file), "sample_metadata.csv"),
    file.path(cfg$environment_dir, "sample_metadata.csv"),
    file.path(getwd(), "sample_metadata.csv")
  ))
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
  family <- toupper(trimws(replace_na(obj$data$MEROPS_family, "")))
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
    labs(x = NULL, y = "MEROPS family", title = NULL, subtitle = NULL, caption = NULL) +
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

# ============================== RUN =============================
for (dataset in names(DATASETS)) {
  message("\nProcessing ", dataset)
  cfg <- DATASETS[[dataset]]
  extra_file <- resolve_file(cfg$extracellular)
  all_file <- resolve_file(cfg$all_genes)
  outdir <- file.path(dirname(extra_file), "merops_allocation_heatmaps")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  stem <- function(suffix) file.path(outdir, paste0(dataset, "_extracellular_MEROPS_", suffix))
  obj <- read_extracellular(extra_file, stem("input_report"))
  meta <- metadata(obj$samples)
  write_csv(meta, paste0(stem("sample_metadata"), ".csv"))
  # Heatmaps do not depend on completion of the large all-gene denominator scan.
  heat_meta <- oxygen_metadata(meta, cfg, all_file, stem("heatmap_oxygen_metadata"))
  heatmap(obj, heat_meta, FALSE, stem("top30_family_heatmap_samples_by_oxygen_all_taxa"))
  heatmap(obj, heat_meta, TRUE, stem("top30_family_heatmap_samples_by_oxygen_fungi"))
  alloc <- allocation(obj, all_file, stem("allocation_validation")) %>% left_join(meta, by = "Sample")
  write_csv(alloc, paste0(stem("allocation_by_sample"), ".csv"))
  profiles <- alloc %>% group_by(Station, Depth, Group) %>% summarise(
    n_samples = n(), n_defined = sum(is.finite(Percent)),
    Percent = if (all(is.na(Percent))) NA_real_ else mean(Percent, na.rm = TRUE),
    .groups = "drop")
  write_csv(profiles, paste0(stem("allocation_by_depth"), ".csv"))
  dirs <- cfg$environment_dir
  if (INCLUDE_ENVIRONMENT && !dir.exists(dirs)) {
    stop("Environmental-profile directory not found for ", dataset, ": ", dirs)
  }
  oxygen <- read_environment(dirs, "oxygen")
  chla <- read_environment(dirs, "chla")
  if (!nrow(oxygen)) message("No oxygen profiles found; saving allocation without oxygen overlay.")
  if (!nrow(chla)) message("No chlorophyll profiles found; saving allocation without chlorophyll overlay.")
  if (nrow(oxygen)) {
    write_csv(oxygen, paste0(stem("oxygen_profile_used"), ".csv"))
    missing <- setdiff(STATIONS, as.character(unique(oxygen$Station)))
    if (length(missing)) message("Oxygen profiles absent for: ", paste(missing, collapse = ", "))
  }
  if (nrow(chla)) {
    write_csv(chla, paste0(stem("chla_profile_used"), ".csv"))
    missing <- setdiff(STATIONS, as.character(unique(chla$Station)))
    if (length(missing)) message("Chlorophyll profiles absent for: ", paste(missing, collapse = ", "))
  }
  for (set in names(PROFILE_SETS)) {
    requested <- PROFILE_SETS[[set]]
    d <- profiles %>% filter(Group %in% requested)
    defined <- d %>% filter(is.finite(Percent)) %>% distinct(Group) %>% pull(Group)
    if (!length(defined)) {
      message("No defined allocation values for ", set, "; skipping those profiles.")
      next
    }
    for (max_depth in unique(c(max(meta$Depth), 500))) profile_figure(
      d, intersect(requested, defined), oxygen, chla, max_depth,
      stem(paste0("allocation_", set, if (max_depth == 500) "_top500m" else "_full_depth")))
  }
  message("Finished ", dataset, ". Figures and data: ", normalizePath(outdir))
  rm(obj)
  invisible(gc())
}

