# ============================================================
# ALL-GENE TOP 15 DEG log10 IS TRANSCRIPT ABUNDANCE HEATMAP
#
# edgeR/TMM-RPKM is used ONLY to:
#   - identify significant genes
#   - determine dominant oxygen group
#   - select top 15 genes per oxygen group
#
# HEATMAPS:
#   All-gene log10 IS transcript abundance
#   Fungal-only log10 IS transcript abundance (when eligible genes exist)
#
# Prokaryotes and microbial eukaryotes require phylum level or more specific.
# Exclude identifiable animal and land-plant lineages before gene selection.
# Filtering occurs before selecting the top 15 in each oxygen group.
# DEG ranking remains FDR, then PValue; rows are displayed by TMM-RPKM.
#
# Positive abundance -> log10(value)
# True zero          -> grey55
#
# Outputs:
#   PNG
#   PDF
#   SVG
#   TSV
# ============================================================


# ============================================================
# WORKING DIRECTORY
# ============================================================

setwd(
  "~/OneDrive - University of South Carolina/PengLab/MTfiles/ETSP23/RNA/Ribo0/DEG"
)


# ============================================================
# LIBRARIES
# ============================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(statmod)
  library(pheatmap)
  library(RColorBrewer)
  library(grid)
  library(gtable)
  library(svglite)
})


# ============================================================
# FILES
# ============================================================

counts_file <- "genes_from_all_oxygen_subsets_with_ribo0_counts_new.csv"

anno_file <- "ribo0_lca_all_marf.clean.subset_new.tsv"

meta_file <- "sample_metadata.csv"

is_counts_file <- "gene_counts_length_IS_by_gene_tax_subset_new.tsv"

custom_anno_file <- "top15_anno_inter.csv"


# ============================================================
# OUTPUT
# ============================================================

out_prefix <- "edgeR_noDeep_noPS3_DEG_top15_microeuks_proks"

dir.create(
  out_prefix,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# SETTINGS
# ============================================================

fdr_cutoff <- 0.05

top_n_per_group <- 15

zero_color <- "grey55"


# ============================================================
# OXYGEN GROUP ORDER
# ============================================================

group_order_preference <- c(
  "Surface",
  "Upper_Oxycline",
  "Interface",
  "Anoxic",
  "Lower_Oxycline"
)


oxygen_display_names <- c(
  Surface = "Surface",
  Upper_Oxycline = "Upper Oxycline",
  Interface = "Interface",
  Anoxic = "Anoxic",
  Lower_Oxycline = "Lower Oxycline"
)


base_colors <- c(
  Surface = "lightblue2",
  Upper_Oxycline = "orange2",
  Interface = "green3",
  Anoxic = "blue4",
  Lower_Oxycline = "hotpink2"
)


# ============================================================
# SAMPLE ID FUNCTION
# ============================================================

canonical_sample_id <- function(x) {
  
  z <- as.character(x)
  
  z <- sub(
    "_S[0-9]+$",
    "",
    z
  )
  
  z <- gsub(
    "[^A-Za-z0-9]+",
    "",
    z
  )
  
  z <- trimws(z)
  
  return(z)
}


# ============================================================
# DISPLAY SAMPLE LABELS
# Removes only the trailing sequencing-ID suffix for plotting.
# Example: PS1_cast10_1000m_S217 -> PS1_cast10_1000m
# ============================================================

display_sample_label <- function(x) {
  
  sub(
    "_S[0-9]+$",
    "",
    as.character(x)
  )
}

# ============================================================
# READ COUNT TABLE
# ============================================================

read_counts_auto <- function(path) {
  
  if (endsWith(path, ".csv")) {
    
    x <- read.csv(
      path,
      header = TRUE,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    
  } else {
    
    x <- read.delim(
      path,
      header = TRUE,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }
  
  
  if (ncol(x) == 1) {
    
    x <- read.delim(
      path,
      header = TRUE,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }
  
  
  return(x)
}


# ============================================================
# READ TAXONOMY ANNOTATION
# ============================================================

read_annotation <- function(path) {
  
  x <- read.delim(
    path,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    fill = TRUE
  )
  
  
  x[] <- lapply(
    x,
    function(z) {
      
      if (is.character(z)) {
        z <- trimws(z)
      }
      
      return(z)
    }
  )
  
  
  return(x)
}


# ============================================================
# FIND GENE ID COLUMN
# ============================================================

guess_geneid_column <- function(df) {
  
  cn <- colnames(df)
  
  lower <- tolower(cn)
  
  
  if ("Geneid" %in% cn) {
    
    return("Geneid")
  }
  
  
  if ("geneid" %in% lower) {
    
    return(
      cn[which(lower == "geneid")[1]]
    )
  }
  
  
  if ("gene" %in% lower) {
    
    return(
      cn[which(lower == "gene")[1]]
    )
  }
  
  
  if ("qseqid" %in% lower) {
    
    return(
      cn[which(lower == "qseqid")[1]]
    )
  }
  
  
  return(cn[1])
}


# ============================================================
# FIND LENGTH COLUMN
# ============================================================

guess_length_column <- function(df) {
  
  cn <- colnames(df)
  
  lower <- tolower(cn)
  
  
  if ("Length" %in% cn) {
    
    return("Length")
  }
  
  
  if ("length" %in% lower) {
    
    return(
      cn[which(lower == "length")[1]]
    )
  }
  
  
  stop(
    "Could not find Length column."
  )
}


# ============================================================
# IDENTIFY BAD TAXONOMY VALUES
# ============================================================

bad_tax_value <- function(x) {
  
  x <- trimws(
    as.character(x)
  )
  
  x_lower <- tolower(x)
  
  
  out <-
    is.na(x) |
    x == "" |
    toupper(x) == "NA" |
    toupper(x) == "N/A" |
    grepl("unclassified", x_lower) |
    grepl("unannotated", x_lower) |
    grepl("unknown", x_lower) |
    grepl("uncultured", x_lower) |
    grepl("environmental sample", x_lower)
  
  
  return(out)
}


# ============================================================
# GET MICROBIAL GENES MEETING DOMAIN-SPECIFIC TAXONOMY REQUIREMENTS
# ============================================================

get_classified_ids <- function(anno_df) {
  
  # Prokaryotes: phylum or more specific.
  # Microbial eukaryotes, including fungi: phylum or more specific.
  # Exclude genes whose domain cannot be resolved, or is conflicting.
  domain_cols <- intersect(
    c("LCA_superkingdom", "LCA_domain", "LCA_kingdom"),
    names(anno_df)
  )
  
  if (length(domain_cols) == 0) {
    stop("No LCA domain, superkingdom, or kingdom columns were found.")
  }
  
  class_cols <- intersect(
    c("LCA_class", "LCA_order", "LCA_family", "LCA_genus", "LCA_species"),
    names(anno_df)
  )
  
  if (length(intersect(c("LCA_phylum", class_cols), names(anno_df))) == 0) {
    stop("No phylum-level or more specific LCA columns were found.")
  }
  
  broad_taxa <- c(
    "root", "cellular organisms", "cellular root",
    "eukaryota", "eukaryotes", "eukarya", "bacteria", "archaea",
    "fungi", "metazoa", "viridiplantae", "opisthokonta",
    "sar", "stramenopiles", "alveolata", "rhizaria"
  )
  
  has_valid_taxonomy <- function(cols) {
    valid_any <- rep(FALSE, nrow(anno_df))
    
    for (cc in cols) {
      vals <- trimws(as.character(anno_df[[cc]]))
      valid <- !bad_tax_value(vals) &
        !tolower(vals) %in% c("-", "--", "none", "null", "nan", broad_taxa)
      valid[is.na(valid)] <- FALSE
      valid_any <- valid_any | valid
    }
    
    valid_any
  }
  
  is_prok <- rep(FALSE, nrow(anno_df))
  is_euk <- rep(FALSE, nrow(anno_df))
  
  for (cc in domain_cols) {
    vals <- tolower(trimws(as.character(anno_df[[cc]])))
    is_prok <- is_prok | vals %in% c("bacteria", "archaea")
    is_euk <- is_euk | vals %in% c(
      "eukaryota", "eukarya", "eukaryotes",
      "fungi", "metazoa", "animalia", "viridiplantae", "plantae",
      "chromista", "protozoa", "protista"
    )
  }
  
  phylum_or_lower <- has_valid_taxonomy(
    intersect(c("LCA_phylum", class_cols), names(anno_df))
  )
  
  classified <-
    (is_prok & !is_euk & phylum_or_lower) |
    (is_euk & !is_prok & phylum_or_lower)
  
  # Keep microbial eukaryotes by excluding identifiable animals and
  # land plants. Green algae are retained; Plantae/Viridiplantae alone
  # are not grounds for exclusion because they can include algae.
  nonmicrobial_taxa <- tolower(c(
    "Metazoa", "Animalia", "Eumetazoa", "Bilateria",
    "Cnidaria", "Ctenophora", "Porifera", "Placozoa",
    "Chordata", "Hemichordata", "Echinodermata", "Xenacoelomorpha",
    "Arthropoda", "Onychophora", "Tardigrada", "Nematoda",
    "Nematomorpha", "Kinorhyncha", "Loricifera", "Priapulida",
    "Mollusca", "Annelida", "Sipuncula", "Echiura",
    "Platyhelminthes", "Nemertea", "Rotifera", "Acanthocephala",
    "Gnathostomulida", "Micrognathozoa", "Gastrotricha",
    "Chaetognatha", "Bryozoa", "Ectoprocta", "Entoprocta",
    "Cycliophora", "Brachiopoda", "Phoronida", "Dicyemida",
    "Orthonectida", "Mesozoa", "Myxozoa", "Myxozoa (phylum)",
    "Embryophyta", "Tracheophyta", "Spermatophyta",
    "Bryophyta", "Marchantiophyta", "Anthocerotophyta",
    "Magnoliophyta", "Angiospermae", "Pinophyta",
    "Lycopodiophyta", "Monilophyta", "Pteridophyta",
    "Liliopsida", "Magnoliopsida", "Pinopsida",
    "Polypodiopsida", "Lycopodiopsida", "Bryopsida",
    "Sphagnopsida", "Polytrichopsida", "Andreaeopsida",
    "Marchantiopsida", "Jungermanniopsida", "Anthocerotopsida"
  ))
  
  lineage_cols <- intersect(
    c("LCA_superkingdom", "LCA_domain", "LCA_kingdom",
      "LCA_phylum", "LCA_class", "LCA_order", "LCA_family",
      "LCA_genus", "LCA_species", "assigned_name"),
    names(anno_df)
  )
  
  excluded_lineage <- rep(FALSE, nrow(anno_df))
  for (cc in lineage_cols) {
    vals <- tolower(trimws(as.character(anno_df[[cc]])))
    excluded_lineage <- excluded_lineage | vals %in% nonmicrobial_taxa
  }
  
  message("Taxonomy-eligible animal/land-plant genes excluded: ",
          length(unique(anno_df$Geneid[classified & excluded_lineage])))
  classified <- classified & !excluded_lineage
  
  message("Eligible prokaryotic genes: ",
          length(unique(anno_df$Geneid[classified & is_prok])))
  message("Eligible eukaryotic genes: ",
          length(unique(anno_df$Geneid[classified & is_euk])))
  
  ids <- anno_df$Geneid[classified]
  unique(ids[!is.na(ids) & nzchar(ids)])
}


# ============================================================
# READ CUSTOM TAXONOMY | ANNOTATION TABLE
# ============================================================

read_custom_anno <- function(anno_file) {
  
  anno <- read.csv(
    anno_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  
  if (ncol(anno) == 1) {
    
    anno <- read.delim(
      anno_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }
  
  
  if (!"Geneid" %in% names(anno)) {
    
    names(anno)[1] <- "Geneid"
  }
  
  
  if (!"Taxonomy" %in% names(anno)) {
    
    stop(
      paste0(
        anno_file,
        " must contain Taxonomy."
      )
    )
  }
  
  
  if (!"Annotation" %in% names(anno)) {
    
    stop(
      paste0(
        anno_file,
        " must contain Annotation."
      )
    )
  }
  
  
  anno$Geneid <- trimws(
    as.character(
      anno$Geneid
    )
  )
  
  
  anno$Taxonomy <- trimws(
    as.character(
      anno$Taxonomy
    )
  )
  
  
  anno$Annotation <- trimws(
    as.character(
      anno$Annotation
    )
  )
  
  
  anno <- anno[
    !duplicated(
      anno$Geneid
    ),
    ,
    drop = FALSE
  ]
  
  
  return(anno)
}


# ============================================================
# MAKE ROW LABELS
# ============================================================

make_custom_labels <- function(
    gene_ids,
    anno_file
) {
  
  anno <- read_custom_anno(
    anno_file
  )
  
  
  idx <- match(
    gene_ids,
    anno$Geneid
  )
  
  
  labels <- gene_ids
  
  
  ok <-
    !is.na(idx) &
    !is.na(anno$Taxonomy[idx]) &
    anno$Taxonomy[idx] != "" &
    !is.na(anno$Annotation[idx]) &
    anno$Annotation[idx] != ""
  
  
  labels[ok] <- paste0(
    anno$Taxonomy[idx[ok]],
    " | ",
    anno$Annotation[idx[ok]]
  )
  
  
  # Remove trailing "| Unannotated"
  
  labels <- gsub(
    "\\s*\\|\\s*Unannotated$",
    "",
    labels
  )
  
  
  # Remove empty trailing |
  
  labels <- gsub(
    "\\s*\\|\\s*$",
    "",
    labels
  )
  
  
  return(labels)
}


# ============================================================
# GROUP MEANS
# ============================================================

group_mean_matrix <- function(
    mat,
    meta_df,
    group_order
) {
  
  present_groups <- group_order[
    group_order %in%
      unique(
        as.character(
          meta_df$group
        )
      )
  ]
  
  
  out <- matrix(
    -Inf,
    nrow = nrow(mat),
    ncol = length(present_groups),
    dimnames = list(
      rownames(mat),
      present_groups
    )
  )
  
  
  for (g in present_groups) {
    
    samp_idx <- rownames(meta_df)[
      meta_df$group == g
    ]
    
    
    samp_idx <- intersect(
      samp_idx,
      colnames(mat)
    )
    
    
    if (length(samp_idx) > 0) {
      
      out[, g] <- rowMeans(
        mat[
          ,
          samp_idx,
          drop = FALSE
        ],
        na.rm = TRUE
      )
      
      
      bad <- is.nan(
        out[, g]
      )
      
      
      out[bad, g] <- -Inf
    }
  }
  
  
  return(out)
}


# ============================================================
# SELECT TOP 15 DEG GENES PER DOMINANT GROUP
# ============================================================

select_top_n_deg_per_group_then_sort_by_rpkm <- function(
    expr_mat,
    meta_df,
    group_order,
    deg_table,
    n_per_group = 15,
    fdr_cutoff = 0.05
) {
  
  group_order <- group_order[
    group_order %in%
      unique(
        as.character(
          meta_df$group
        )
      )
  ]
  
  
  deg_table <- deg_table[
    order(
      deg_table$FDR,
      deg_table$PValue
    ),
    ,
    drop = FALSE
  ]
  
  
  deg_table <- deg_table[
    deg_table$FDR < fdr_cutoff,
    ,
    drop = FALSE
  ]
  
  
  deg_ids <- deg_table$Geneid
  
  
  deg_ids <- deg_ids[
    deg_ids %in%
      rownames(expr_mat)
  ]
  
  
  if (length(deg_ids) == 0) {
    
    stop(
      "No significant DEG genes overlap the expression matrix."
    )
  }
  
  
  expr_deg <- expr_mat[
    deg_ids,
    ,
    drop = FALSE
  ]
  
  
  gm <- group_mean_matrix(
    mat = expr_deg,
    meta_df = meta_df,
    group_order = group_order
  )
  
  
  dominant_idx <- apply(
    gm,
    1,
    which.max
  )
  
  
  dominant_group <- colnames(gm)[
    dominant_idx
  ]
  
  
  dominant_abundance <- gm[
    cbind(
      seq_len(
        nrow(gm)
      ),
      dominant_idx
    )
  ]
  
  
  deg_rank <- match(
    rownames(expr_deg),
    deg_ids
  )
  
  
  selected_list <- list()
  
  
  for (g in group_order) {
    
    idx <- which(
      dominant_group == g
    )
    
    
    if (length(idx) == 0) {
      
      next
    }
    
    
    ord <- order(
      deg_rank[idx],
      -dominant_abundance[idx],
      rownames(expr_deg)[idx]
    )
    
    
    n_pick <- min(
      n_per_group,
      length(idx)
    )
    
    if (n_pick < n_per_group) {
      warning(
        "Only ", n_pick, " eligible significant genes are available for ",
        g, "; selecting all available genes."
      )
    }
    
    
    pick <- idx[ord][
      seq_len(n_pick)
    ]
    
    
    selected_list[[g]] <- data.frame(
      Geneid =
        rownames(expr_deg)[pick],
      DominantGroup =
        dominant_group[pick],
      DominantRPKM =
        dominant_abundance[pick],
      DEG_rank =
        deg_rank[pick],
      stringsAsFactors = FALSE
    )
  }
  
  
  if (length(selected_list) == 0) {
    
    stop(
      "No genes were selected."
    )
  }
  
  
  selected_df <- do.call(
    rbind,
    selected_list
  )
  
  
  rownames(selected_df) <- NULL
  
  
  selected_df <- selected_df[
    order(
      match(
        selected_df$DominantGroup,
        group_order
      ),
      -selected_df$DominantRPKM,
      selected_df$DEG_rank,
      selected_df$Geneid
    ),
    ,
    drop = FALSE
  ]
  
  
  return(selected_df)
}


# ============================================================
# LOG10 IS TRANSFORMATION
#
# Positive value:
#     log10(value)
#
# True zero:
#     NA ONLY in plotting matrix
#
# pheatmap displays NA as grey55.
# ============================================================

log10_is_for_plot <- function(mat) {
  
  if (
    any(
      mat < 0,
      na.rm = TRUE
    )
  ) {
    
    stop(
      "Negative IS abundance values were found."
    )
  }
  
  
  positive <- mat[
    is.finite(mat) &
      mat > 0
  ]
  
  
  if (length(positive) == 0) {
    
    stop(
      "IS matrix contains no positive values."
    )
  }
  
  
  out <- mat
  
  
  zero_cells <-
    !is.na(out) &
    out == 0
  
  
  out[zero_cells] <- NA_real_
  
  
  out <- log10(out)
  
  
  if (
    any(
      is.infinite(out),
      na.rm = TRUE
    )
  ) {
    
    stop(
      "Infinite values remain after log10 transformation."
    )
  }
  
  
  return(out)
}


# ============================================================
# HEATMAP COLORS
# ============================================================

heat_cols <- colorRampPalette(
  rev(
    brewer.pal(
      7,
      "RdYlBu"
    )
  )
)(150)


# ============================================================
# CUSTOM HEATMAP FUNCTION
# ============================================================

make_labeled_pheatmap <- function(
    mat,
    labels_row,
    labels_col,
    annotation_col,
    annotation_colors,
    group_order,
    gaps_row = NULL,
    gaps_col = NULL,
    fontsize = 12,
    fontsize_row = 11,
    fontsize_col = 10,
    cellwidth = 16,
    cellheight = 16
) {
  
  # ----------------------------------------------------------
  # Make heatmap silently
  # ----------------------------------------------------------
  
  ph <- pheatmap(
    mat,
    color = heat_cols,
    na_col = zero_color,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    scale = "none",
    show_rownames = TRUE,
    show_colnames = TRUE,
    labels_row = labels_row,
    fontsize_row = fontsize_row,
    fontsize_col = fontsize_col,
    border_color = "black",
    cellwidth = cellwidth,
    cellheight = cellheight,
    annotation_col = annotation_col,
    annotation_colors = annotation_colors,
    
    # Oxygen labels are directly above the blocks
    annotation_legend = FALSE,
    
    gaps_row = gaps_row,
    gaps_col = gaps_col,
    silent = TRUE
  )
  
  
  gt <- ph$gtable
  
  
  # ==========================================================
  # FIND HEATMAP MATRIX
  # ==========================================================
  
  matrix_idx <- which(
    gt$layout$name == "matrix"
  )
  
  
  if (length(matrix_idx) == 0) {
    
    stop(
      "Could not locate heatmap matrix."
    )
  }
  
  
  matrix_left <- gt$layout$l[
    matrix_idx[1]
  ]
  
  
  matrix_right <- gt$layout$r[
    matrix_idx[1]
  ]
  
  
  # ==========================================================
  # FIND OXYGEN ANNOTATION BAR
  # ==========================================================
  
  annotation_idx <- which(
    gt$layout$name == "col_annotation"
  )
  
  
  if (length(annotation_idx) > 0) {
    
    annotation_row <- gt$layout$t[
      annotation_idx[1]
    ]
    
  } else {
    
    annotation_row <- gt$layout$t[
      matrix_idx[1]
    ]
  }
  
  
  # ==========================================================
  # ADD SPACE ABOVE OXYGEN BAR
  # ==========================================================
  
  gt <- gtable_add_rows(
    gt,
    heights = unit(
      0.48,
      "in"
    ),
    pos = annotation_row - 1
  )
  
  
  label_row <- annotation_row
  
  
  # ==========================================================
  # ADD OXYGEN GROUP LABELS
  # ==========================================================
  
  oxygen <- as.character(
    annotation_col$Oxygen
  )
  
  
  n_samples <- length(
    oxygen
  )
  
  
  present_groups <- group_order[
    group_order %in%
      unique(oxygen)
  ]
  
  
  group_label_grobs <- list()
  
  
  for (g in present_groups) {
    
    idx <- which(
      oxygen == g
    )
    
    
    if (length(idx) == 0) {
      
      next
    }
    
    
    x_center <- (
      mean(
        range(idx)
      ) - 0.5
    ) / n_samples
    
    
    display_name <- oxygen_display_names[g]
    
    
    if (
      length(display_name) == 0 ||
      is.na(display_name)
    ) {
      
      display_name <- gsub(
        "_",
        " ",
        g
      )
    }
    
    
    group_label_grobs[[length(group_label_grobs) + 1]] <- textGrob(
      label = display_name,
      x = unit(
        x_center,
        "npc"
      ),
      y = unit(
        0.5,
        "npc"
      ),
      just = "center",
      gp = gpar(
        fontsize = 12,
        fontface = "bold"
      )
    )
  }
  
  
  if (length(group_label_grobs) > 0) {
    
    group_grob <- grobTree(
      children = do.call(
        gList,
        group_label_grobs
      )
    )
    
    
    gt <- gtable_add_grob(
      gt,
      grobs = group_grob,
      t = label_row,
      l = matrix_left,
      r = matrix_right,
      z = Inf,
      name = "oxygen_group_labels"
    )
  }
  
  
  # ==========================================================
  # ADD CONTINUOUS LEGEND TITLE
  #
  # Split over 3 lines so it does not get cut off.
  # ==========================================================
  
  legend_idx <- which(
    gt$layout$name == "legend"
  )
  
  
  if (length(legend_idx) > 0) {
    
    legend_left <- gt$layout$l[
      legend_idx[1]
    ]
    
    
    legend_right <- gt$layout$r[
      legend_idx[1]
    ]
    
    
    legend_title_grob <- textGrob(
      label =
        "log10\n(IS)",
      x = unit(
        0,
        "npc"
      ),
      y = unit(
        0.95,
        "npc"
      ),
      just = c(
        "left",
        "top"
      ),
      gp = gpar(
        fontsize = 11,
        fontface = "bold",
        lineheight = 0.9
      )
    )
    
    
    gt <- gtable_add_grob(
      gt,
      grobs = legend_title_grob,
      t = label_row,
      l = legend_left,
      r = legend_right,
      z = Inf,
      name = "heatmap_legend_title"
    )
  }
  
  
  # ==========================================================
  # ADD GREY ZERO KEY BELOW LEGEND
  # ==========================================================
  
  legend_idx <- which(
    gt$layout$name == "legend"
  )
  
  
  if (length(legend_idx) > 0) {
    
    legend_bottom <- gt$layout$b[
      legend_idx[1]
    ]
    
    
    legend_left <- gt$layout$l[
      legend_idx[1]
    ]
    
    
    legend_right <- gt$layout$r[
      legend_idx[1]
    ]
    
    
    gt <- gtable_add_rows(
      gt,
      heights = unit(
        0.28,
        "in"
      ),
      pos = legend_bottom
    )
    
    
    zero_row <- legend_bottom + 1
    
    
    zero_key <- grobTree(
      
      # Grey square
      
      rectGrob(
        x = unit(
          0.08,
          "npc"
        ),
        y = unit(
          0.5,
          "npc"
        ),
        width = unit(
          4.5,
          "mm"
        ),
        height = unit(
          4.5,
          "mm"
        ),
        just = c(
          "left",
          "center"
        ),
        gp = gpar(
          fill = zero_color,
          col = "black",
          lwd = 0.7
        )
      ),
      
      
      # Zero label
      
      textGrob(
        label = "0",
        x =
          unit(
            0.08,
            "npc"
          ) +
          unit(
            6.5,
            "mm"
          ),
        y = unit(
          0.5,
          "npc"
        ),
        just = c(
          "left",
          "center"
        ),
        gp = gpar(
          fontsize = 12
        )
      )
    )
    
    
    gt <- gtable_add_grob(
      gt,
      grobs = zero_key,
      t = zero_row,
      l = legend_left,
      r = legend_right,
      z = Inf,
      name = "zero_abundance_key"
    )
  }
  
  
  return(gt)
}


# ============================================================
# SAVE HEATMAP
# PNG + PDF + SVG
# ============================================================

save_heatmap <- function(
    gt,
    basename,
    png_width = 3500,
    png_height = 3500,
    pdf_width = 14,
    pdf_height = 14
) {
  
  png_file <- paste0(
    basename,
    ".png"
  )
  
  
  pdf_file <- paste0(
    basename,
    ".pdf"
  )
  
  
  svg_file <- paste0(
    basename,
    ".svg"
  )
  
  
  # ----------------------------------------------------------
  # PNG
  # ----------------------------------------------------------
  
  png(
    filename = png_file,
    width = png_width,
    height = png_height,
    res = 200
  )
  
  
  grid.newpage()
  
  grid.draw(gt)
  
  dev.off()
  
  
  # ----------------------------------------------------------
  # PDF
  # ----------------------------------------------------------
  
  pdf(
    file = pdf_file,
    width = pdf_width,
    height = pdf_height
  )
  
  
  grid.newpage()
  
  grid.draw(gt)
  
  dev.off()
  
  
  # ----------------------------------------------------------
  # SVG
  #
  # svglite avoids the Cairo DLL problem
  # ----------------------------------------------------------
  
  svglite(
    file = svg_file,
    width = pdf_width,
    height = pdf_height
  )
  
  
  grid.newpage()
  
  grid.draw(gt)
  
  dev.off()
  
  
  # ----------------------------------------------------------
  # VERIFY OUTPUTS
  # ----------------------------------------------------------
  
  if (!file.exists(png_file)) {
    
    stop(
      paste(
        "PNG was not created:",
        png_file
      )
    )
  }
  
  
  if (!file.exists(pdf_file)) {
    
    stop(
      paste(
        "PDF was not created:",
        pdf_file
      )
    )
  }
  
  
  if (!file.exists(svg_file)) {
    
    stop(
      paste(
        "SVG was not created:",
        svg_file
      )
    )
  }
  
  
  message(
    "PNG: ",
    png_file
  )
  
  
  message(
    "PDF: ",
    pdf_file
  )
  
  
  message(
    "SVG: ",
    svg_file
  )
}


# ============================================================
# READ INPUT FILES
# ============================================================

counts_df <- read_counts_auto(
  counts_file
)


anno_df <- read_annotation(
  anno_file
)


meta <- read.csv(
  meta_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# ============================================================
# CHECK METADATA
# ============================================================

required_meta <- c(
  "sample_name",
  "Category",
  "station",
  "depth"
)


missing_meta <- setdiff(
  required_meta,
  names(meta)
)


if (length(missing_meta) > 0) {
  
  stop(
    paste(
      "Metadata is missing:",
      paste(
        missing_meta,
        collapse = ", "
      )
    )
  )
}


# ============================================================
# STANDARDIZE GENE IDS
# ============================================================

counts_gene_col <- guess_geneid_column(
  counts_df
)


anno_gene_col <- guess_geneid_column(
  anno_df
)


length_col <- guess_length_column(
  counts_df
)


colnames(counts_df)[
  colnames(counts_df) == counts_gene_col
] <- "Geneid"


colnames(anno_df)[
  colnames(anno_df) == anno_gene_col
] <- "Geneid"


counts_df$Geneid <- trimws(
  as.character(
    counts_df$Geneid
  )
)


anno_df$Geneid <- trimws(
  as.character(
    anno_df$Geneid
  )
)


# ============================================================
# CLASSIFIED GENES
# ============================================================

classified_ids <- get_classified_ids(
  anno_df
)


cat(
  "\nMicrobial genes meeting taxonomy requirements:",
  length(classified_ids),
  "\n"
)


# ============================================================
# CLEAN METADATA
# ============================================================

meta$sample_name <- as.character(
  meta$sample_name
)


meta$Category <- as.character(
  meta$Category
)


meta$station <- as.character(
  meta$station
)


meta$depth <- as.numeric(
  meta$depth
)


meta$key <- canonical_sample_id(
  meta$sample_name
)


rownames(meta) <- meta$key


# Keep PS samples

meta <- meta[
  grepl(
    "^PS",
    meta$sample_name
  ),
  ,
  drop = FALSE
]


# Remove Deep

meta <- meta[
  meta$Category != "Deep",
  ,
  drop = FALSE
]


# Remove PS3 1000 m

meta <- meta[
  !(
    meta$station == "PS3" &
      meta$depth == 1000
  ),
  ,
  drop = FALSE
]


# ============================================================
# DEFINE OXYGEN GROUPS
# ============================================================

group_order <- group_order_preference[
  group_order_preference %in%
    unique(
      meta$Category
    )
]


if (length(group_order) < 2) {
  
  stop(
    "Fewer than two oxygen groups remain."
  )
}


meta$group <- factor(
  meta$Category,
  levels = group_order
)


# ============================================================
# BUILD RAW COUNT MATRIX FOR edgeR
# ============================================================

sample_cols <- grep(
  "^PS",
  names(counts_df),
  value = TRUE
)


if (length(sample_cols) == 0) {
  
  stop(
    "No PS sample columns found in counts table."
  )
}


sample_keys <- vapply(
  sample_cols,
  canonical_sample_id,
  FUN.VALUE = character(1)
)


split_cols <- split(
  seq_along(sample_cols),
  sample_keys
)


raw_counts <- as.matrix(
  counts_df[
    ,
    sample_cols,
    drop = FALSE
  ]
)


storage.mode(raw_counts) <- "numeric"


rownames(raw_counts) <- counts_df$Geneid


counts_mat <- do.call(
  cbind,
  lapply(
    split_cols,
    function(ix) {
      
      if (length(ix) == 1) {
        
        out <- raw_counts[, ix]
        
      } else {
        
        out <- rowSums(
          raw_counts[
            ,
            ix,
            drop = FALSE
          ],
          na.rm = TRUE
        )
      }
      
      
      return(out)
    }
  )
)


colnames(counts_mat) <- names(
  split_cols
)


# ============================================================
# MATCH COUNTS TO METADATA
# ============================================================

keep_sample_keys <- intersect(
  colnames(counts_mat),
  rownames(meta)
)


if (length(keep_sample_keys) == 0) {
  
  stop(
    "No count samples match metadata."
  )
}


counts_mat <- counts_mat[
  ,
  keep_sample_keys,
  drop = FALSE
]


meta_counts <- meta[
  match(
    colnames(counts_mat),
    rownames(meta)
  ),
  ,
  drop = FALSE
]


rownames(meta_counts) <- meta_counts$key


stopifnot(
  identical(
    colnames(counts_mat),
    rownames(meta_counts)
  )
)


meta_counts$group <- factor(
  as.character(
    meta_counts$group
  ),
  levels = group_order
)


# ============================================================
# edgeR
# ============================================================

dge <- DGEList(
  counts = counts_mat
)


keep <- rowSums(
  cpm(dge) > 0.5
) >= 2


message(
  "Keeping ",
  sum(keep),
  " genes after CPM filtering."
)


dge <- dge[
  keep,
  ,
  keep.lib.sizes = FALSE
]


dge <- calcNormFactors(
  dge,
  method = "TMM"
)


design <- model.matrix(
  ~ group,
  data = meta_counts
)


y <- estimateDisp(
  dge,
  design,
  robust = TRUE
)


fit <- glmQLFit(
  y,
  design,
  robust = TRUE
)


qlf_all <- glmQLFTest(
  fit,
  coef = 2:ncol(design)
)


deg_all <- topTags(
  qlf_all,
  n = Inf
)$table


deg_all <- data.frame(
  Geneid = rownames(deg_all),
  deg_all,
  row.names = NULL,
  check.names = FALSE
)


deg_all <- deg_all[
  order(
    deg_all$FDR,
    deg_all$PValue
  ),
  ,
  drop = FALSE
]


sig_ids <- deg_all$Geneid[
  deg_all$FDR < fdr_cutoff
]


if (length(sig_ids) == 0) {
  
  stop(
    "No significant genes found."
  )
}


cat(
  "\nSignificant genes:",
  length(sig_ids),
  "\n"
)


# ============================================================
# TMM-RPKM
#
# USED ONLY FOR GENE SELECTION.
# NOT PLOTTED.
# ============================================================

# Keep [[...]] together exactly like this

length_vec <- as.numeric(counts_df[[length_col]])


names(length_vec) <- counts_df$Geneid


length_for_dge <- length_vec[
  rownames(dge)
]


if (
  any(
    is.na(length_for_dge) |
    length_for_dge <= 0
  )
) {
  
  stop(
    "Missing or invalid gene lengths found."
  )
}


tmm_rpkm <- rpkm(
  dge,
  gene.length = length_for_dge
)


# ============================================================
# SAMPLE ORDER
# ============================================================

meta_counts$depth_num <- suppressWarnings(
  as.numeric(
    meta_counts$depth
  )
)


sample_order <- rownames(meta_counts)[
  order(
    meta_counts$group,
    meta_counts$depth_num,
    rownames(meta_counts)
  )
]


annotation_col <- data.frame(
  Oxygen = factor(
    meta_counts$group[
      match(
        sample_order,
        rownames(meta_counts)
      )
    ],
    levels = group_order
  ),
  row.names = sample_order
)


ann_colors <- list(
  Oxygen =
    base_colors[
      group_order
    ]
)


# ============================================================
# SELECT TOP 15 TAXONOMY-ELIGIBLE GENES PER GROUP
# ============================================================

sig_classified_ids <- intersect(
  sig_ids,
  classified_ids
)


if (length(sig_classified_ids) == 0) {
  
  stop(
    "No significant microbial genes meeting taxonomy requirements were found."
  )
}


rpkm_sig <- tmm_rpkm[
  intersect(
    rownames(tmm_rpkm),
    sig_classified_ids
  ),
  sample_order,
  drop = FALSE
]


selected_df <- select_top_n_deg_per_group_then_sort_by_rpkm(
  expr_mat = rpkm_sig,
  meta_df = meta_counts,
  group_order = group_order,
  deg_table = deg_all,
  n_per_group = top_n_per_group,
  fdr_cutoff = fdr_cutoff
)


cat(
  "\nSelected genes per oxygen group:\n"
)


print(
  table(
    selected_df$DominantGroup
  )
)


# ============================================================
# READ IS TRANSCRIPT ABUNDANCE
# ============================================================

is_df <- read_counts_auto(
  is_counts_file
)


is_gene_col <- guess_geneid_column(
  is_df
)


colnames(is_df)[
  colnames(is_df) == is_gene_col
] <- "Geneid"


is_df$Geneid <- trimws(
  as.character(
    is_df$Geneid
  )
)


is_sample_cols <- grep(
  "^PS",
  names(is_df),
  value = TRUE
)


if (length(is_sample_cols) == 0) {
  
  stop(
    "No PS sample columns found in IS table."
  )
}


is_clean_map <- vapply(
  is_sample_cols,
  canonical_sample_id,
  FUN.VALUE = character(1)
)


split_is <- split(
  seq_along(is_sample_cols),
  is_clean_map
)


is_mat_raw <- as.matrix(
  is_df[
    ,
    is_sample_cols,
    drop = FALSE
  ]
)


storage.mode(is_mat_raw) <- "numeric"


rownames(is_mat_raw) <- is_df$Geneid


is_mat <- do.call(
  cbind,
  lapply(
    split_is,
    function(ix) {
      
      if (length(ix) == 1) {
        
        out <- is_mat_raw[, ix]
        
      } else {
        
        out <- rowSums(
          is_mat_raw[
            ,
            ix,
            drop = FALSE
          ],
          na.rm = TRUE
        )
      }
      
      
      return(out)
    }
  )
)


colnames(is_mat) <- names(
  split_is
)


# ============================================================
# MATCH IS SAMPLES TO OXYGEN SAMPLE ORDER
# ============================================================

is_sample_order <- sample_order[
  sample_order %in%
    colnames(is_mat)
]


if (length(is_sample_order) == 0) {
  
  stop(
    "No IS samples match the sample order."
  )
}


annotation_col_is <- annotation_col[
  is_sample_order,
  ,
  drop = FALSE
]


# ============================================================
# COLUMN GAPS
# ============================================================

group_sizes_is <- table(
  annotation_col_is$Oxygen
)


group_sizes_is <- group_sizes_is[
  group_sizes_is > 0
]


if (length(group_sizes_is) > 1) {
  
  gaps_col_is <- cumsum(
    group_sizes_is
  )
  
  
  gaps_col_is <- gaps_col_is[
    -length(gaps_col_is)
  ]
  
} else {
  
  gaps_col_is <- NULL
}


# ============================================================
# SELECT THE SAME GENES FROM IS TABLE
# ============================================================

all_gene_order <- selected_df$Geneid


missing_genes <- setdiff(
  all_gene_order,
  rownames(is_mat)
)


if (length(missing_genes) > 0) {
  
  warning(
    length(missing_genes),
    " selected genes are missing from the IS table."
  )
}


all_gene_order <- all_gene_order[
  all_gene_order %in%
    rownames(is_mat)
]


if (length(all_gene_order) == 0) {
  
  stop(
    "None of the selected genes occur in the IS table."
  )
}


# ============================================================
# RAW IS COUNTS FOR SELECTED GENES
# ============================================================

all_is_counts <- is_mat[
  all_gene_order,
  is_sample_order,
  drop = FALSE
]


# ============================================================
# LOG10 IS
#
# TRUE ZERO -> NA for plotting -> grey55
# ============================================================

all_is_log <- log10_is_for_plot(
  all_is_counts
)


# ============================================================
# ROW LABELS
# ============================================================

all_is_labels <- make_custom_labels(
  gene_ids = rownames(all_is_log),
  anno_file = custom_anno_file
)


# ============================================================
# ROW GAPS
# ============================================================

selected_df_is <- selected_df[
  match(
    rownames(all_is_log),
    selected_df$Geneid
  ),
  ,
  drop = FALSE
]


row_sizes_all <- table(
  factor(
    selected_df_is$DominantGroup,
    levels = group_order
  )
)


row_sizes_all <- row_sizes_all[
  row_sizes_all > 0
]


if (length(row_sizes_all) > 1) {
  
  gaps_row_all <- cumsum(
    row_sizes_all
  )
  
  
  gaps_row_all <- gaps_row_all[
    -length(gaps_row_all)
  ]
  
} else {
  
  gaps_row_all <- NULL
}

# Labels shown beneath the heatmap columns.
# Keep underscores/hyphens from sample_metadata.csv, but remove _S###.
# Use the original IS-table sample names for display.
# This retains underscores and removes only the trailing _S###.
is_display_labels <- display_sample_label(
  is_sample_cols
)

names(is_display_labels) <- is_clean_map

sample_labels_is <- meta_counts$sample_name[
  match(
    is_sample_order,
    rownames(meta_counts)
  )
]

# Remove _S### and convert hyphens to underscores for plotting.
sample_labels_is <- sub(
  "_S[0-9]+$",
  "",
  sample_labels_is
)

sample_labels_is <- gsub(
  "[.-]",
  "_",
  sample_labels_is
)

# Plot-only copies with readable sample labels
all_is_plot <- all_is_log

colnames(all_is_plot) <- sample_labels_is

annotation_col_is_plot <- annotation_col_is

rownames(annotation_col_is_plot) <- sample_labels_is
# ============================================================
# CREATE FINAL ALL-GENE log10 IS HEATMAP
# ============================================================

gt_all_is <- make_labeled_pheatmap(
  mat = all_is_plot,
  labels_row = all_is_labels,
  labels_col = colnames(all_is_plot),
  annotation_col = annotation_col_is_plot,
  annotation_colors = ann_colors,
  group_order = group_order,
  gaps_row = gaps_row_all,
  gaps_col = gaps_col_is,
  fontsize = 12,
  fontsize_row = ifelse(
    nrow(all_is_plot) > 80,
    9,
    11
  ),
  fontsize_col = 10,
  cellwidth = 16,
  cellheight = 16
)

# ============================================================
# OUTPUT NAME
# ============================================================

all_is_base <- file.path(
  out_prefix,
  paste0(
    out_prefix,
    ".classified_all_genes_top",
    top_n_per_group,
    "_log10_IS_transcript_abundance"
  )
)


# ============================================================
# SAVE PNG + PDF + SVG
# ============================================================

save_heatmap(
  gt = gt_all_is,
  basename = all_is_base,
  png_width = 4100,
  png_height = 4000,
  pdf_width = 25,
  pdf_height = 24
)


# ============================================================
# EXPORT TABLE
#
# Restore true zeros to 0 in the exported table.
#
# This does NOT affect the heatmap.
# ============================================================

all_is_export <- all_is_log


zero_cells_export <- (
  is.na(all_is_export) &
    all_is_counts == 0
)


all_is_export[
  zero_cells_export
] <- 0


write.table(
  data.frame(
    Geneid = rownames(all_is_export),
    Label = all_is_labels,
    as.data.frame(
      all_is_export
    ),
    check.names = FALSE
  ),
  file = paste0(
    all_is_base,
    ".tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# ALSO WRITE RAW IS ABUNDANCE
# ============================================================

write.table(
  data.frame(
    Geneid = rownames(all_is_counts),
    Label = all_is_labels,
    as.data.frame(
      all_is_counts
    ),
    check.names = FALSE
  ),
  file = paste0(
    all_is_base,
    "_RAW.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# DONE
# ============================================================

message("")
message("DONE")
message("")

message(
  "The ALL-GENE log10 IS heatmap was produced; fungal analysis follows."
)

message(
  "True zero transcript abundance = grey55."
)

message(
  "Positive transcript abundance = log10(value)."
)

message(
  "Oxygen groups are labeled directly above their colored blocks."
)

message(
  "Separate Oxygen legend was removed."
)

message(
  "PNG, PDF, and SVG were created."
)

message(
  "SVG was written using svglite."
)

message("")

message(
  "Output base: ",
  all_is_base
)

message("")

message(
  "PNG exists: ",
  file.exists(
    paste0(
      all_is_base,
      ".png"
    )
  )
)

message(
  "PDF exists: ",
  file.exists(
    paste0(
      all_is_base,
      ".pdf"
    )
  )
)

message(
  "SVG exists: ",
  file.exists(
    paste0(
      all_is_base,
      ".svg"
    )
  )
)


# ============================================================
# FUNGAL-ONLY TOP 15 DEG GENES PER GROUP
# ============================================================

# Identify genes classified as Fungi in any available LCA rank.
fungal_tax_cols <- c(
  "LCA_species",
  "LCA_genus",
  "LCA_family",
  "LCA_order",
  "LCA_class",
  "LCA_phylum",
  "LCA_kingdom",
  "LCA_domain",
  "LCA_superkingdom"
)

fungal_tax_cols <- fungal_tax_cols[
  fungal_tax_cols %in% names(anno_df)
]

if (length(fungal_tax_cols) == 0) {
  stop("No LCA taxonomy columns were found for fungal filtering.")
}

fungal_idx <- rep(FALSE, nrow(anno_df))

for (cc in fungal_tax_cols) {
  
  fungal_idx <- fungal_idx |
    grepl(
      "fungi",
      as.character(anno_df[[cc]]),
      ignore.case = TRUE
    )
}

fungal_ids <- unique(
  anno_df$Geneid[
    fungal_idx &
      !is.na(anno_df$Geneid) &
      anno_df$Geneid != ""
  ]
)

# Apply the microbial phylum-or-more-specific requirement BEFORE top-15 selection.
sig_fungal_ids <- Reduce(
  intersect,
  list(sig_ids, fungal_ids, classified_ids)
)

cat(
  "\nSignificant fungal genes:",
  length(sig_fungal_ids),
  "\n"
)

if (length(sig_fungal_ids) == 0) {
  
  warning(
    "No significant fungal genes found; fungal heatmap was not created."
  )
  
} else {
  
  fungal_rpkm_sig <- tmm_rpkm[
    intersect(
      rownames(tmm_rpkm),
      sig_fungal_ids
    ),
    sample_order,
    drop = FALSE
  ]
  
  
  fungal_selected_df <- select_top_n_deg_per_group_then_sort_by_rpkm(
    expr_mat = fungal_rpkm_sig,
    meta_df = meta_counts,
    group_order = group_order,
    deg_table = deg_all,
    n_per_group = top_n_per_group,
    fdr_cutoff = fdr_cutoff
  )
  
  
  cat(
    "\nSelected fungal genes per oxygen group:\n"
  )
  
  print(
    table(
      fungal_selected_df$DominantGroup
    )
  )
  
  
  # Keep selected fungal genes that occur in the IS table
  
  fungal_gene_order <- fungal_selected_df$Geneid
  
  fungal_missing_genes <- setdiff(
    fungal_gene_order,
    rownames(is_mat)
  )
  
  if (length(fungal_missing_genes) > 0) {
    
    warning(
      length(fungal_missing_genes),
      " selected fungal genes are missing from the IS table."
    )
  }
  
  fungal_gene_order <- fungal_gene_order[
    fungal_gene_order %in%
      rownames(is_mat)
  ]
  
  
  if (length(fungal_gene_order) == 0) {
    
    warning(
      "None of the selected fungal genes occur in the IS table; ",
      "fungal heatmap was not created."
    )
    
  } else {
    
    # Raw and log10 IS abundance
    
    fungal_is_counts <- is_mat[
      fungal_gene_order,
      is_sample_order,
      drop = FALSE
    ]
    
    fungal_is_log <- log10_is_for_plot(
      fungal_is_counts
    )
    
    
    # Labels
    
    fungal_is_labels <- make_custom_labels(
      gene_ids = rownames(fungal_is_log),
      anno_file = custom_anno_file
    )
    
    
    # Row gaps between dominant oxygen groups
    
    fungal_selected_df_is <- fungal_selected_df[
      match(
        rownames(fungal_is_log),
        fungal_selected_df$Geneid
      ),
      ,
      drop = FALSE
    ]
    
    row_sizes_fungal <- table(
      factor(
        fungal_selected_df_is$DominantGroup,
        levels = group_order
      )
    )
    
    row_sizes_fungal <- row_sizes_fungal[
      row_sizes_fungal > 0
    ]
    
    if (length(row_sizes_fungal) > 1) {
      
      gaps_row_fungal <- cumsum(
        row_sizes_fungal
      )
      
      gaps_row_fungal <- gaps_row_fungal[
        -length(gaps_row_fungal)
      ]
      
    } else {
      
      gaps_row_fungal <- NULL
    }
    
    
    # Create fungal heatmap
    fungal_is_plot <- fungal_is_log
    
    colnames(fungal_is_plot) <- sample_labels_is
    
    annotation_col_fungal_plot <- annotation_col_is
    
    rownames(annotation_col_fungal_plot) <- sample_labels_is
    
    gt_fungal_is <- make_labeled_pheatmap(
      mat = fungal_is_plot,
      labels_row = fungal_is_labels,
      labels_col = colnames(fungal_is_plot),
      annotation_col = annotation_col_fungal_plot,
      annotation_colors = ann_colors,
      group_order = group_order,
      gaps_row = gaps_row_fungal,
      gaps_col = gaps_col_is,
      fontsize = 12,
      fontsize_row = ifelse(
        nrow(fungal_is_plot) > 80,
        9,
        11
      ),
      fontsize_col = 10,
      cellwidth = 16,
      cellheight = 16
    )
    
    
    fungal_is_base <- file.path(
      out_prefix,
      paste0(
        out_prefix,
        ".fungi_top",
        top_n_per_group,
        "_per_group_log10_IS_transcript_abundance"
      )
    )
    
    
    save_heatmap(
      gt = gt_fungal_is,
      basename = fungal_is_base,
      png_width = 4000,
      png_height = 4000,
      pdf_width = 25,
      pdf_height = 24
    )
    
    
    # Export log10 IS values, restoring true zeros as 0
    
    fungal_is_export <- fungal_is_log
    
    fungal_zero_cells_export <- (
      is.na(fungal_is_export) &
        fungal_is_counts == 0
    )
    
    fungal_is_export[
      fungal_zero_cells_export
    ] <- 0
    
    
    write.table(
      data.frame(
        Geneid = rownames(fungal_is_export),
        Label = fungal_is_labels,
        DominantGroup =
          fungal_selected_df_is$DominantGroup,
        as.data.frame(fungal_is_export),
        check.names = FALSE
      ),
      file = paste0(
        fungal_is_base,
        ".tsv"
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    
    # Export raw IS abundance
    
    write.table(
      data.frame(
        Geneid = rownames(fungal_is_counts),
        Label = fungal_is_labels,
        DominantGroup =
          fungal_selected_df_is$DominantGroup,
        as.data.frame(fungal_is_counts),
        check.names = FALSE
      ),
      file = paste0(
        fungal_is_base,
        "_RAW.tsv"
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
}

