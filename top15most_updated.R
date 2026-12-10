
# ============================================================
# TOP 15 GENES BY OXYGEN CATEGORY
# log10 TRANSCRIPT ABUNDANCE HEATMAP
#
# IMPORTANT FIX:
#
# top15_genes_by_category.tsv uses:
#     Oxycline
#
# sample_metadata.csv uses:
#     Upper_Oxycline
#
# Therefore:
#     Oxycline -> Upper_Oxycline
#
# BEFORE Category is converted to a factor.
#
# ROW ORDER:
#
#     Surface
#     Upper Oxycline
#     Interface
#     Anoxic
#     Lower Oxycline
#
# Within each category:
#     decreasing total_abundance
#
# HEATMAP:
#
#     positive abundance -> log10(value)
#     true zero          -> grey55
#
# OUTPUT:
#
#     PNG
#     PDF
#     SVG
#     raw abundance TSV
#     log10 abundance TSV
#     exact final row-order TSV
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
  library(data.table)
  library(pheatmap)
  library(RColorBrewer)
  library(grid)
  library(gtable)
  library(svglite)
})


# ============================================================
# INPUT FILES
# ============================================================

genes_file <- "top15_genes_by_category.tsv"

meta_file <- "sample_metadata.csv"

anno_file <- "top15_most.csv"


# ============================================================
# OUTPUT FILES
# ============================================================

png_file <- "Top15_log10_abundance_heatmap_inter.png"

pdf_file <- "Top15_log10_abundance_heatmap_inter.pdf"

svg_file <- "Top15_log10_abundance_heatmap_inter.svg"

raw_file <- "Top15_raw_transcript_abundance_inter.tsv"

log_file <- "Top15_log10_transcript_abundance_inter.tsv"

row_order_file <- "Top15_final_row_order_inter.tsv"


# ============================================================
# READ DATA
# ============================================================

dt <- fread(
  genes_file
)

meta <- fread(
  meta_file
)

anno <- fread(
  anno_file
)


# ============================================================
# CHECK REQUIRED GENE-TABLE COLUMNS
# ============================================================

required_dt_cols <- c(
  "Gene",
  "Category",
  "total_abundance"
)


missing_dt_cols <- setdiff(
  required_dt_cols,
  names(dt)
)


if (length(missing_dt_cols) > 0) {
  
  stop(
    paste(
      "top15_genes_by_category.tsv is missing:",
      paste(
        missing_dt_cols,
        collapse = ", "
      )
    )
  )
}


# ============================================================
# CHECK REQUIRED METADATA COLUMNS
# ============================================================

required_meta_cols <- c(
  "sample_name",
  "Category",
  "station",
  "depth"
)


missing_meta_cols <- setdiff(
  required_meta_cols,
  names(meta)
)


if (length(missing_meta_cols) > 0) {
  
  stop(
    paste(
      "sample_metadata.csv is missing:",
      paste(
        missing_meta_cols,
        collapse = ", "
      )
    )
  )
}


# ============================================================
# CHECK ANNOTATION COLUMNS
# ============================================================

required_anno_cols <- c(
  "Gene",
  "Taxonomy",
  "Annotation"
)


missing_anno_cols <- setdiff(
  required_anno_cols,
  names(anno)
)


if (length(missing_anno_cols) > 0) {
  
  stop(
    paste(
      "top15_most.csv is missing:",
      paste(
        missing_anno_cols,
        collapse = ", "
      )
    )
  )
}


# ============================================================
# CLEAN GENE TABLE
# ============================================================

dt[, Gene := trimws(
  as.character(Gene)
)]


dt[, Category := trimws(
  as.character(Category)
)]


dt[, total_abundance := as.numeric(
  total_abundance
)]


# ============================================================
# CRITICAL FIX
#
# Gene table:
#     Oxycline
#
# Metadata / desired figure:
#     Upper_Oxycline
#
# Rename BEFORE making Category a factor.
# ============================================================

dt[
  Category == "Oxycline",
  Category := "Upper_Oxycline"
]


# ============================================================
# OXYGEN GROUP ORDER
# ============================================================

group_order <- c(
  "Surface",
  "Upper_Oxycline",
  "Interface",
  "Anoxic",
  "Lower_Oxycline"
)


# ============================================================
# DISPLAY NAMES
# ============================================================

oxygen_display_names <- c(
  Surface = "Surface",
  Upper_Oxycline = "Upper Oxycline",
  Interface = "Interface",
  Anoxic = "Anoxic",
  Lower_Oxycline = "Lower Oxycline"
)


# ============================================================
# OXYGEN COLORS
# ============================================================

ann_colors <- list(
  
  Oxygen = c(
    Surface = "lightblue2",
    Upper_Oxycline = "orange2",
    Interface = "green3",
    Anoxic = "blue4",
    Lower_Oxycline = "hotpink2"
  )
)


# ============================================================
# TRUE ZERO COLOR
# ============================================================

zero_color <- "grey55"


# ============================================================
# CHECK GENE CATEGORIES BEFORE FACTOR CONVERSION
# ============================================================

cat(
  "\nGene categories after Oxycline -> Upper_Oxycline:\n\n"
)


print(
  dt[
    ,
    .N,
    by = Category
  ]
)


# ============================================================
# CHECK FOR UNKNOWN CATEGORIES
# ============================================================

unknown_categories <- unique(
  dt[
    !Category %in% group_order,
    Category
  ]
)


if (length(unknown_categories) > 0) {
  
  stop(
    paste(
      "Unknown gene categories:",
      paste(
        unknown_categories,
        collapse = ", "
      )
    )
  )
}


# ============================================================
# SAVE ORIGINAL ROW NUMBER
#
# This provides a deterministic tie-breaker if two genes have
# identical total_abundance.
# ============================================================

dt[, original_row := .I]


# ============================================================
# CONVERT GENE CATEGORY TO ORDERED FACTOR
# ============================================================

dt[, Category := factor(
  Category,
  levels = group_order,
  ordered = TRUE
)]


# ============================================================
# VERIFY NO CATEGORY BECAME NA
# ============================================================

if (any(is.na(dt$Category))) {
  
  stop(
    "A gene Category became NA after factor conversion."
  )
}


# ============================================================
# SORT GENE TABLE FIRST
#
# 1. Oxygen category
# 2. Decreasing total abundance
# 3. Original row if abundance is tied
#
# IMPORTANT:
#
# We sort dt BEFORE creating mat_raw, mat, or labels.
# ============================================================

setorder(
  dt,
  Category,
  -total_abundance,
  original_row,
  na.last = TRUE
)


# ============================================================
# FINAL HEATMAP ROW NUMBER
# ============================================================

dt[, heatmap_row := .I]


# ============================================================
# CHECK FINAL CATEGORY COUNTS
#
# Should be 15 each.
# ============================================================

cat(
  "\nFinal genes per oxygen category:\n\n"
)


print(
  dt[
    ,
    .N,
    by = Category
  ]
)


# ============================================================
# CHECK FINAL CATEGORY BLOCKS
# ============================================================

category_character <- as.character(
  dt$Category
)


category_runs <- rle(
  category_character
)


cat(
  "\nFinal category blocks:\n\n"
)


print(
  data.table(
    Category = category_runs$values,
    N = category_runs$lengths
  )
)


# ============================================================
# VERIFY CATEGORY ORDER
# ============================================================

expected_present_order <- group_order[
  group_order %in%
    category_runs$values
]


if (
  !identical(
    category_runs$values,
    expected_present_order
  )
) {
  
  stop(
    paste0(
      "Categories are not in the expected order.\n",
      "Actual: ",
      paste(
        category_runs$values,
        collapse = " -> "
      ),
      "\nExpected: ",
      paste(
        expected_present_order,
        collapse = " -> "
      )
    )
  )
}


# ============================================================
# VERIFY 15 GENES PER CATEGORY
# ============================================================

category_counts <- dt[
  ,
  .N,
  by = Category
]


if (
  any(
    category_counts$N != 15
  )
) {
  
  warning(
    "At least one oxygen category does not contain exactly 15 genes."
  )
}


# ============================================================
# VERIFY TOTAL ABUNDANCE DESCENDS WITHIN EACH CATEGORY
# ============================================================

sort_check <- dt[
  ,
  .(
    correctly_sorted = {
      
      x <- total_abundance[
        !is.na(total_abundance)
      ]
      
      if (length(x) <= 1) {
        
        TRUE
        
      } else {
        
        all(
          diff(x) <= 0
        )
      }
    }
  ),
  by = Category
]


cat(
  "\nDescending total_abundance check:\n\n"
)


print(
  sort_check
)


if (
  any(
    !sort_check$correctly_sorted
  )
) {
  
  stop(
    "At least one category is not sorted by decreasing total_abundance."
  )
}


# ============================================================
# PRINT UPPER OXYCLINE FINAL ROW ORDER
# ============================================================

cat(
  "\n============================================================\n"
)

cat(
  "UPPER OXYCLINE FINAL GENE ORDER\n"
)

cat(
  "============================================================\n\n"
)


print(
  dt[
    Category == "Upper_Oxycline",
    .(
      heatmap_row,
      Gene,
      total_abundance,
      original_row
    )
  ]
)


# ============================================================
# CLEAN METADATA
# ============================================================

meta[, sample_name := trimws(
  as.character(sample_name)
)]


meta[, Category := trimws(
  as.character(Category)
)]


meta[, station := trimws(
  as.character(station)
)]


meta[, depth := as.numeric(
  depth
)]


# ============================================================
# STANDARDIZE SAMPLE NAMES
# ============================================================

meta[, sample_name := gsub(
  "\\.",
  "-",
  sample_name
)]


# ============================================================
# REMOVE DEEP
# ============================================================

meta <- meta[
  Category != "Deep"
]


# ============================================================
# REMOVE PS3 1000 m
# ============================================================

meta <- meta[
  !(
    station == "PS3" &
      depth == 1000
  )
]


# ============================================================
# METADATA GROUP
# ============================================================

meta[, group := factor(
  Category,
  levels = group_order,
  ordered = TRUE
)]


# ============================================================
# CHECK METADATA GROUPS
# ============================================================

if (
  any(
    is.na(
      meta$group
    )
  )
) {
  
  bad_meta_groups <- unique(
    meta$Category[
      is.na(
        meta$group
      )
    ]
  )
  
  
  stop(
    paste(
      "Metadata contains categories not in group_order:",
      paste(
        bad_meta_groups,
        collapse = ", "
      )
    )
  )
}


# ============================================================
# SORT METADATA
#
# Oxygen group -> depth -> sample name
# ============================================================

setorder(
  meta,
  group,
  depth,
  sample_name
)


# ============================================================
# FIND SAMPLE COLUMNS IN GENE TABLE
# ============================================================

available_sample_cols <- grep(
  "^PS",
  names(dt),
  value = TRUE
)


if (
  length(
    available_sample_cols
  ) == 0
) {
  
  stop(
    "No PS sample columns were found in top15_genes_by_category.tsv."
  )
}


# ============================================================
# KEEP METADATA SAMPLES PRESENT IN GENE TABLE
# ============================================================

meta <- meta[
  sample_name %in%
    available_sample_cols
]


if (
  nrow(
    meta
  ) == 0
) {
  
  stop(
    "No metadata samples match sample columns in the gene table."
  )
}


# ============================================================
# SORT AGAIN AFTER FILTERING
# ============================================================

setorder(
  meta,
  group,
  depth,
  sample_name
)


# ============================================================
# FINAL SAMPLE ORDER
# ============================================================

sample_cols <- as.character(
  meta$sample_name
)


# ============================================================
# PRINT SAMPLE ORDER
# ============================================================

cat(
  "\n============================================================\n"
)

cat(
  "FINAL SAMPLE ORDER\n"
)

cat(
  "============================================================\n\n"
)


print(
  meta[
    ,
    .(
      sample_name,
      depth,
      group
    )
  ]
)


# ============================================================
# BUILD RAW ABUNDANCE MATRIX
#
# IMPORTANT:
#
# dt is ALREADY in the correct final gene order.
#
# Therefore the matrix is constructed directly from sorted dt.
# ============================================================

mat_raw <- as.matrix(
  dt[
    ,
    ..sample_cols
  ]
)


storage.mode(
  mat_raw
) <- "numeric"


rownames(
  mat_raw
) <- as.character(
  dt$Gene
)


# ============================================================
# VERIFY MATRIX ROW ORDER
# ============================================================

if (
  !identical(
    rownames(
      mat_raw
    ),
    as.character(
      dt$Gene
    )
  )
) {
  
  stop(
    "Raw matrix row order does not match sorted gene table."
  )
}


# ============================================================
# VERIFY MATRIX COLUMN ORDER
# ============================================================

if (
  !identical(
    colnames(
      mat_raw
    ),
    sample_cols
  )
) {
  
  stop(
    "Raw matrix column order does not match metadata sample order."
  )
}


# ============================================================
# CHECK MATRIX
# ============================================================

if (
  any(
    mat_raw < 0,
    na.rm = TRUE
  )
) {
  
  stop(
    "Negative transcript abundance values were found."
  )
}


# ============================================================
# COUNT TRUE ZEROS
# ============================================================

zero_cells <- (
  !is.na(
    mat_raw
  ) &
    mat_raw == 0
)


cat(
  "\nTrue zero-abundance cells:",
  sum(
    zero_cells
  ),
  "\n"
)


cat(
  "Positive-abundance cells:",
  sum(
    mat_raw > 0,
    na.rm = TRUE
  ),
  "\n"
)


# ============================================================
# CREATE LOG10 MATRIX
#
# True zero:
#     NA for plotting
#
# Positive:
#     log10(value)
#
# This does NOT change mat_raw.
# ============================================================

mat <- mat_raw


mat[
  zero_cells
] <- NA_real_


mat <- log10(
  mat
)


# ============================================================
# VERIFY LOG10 MATRIX
# ============================================================

if (
  any(
    is.infinite(
      mat
    ),
    na.rm = TRUE
  )
) {
  
  stop(
    "Infinite values remain after log10 transformation."
  )
}


cat(
  "\nRange of positive log10 transcript abundance:\n"
)


print(
  range(
    mat,
    na.rm = TRUE
  )
)


# ============================================================
# VERIFY LOG MATRIX ROW ORDER
# ============================================================

if (
  !identical(
    rownames(
      mat
    ),
    as.character(
      dt$Gene
    )
  )
) {
  
  stop(
    "Log10 matrix row order does not match sorted gene table."
  )
}


# ============================================================
# CLEAN ANNOTATION
# ============================================================

anno[, Gene := trimws(
  as.character(Gene)
)]


anno[, Taxonomy := trimws(
  as.character(Taxonomy)
)]


anno[, Annotation := trimws(
  as.character(Annotation)
)]


# ============================================================
# REMOVE DUPLICATE ANNOTATION ROWS
# ============================================================

anno <- anno[
  !duplicated(
    Gene
  )
]


# ============================================================
# CREATE ROW LABELS
#
# IMPORTANT:
#
# Labels are created AFTER dt is sorted.
#
# No separate labels[ord] step is needed.
# ============================================================

labels <- as.character(
  dt$Gene
)


idx <- match(
  dt$Gene,
  anno$Gene
)


matched <- !is.na(
  idx
)


labels[
  matched
] <- paste0(
  anno$Taxonomy[
    idx[matched]
  ],
  " | ",
  anno$Annotation[
    idx[matched]
  ]
)


# ============================================================
# CLEAN UNANNOTATED LABELS
# ============================================================

labels <- gsub(
  "\\s*\\|\\s*Unannotated$",
  "",
  labels
)


labels <- gsub(
  "\\s*\\|\\s*$",
  "",
  labels
)


# ============================================================
# LABEL CHECK
# ============================================================

if (
  length(
    labels
  ) !=
  nrow(
    mat
  )
) {
  
  stop(
    "Number of row labels does not match number of heatmap rows."
  )
}


# ============================================================
# ROW GAPS
#
# Because dt is already sorted into contiguous blocks,
# use the category runs directly.
# ============================================================

row_block_sizes <- category_runs$lengths


if (
  length(
    row_block_sizes
  ) > 1
) {
  
  gaps_row <- cumsum(
    row_block_sizes
  )
  
  
  gaps_row <- gaps_row[
    -length(
      gaps_row
    )
  ]
  
} else {
  
  gaps_row <- NULL
}


cat(
  "\nRow gaps:\n"
)


print(
  gaps_row
)


# ============================================================
# FINAL CATEGORY POSITIONS
# ============================================================

category_positions <- dt[
  ,
  .(
    first_row = min(
      heatmap_row
    ),
    last_row = max(
      heatmap_row
    ),
    n_genes = .N
  ),
  by = Category
]


cat(
  "\nFinal heatmap row blocks:\n\n"
)


print(
  category_positions
)


# ============================================================
# COLUMN ANNOTATION
# ============================================================

annotation_col <- data.frame(
  
  Oxygen = factor(
    as.character(
      meta$group
    ),
    levels = group_order,
    ordered = TRUE
  ),
  
  row.names =
    as.character(
      meta$sample_name
    )
)


# ============================================================
# VERIFY COLUMN ANNOTATION
# ============================================================

if (
  !identical(
    rownames(
      annotation_col
    ),
    colnames(
      mat
    )
  )
) {
  
  stop(
    "Column annotation order does not match heatmap columns."
  )
}


# ============================================================
# COLUMN GAPS
# ============================================================

oxygen_vector <- as.character(
  annotation_col$Oxygen
)


oxygen_runs <- rle(
  oxygen_vector
)


cat(
  "\nColumn oxygen blocks:\n\n"
)


print(
  data.table(
    Oxygen = oxygen_runs$values,
    N = oxygen_runs$lengths
  )
)


if (
  length(
    oxygen_runs$lengths
  ) > 1
) {
  
  gaps_col <- cumsum(
    oxygen_runs$lengths
  )
  
  
  gaps_col <- gaps_col[
    -length(
      gaps_col
    )
  ]
  
} else {
  
  gaps_col <- NULL
}


# ============================================================
# SAMPLE COUNTS
# ============================================================

cat(
  "\nSamples per oxygen group:\n\n"
)


print(
  table(
    annotation_col$Oxygen,
    useNA = "ifany"
  )
)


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
# FUNCTION TO ADD CUSTOM LABELS TO PHEATMAP
# ============================================================

add_heatmap_labels <- function(
    ph,
    annotation_col,
    group_order,
    oxygen_display_names,
    legend_title = "log10\n(IS)",
    zero_color = "grey55"
) {
  
  gt <- ph$gtable
  
  
  # ==========================================================
  # FIND MATRIX
  # ==========================================================
  
  matrix_idx <- which(
    gt$layout$name ==
      "matrix"
  )
  
  
  if (
    length(
      matrix_idx
    ) == 0
  ) {
    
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
  # FIND COLUMN ANNOTATION
  # ==========================================================
  
  annotation_idx <- which(
    gt$layout$name ==
      "col_annotation"
  )
  
  
  if (
    length(
      annotation_idx
    ) > 0
  ) {
    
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
    pos =
      annotation_row - 1
  )
  
  
  label_row <- annotation_row
  
  
  # ==========================================================
  # OXYGEN GROUP LABELS
  # ==========================================================
  
  oxygen <- as.character(
    annotation_col$Oxygen
  )
  
  
  n_samples <- length(
    oxygen
  )
  
  
  if (
    n_samples == 0
  ) {
    
    stop(
      "No samples found in annotation_col."
    )
  }
  
  
  present_groups <- group_order[
    group_order %in%
      unique(
        oxygen
      )
  ]
  
  
  group_label_grobs <- list()
  
  
  for (
    g in present_groups
  ) {
    
    sample_index <- which(
      oxygen == g
    )
    
    
    if (
      length(
        sample_index
      ) == 0
    ) {
      
      next
    }
    
    
    x_center <- (
      mean(
        range(
          sample_index
        )
      ) - 0.5
    ) / n_samples
    
    
    display_name <- oxygen_display_names[
      g
    ]
    
    
    if (
      length(
        display_name
      ) == 0 ||
      is.na(
        display_name
      )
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
        fontsize = 10,
        fontface = "bold"
      )
    )
  }
  
  
  # ==========================================================
  # ADD OXYGEN LABELS
  # ==========================================================
  
  if (
    length(
      group_label_grobs
    ) > 0
  ) {
    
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
  # FIND CONTINUOUS LEGEND
  # ==========================================================
  
  legend_idx <- which(
    gt$layout$name ==
      "legend"
  )
  
  
  # ==========================================================
  # ADD LEGEND TITLE
  # ==========================================================
  
  if (
    length(
      legend_idx
    ) > 0
  ) {
    
    legend_left <- gt$layout$l[
      legend_idx[1]
    ]
    
    
    legend_right <- gt$layout$r[
      legend_idx[1]
    ]
    
    
    legend_title_grob <- textGrob(
      label = legend_title,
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
        fontsize = 9,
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
  # FIND LEGEND AGAIN
  # ==========================================================
  
  legend_idx <- which(
    gt$layout$name ==
      "legend"
  )
  
  
  # ==========================================================
  # ADD GREY ZERO KEY
  # ==========================================================
  
  if (
    length(
      legend_idx
    ) > 0
  ) {
    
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
      pos =
        legend_bottom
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
          fontsize = 9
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
  
  
  return(
    gt
  )
}


# ============================================================
# CREATE HEATMAP
# ============================================================

ph <- pheatmap(
  
  mat,
  
  # Positive abundance color scale
  
  color =
    heat_cols,
  
  
  # True zero
  
  na_col =
    zero_color,
  
  
  # No clustering = preserve exact row/column order
  
  cluster_rows =
    FALSE,
  
  cluster_cols =
    FALSE,
  
  scale =
    "none",
  
  
  # Borders
  
  border_color =
    "black",
  
  
  # Column oxygen annotation
  
  annotation_col =
    annotation_col,
  
  annotation_colors =
    ann_colors,
  
  annotation_legend =
    FALSE,
  
  
  # Group gaps
  
  gaps_row =
    gaps_row,
  
  gaps_col =
    gaps_col,
  
  
  # Row labels
  
  labels_row =
    labels,
  
  show_rownames =
    TRUE,
  
  show_colnames =
    TRUE,
  
  
  # Font
  
  fontsize_row =
    8,
  
  fontsize_col =
    8,
  
  
  # Cell size
  
  cellwidth =
    14,
  
  cellheight =
    14,
  
  
  # Do not draw yet
  
  silent =
    TRUE
)


# ============================================================
# FINAL ROW ORDER CHECK
# ============================================================

if (
  !identical(
    rownames(
      mat
    ),
    as.character(
      dt$Gene
    )
  )
) {
  
  stop(
    "Final matrix does not match final gene-table row order."
  )
}


# ============================================================
# ADD CUSTOM FIGURE LABELS
# ============================================================

gt <- add_heatmap_labels(
  ph = ph,
  annotation_col = annotation_col,
  group_order = group_order,
  oxygen_display_names = oxygen_display_names,
  legend_title = "log10\n(IS)",
  zero_color = zero_color
)


# ============================================================
# SAVE PNG
# ============================================================

png(
  filename = png_file,
  width = 6000,
  height = 6000,
  res = 300
)


grid.newpage()

grid.draw(
  gt
)


dev.off()


# ============================================================
# VERIFY PNG
# ============================================================

if (
  !file.exists(
    png_file
  ) ||
  is.na(
    file.info(
      png_file
    )$size
  ) ||
  file.info(
    png_file
  )$size == 0
) {
  
  stop(
    "PNG failed to write."
  )
}


# ============================================================
# SAVE PDF
# ============================================================

pdf(
  file = pdf_file,
  width = 14,
  height = 14
)


grid.newpage()

grid.draw(
  gt
)


dev.off()


# ============================================================
# VERIFY PDF
# ============================================================

if (
  !file.exists(
    pdf_file
  ) ||
  is.na(
    file.info(
      pdf_file
    )$size
  ) ||
  file.info(
    pdf_file
  )$size == 0
) {
  
  stop(
    "PDF failed to write."
  )
}


# ============================================================
# SAVE SVG
#
# Use svglite because base svg() had the Cairo DLL problem.
# ============================================================

svglite(
  file = svg_file,
  width = 24,
  height = 24
)


grid.newpage()

grid.draw(
  gt
)


dev.off()


# ============================================================
# VERIFY SVG
# ============================================================

if (
  !file.exists(
    svg_file
  ) ||
  is.na(
    file.info(
      svg_file
    )$size
  ) ||
  file.info(
    svg_file
  )$size == 0
) {
  
  stop(
    "SVG failed to write."
  )
}


# ============================================================
# EXPORT RAW ABUNDANCE TABLE
#
# Exact same row order as heatmap.
#
# True zero remains 0.
# ============================================================

raw_output <- data.table(
  
  Heatmap_row =
    seq_len(
      nrow(
        mat_raw
      )
    ),
  
  Category =
    as.character(
      dt$Category
    ),
  
  Gene =
    rownames(
      mat_raw
    ),
  
  total_abundance =
    dt$total_abundance,
  
  Label =
    labels
)


raw_output <- cbind(
  raw_output,
  as.data.table(
    mat_raw
  )
)


fwrite(
  raw_output,
  raw_file,
  sep = "\t"
)


# ============================================================
# VERIFY RAW TABLE
# ============================================================

if (
  !file.exists(
    raw_file
  ) ||
  is.na(
    file.info(
      raw_file
    )$size
  ) ||
  file.info(
    raw_file
  )$size == 0
) {
  
  stop(
    "Raw abundance table failed to write."
  )
}


# ============================================================
# EXPORT LOG10 TABLE
#
# Restore true zeros to 0 in exported table.
#
# This does NOT affect the figure.
# ============================================================

mat_log_output <- mat


zero_output_cells <- (
  is.na(
    mat_log_output
  ) &
    mat_raw == 0
)


mat_log_output[
  zero_output_cells
] <- 0


log_output <- data.table(
  
  Heatmap_row =
    seq_len(
      nrow(
        mat_log_output
      )
    ),
  
  Category =
    as.character(
      dt$Category
    ),
  
  Gene =
    rownames(
      mat_log_output
    ),
  
  total_abundance =
    dt$total_abundance,
  
  Label =
    labels
)


log_output <- cbind(
  log_output,
  as.data.table(
    mat_log_output
  )
)


fwrite(
  log_output,
  log_file,
  sep = "\t"
)


# ============================================================
# VERIFY LOG TABLE
# ============================================================

if (
  !file.exists(
    log_file
  ) ||
  is.na(
    file.info(
      log_file
    )$size
  ) ||
  file.info(
    log_file
  )$size == 0
) {
  
  stop(
    "Log10 abundance table failed to write."
  )
}


# ============================================================
# EXPORT EXACT FINAL ROW ORDER
#
# This tells you EXACTLY what each heatmap row represents.
# ============================================================

row_order_output <- data.table(
  
  Heatmap_row =
    dt$heatmap_row,
  
  Category =
    as.character(
      dt$Category
    ),
  
  Gene =
    dt$Gene,
  
  total_abundance =
    dt$total_abundance,
  
  Label =
    labels,
  
  Original_input_row =
    dt$original_row
)


fwrite(
  row_order_output,
  row_order_file,
  sep = "\t"
)


# ============================================================
# VERIFY ROW ORDER TABLE
# ============================================================

if (
  !file.exists(
    row_order_file
  ) ||
  is.na(
    file.info(
      row_order_file
    )$size
  ) ||
  file.info(
    row_order_file
  )$size == 0
) {
  
  stop(
    "Row-order table failed to write."
  )
}


# ============================================================
# FINAL UPPER OXYCLINE CHECK
# ============================================================

cat(
  "\n============================================================\n"
)

cat(
  "UPPER OXYCLINE ROWS IN FINAL FIGURE\n"
)

cat(
  "============================================================\n\n"
)


print(
  row_order_output[
    Category ==
      "Upper_Oxycline"
  ]
)


# ============================================================
# FINAL OUTPUT CHECK
# ============================================================

output_check <- data.table(
  
  File = c(
    png_file,
    pdf_file,
    svg_file,
    raw_file,
    log_file,
    row_order_file
  )
)


output_check[, Exists := file.exists(
  File
)]


output_check[, Size_bytes := file.info(
  File
)$size]


output_check[, Status := ifelse(
  Exists &
    !is.na(
      Size_bytes
    ) &
    Size_bytes > 0,
  "OK",
  "FAILED"
)]


cat(
  "\n============================================================\n"
)

cat(
  "OUTPUT CHECK\n"
)

cat(
  "============================================================\n\n"
)


print(
  output_check
)


# ============================================================
# FINAL CATEGORY CHECK
# ============================================================

cat(
  "\n============================================================\n"
)

cat(
  "FINAL HEATMAP ROW BLOCKS\n"
)

cat(
  "============================================================\n\n"
)


print(
  row_order_output[
    ,
    .(
      First_row = min(
        Heatmap_row
      ),
      Last_row = max(
        Heatmap_row
      ),
      N = .N
    ),
    by = Category
  ]
)


# ============================================================
# DONE
# ============================================================

message("")
message("============================================================")
message("DONE")
message("============================================================")
message("")

message(
  "Oxycline in the gene table was converted to Upper_Oxycline."
)

message(
  "Gene table was sorted BEFORE constructing the matrix."
)

message(
  "Expected row blocks:"
)

message(
  "  Surface: rows 1-15"
)

message(
  "  Upper Oxycline: rows 16-30"
)

message(
  "  Interface: rows 31-45"
)

message(
  "  Anoxic: rows 46-60"
)

message(
  "  Lower Oxycline: rows 61-75"
)

message("")

message(
  "Within each block, genes are ordered by decreasing total_abundance."
)

message(
  "True zero transcript abundance is grey55."
)

message(
  "Zeros were not replaced by an artificial low value."
)

message(
  "Positive values are log10 transcript abundance."
)

message(
  "SVG was written with svglite."
)

message("")

message(
  "Exact final row order:"
)

message(
  row_order_file
)