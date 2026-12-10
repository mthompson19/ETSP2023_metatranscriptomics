
# ============================================================
# LOAD DATA
# ============================================================

PolyA <- read.csv(
  "gene_counts_length_polyA.csv",
  check.names = FALSE
)

dna <- read.csv(
  "gene_counts_length_poly_DNAA.csv",
  check.names = FALSE
)


# ============================================================
# CATEGORY LOOKUP TABLE
# ============================================================

cat_lookup <- unique(data.frame(
  
  station = c(
    rep("PS1", 14),
    rep("PS2", 13),
    rep("PS3", 11),
    rep("PS5", 8)
  ),
  
  depth = c(
    
    # PS1
    10, 40, 50, 70, 80, 100, 125, 135,
    150, 250, 373, 615, 1000, 2000,
    
    # PS2
    50, 60, 100, 110, 127, 180, 220, 600,
    637, 673, 1000, 2000, 4000,
    
    # PS3
    10, 50, 125, 140, 180, 200, 320, 350,
    473, 1000, 4700,
    
    # PS5
    10, 110, 120, 160, 260, 300, 473, 2000
  ),
  
  Category = c(
    
    # PS1
    "Surface", "Surface", "Surface",
    "Oxycline", "Oxycline", "Oxycline",
    "Interface", "Interface",
    "Anoxic", "Anoxic", "Anoxic",
    "Lower_Oxycline", "Lower_Oxycline",
    "Deep",
    
    # PS2
    "Surface", "Surface",
    "Oxycline", "Oxycline",
    "Interface",
    "Anoxic", "Anoxic",
    "Lower_Oxycline", "Lower_Oxycline",
    "Lower_Oxycline", "Lower_Oxycline",
    "Lower_Oxycline",
    "Deep",
    
    # PS3
    "Surface", "Surface",
    "Interface",
    "Anoxic", "Anoxic", "Anoxic",
    "Anoxic", "Anoxic", "Anoxic",
    "Lower_Oxycline",
    "Deep",
    
    # PS5
    "Surface",
    "Oxycline", "Oxycline", "Oxycline",
    "Interface",
    "Oxycline",
    "Lower_Oxycline", "Lower_Oxycline"
  ),
  
  stringsAsFactors = FALSE
))


# ============================================================
# BUILD SAMPLE METADATA
# ============================================================

make_sample_meta <- function(df, cat_lookup) {
  
  # All columns except gene and Length are samples
  sample_cols <- setdiff(
    names(df),
    c("gene", "Length")
  )
  
  sample_meta <- data.frame(
    sample = sample_cols,
    stringsAsFactors = FALSE
  )
  
  # ----------------------------------------------------------
  # Extract station from sample name
  #
  # Example:
  # PS1-10m-S001
  # becomes:
  # PS1
  # ----------------------------------------------------------
  
  sample_meta$station <- sub(
    "^([^-]+)-.*$",
    "\\1",
    sample_meta$sample
  )
  
  # ----------------------------------------------------------
  # Extract depth from sample name
  #
  # Example:
  # PS1-10m-S001
  # becomes:
  # 10
  # ----------------------------------------------------------
  
  sample_meta$depth <- as.numeric(
    sub(
      "^.*-([0-9]+)m-?.*$",
      "\\1",
      sample_meta$sample
    )
  )
  
  # Stop if depth could not be extracted
  if (any(is.na(sample_meta$depth))) {
    
    bad_samples <- sample_meta$sample[
      is.na(sample_meta$depth)
    ]
    
    stop(
      paste0(
        "These sample names could not be parsed for depth:\n",
        paste(bad_samples, collapse = "\n")
      )
    )
  }
  
  # ----------------------------------------------------------
  # Match station + depth to oxygen category
  # ----------------------------------------------------------
  
  sample_meta <- merge(
    sample_meta,
    cat_lookup,
    by = c("station", "depth"),
    all.x = TRUE,
    sort = FALSE
  )
  
  # ----------------------------------------------------------
  # Stop if any sample did not match lookup table
  # ----------------------------------------------------------
  
  if (any(is.na(sample_meta$Category))) {
    
    bad <- sample_meta[
      is.na(sample_meta$Category),
      ,
      drop = FALSE
    ]
    
    stop(
      paste0(
        "These samples did not match the station/depth lookup:\n",
        paste(bad$sample, collapse = "\n")
      )
    )
  }
  
  # ----------------------------------------------------------
  # Create grouping variables
  # ----------------------------------------------------------
  
  sample_meta$group_depth <- paste(
    sample_meta$station,
    sample_meta$depth,
    sample_meta$Category,
    sep = "__"
  )
  
  sample_meta$group_oxy <- sample_meta$Category
  
  return(sample_meta)
}


# Build metadata separately for PolyA and DNA
PolyA_meta <- make_sample_meta(
  PolyA,
  cat_lookup
)

dna_meta <- make_sample_meta(
  dna,
  cat_lookup
)


# ============================================================
# REMOVE SAMPLES NOT USED IN OXYGEN-GROUP FILTERING
# ============================================================

remove_deep_and_ps3_1000 <- function(sample_meta) {
  
  sample_meta <- sample_meta[
    !(sample_meta$Category == "Deep") &
      !(
        sample_meta$station == "PS3" &
          sample_meta$depth == 1000
      ),
    ,
    drop = FALSE
  ]
  
  # Make sure oxygen group is Category
  sample_meta$group_oxy <- sample_meta$Category
  
  return(sample_meta)
}


PolyA_meta_oxy <- remove_deep_and_ps3_1000(
  PolyA_meta
)

dna_meta_oxy <- remove_deep_and_ps3_1000(
  dna_meta
)


# ============================================================
# PRINT OXYGEN GROUP COUNTS
# ============================================================

cat("\n========================================\n")
cat("PolyA OXYGEN GROUPS\n")
cat("========================================\n")

print(
  table(PolyA_meta_oxy$group_oxy)
)


cat("\n========================================\n")
cat("DNA OXYGEN GROUPS\n")
cat("========================================\n")

print(
  table(dna_meta_oxy$group_oxy)
)


# ============================================================
# KEEP SAMPLES THAT REMAIN AFTER EXCLUSION
# ============================================================

PolyA_oxy_samples <- intersect(
  PolyA_meta_oxy$sample,
  names(PolyA)
)

dna_oxy_samples <- intersect(
  dna_meta_oxy$sample,
  names(dna)
)


# Make sure the number of samples matches metadata
if (
  length(PolyA_oxy_samples) !=
  nrow(PolyA_meta_oxy)
) {
  
  stop(
    "PolyA sample metadata and PolyA count matrix do not match."
  )
}


if (
  length(dna_oxy_samples) !=
  nrow(dna_meta_oxy)
) {
  
  stop(
    "DNA sample metadata and DNA count matrix do not match."
  )
}


# ============================================================
# SUBSET THE ACTUAL COUNT MATRICES
# ============================================================

PolyA_oxy <- PolyA[
  ,
  c(
    "gene",
    "Length",
    PolyA_oxy_samples
  ),
  drop = FALSE
]


dna_oxy <- dna[
  ,
  c(
    "gene",
    "Length",
    dna_oxy_samples
  ),
  drop = FALSE
]


# ============================================================
# FUNCTION:
# KEEP GENES PRESENT IN AT LEAST ONE SAMPLE
# FROM EVERY OXYGEN GROUP
# ============================================================

keep_present_in_all_oxygen_groups <- function(
    df,
    sample_meta,
    min_value = 1
) {
  
  # ----------------------------------------------------------
  # Identify sample columns
  # ----------------------------------------------------------
  
  sample_cols <- intersect(
    sample_meta$sample,
    names(df)
  )
  
  if (length(sample_cols) == 0) {
    
    stop(
      "No sample columns in metadata matched the dataframe."
    )
  }
  
  # ----------------------------------------------------------
  # Reorder metadata so it matches dataframe columns
  # ----------------------------------------------------------
  
  sample_meta <- sample_meta[
    match(
      sample_cols,
      sample_meta$sample
    ),
    ,
    drop = FALSE
  ]
  
  # ----------------------------------------------------------
  # Convert count matrix to numeric
  # ----------------------------------------------------------
  
  mat <- as.matrix(
    df[
      ,
      sample_cols,
      drop = FALSE
    ]
  )
  
  mode(mat) <- "numeric"
  
  # ----------------------------------------------------------
  # Oxygen group for every sample
  # ----------------------------------------------------------
  
  groups <- sample_meta$group_oxy
  
  oxygen_groups <- unique(groups)
  
  # ----------------------------------------------------------
  # Presence/absence matrix
  #
  # TRUE  = gene is present (>= min_value)
  # FALSE = gene absent (< min_value)
  # ----------------------------------------------------------
  
  present <- mat >= min_value
  
  # ----------------------------------------------------------
  # Create matrix:
  #
  # rows    = genes
  # columns = oxygen groups
  #
  # TRUE means gene occurs in at least one sample
  # within that oxygen group
  # ----------------------------------------------------------
  
  group_present <- matrix(
    FALSE,
    nrow = nrow(mat),
    ncol = length(oxygen_groups)
  )
  
  colnames(group_present) <- oxygen_groups
  
  # ----------------------------------------------------------
  # Check each oxygen group separately
  # ----------------------------------------------------------
  
  for (g in oxygen_groups) {
    
    idx <- which(
      groups == g
    )
    
    # For each gene:
    # TRUE if gene is present in ANY sample
    # within this oxygen group
    
    group_present[, g] <- apply(
      present[
        ,
        idx,
        drop = FALSE
      ],
      1,
      any,
      na.rm = TRUE
    )
  }
  
  # ----------------------------------------------------------
  # A gene is kept if it is present in at least
  # one sample in EVERY oxygen group
  # ----------------------------------------------------------
  
  keep <- rowSums(
    group_present
  ) == length(oxygen_groups)
  
  # ----------------------------------------------------------
  # Return results
  # ----------------------------------------------------------
  
  return(
    list(
      
      kept = df[
        keep,
        ,
        drop = FALSE
      ],
      
      dropped = df[
        !keep,
        ,
        drop = FALSE
      ],
      
      keep_ids = df$gene[
        keep
      ],
      
      drop_ids = df$gene[
        !keep
      ],
      
      group_presence = group_present
    )
  )
}


# ============================================================
# STEP 1:
# PolyA OXYGEN-GROUP FILTER
#
# Requirement:
# Gene must occur (>= 1) in AT LEAST ONE sample
# from EACH oxygen group
# ============================================================

PolyA_oxy_res <- keep_present_in_all_oxygen_groups(
  
  df = PolyA_oxy,
  
  sample_meta = PolyA_meta_oxy,
  
  min_value = 1
)


# ============================================================
# SAVE PolyA RESULTS
# ============================================================

write.csv(
  
  data.frame(
    gene = PolyA_oxy_res$keep_ids,
    stringsAsFactors = FALSE
  ),
  
  "PolyA_keep_after_oxygen_filter.csv",
  
  row.names = FALSE
)


write.csv(
  
  data.frame(
    gene = PolyA_oxy_res$drop_ids,
    stringsAsFactors = FALSE
  ),
  
  "PolyA_filtered_out_after_oxygen_filter.csv",
  
  row.names = FALSE
)


# ============================================================
# PRINT PolyA RESULTS
# ============================================================

cat("\n========================================\n")
cat("PolyA FILTER RESULTS\n")
cat("========================================\n")

cat(
  "PolyA genes before filter: ",
  nrow(PolyA),
  "\n"
)

cat(
  "PolyA genes kept: ",
  length(PolyA_oxy_res$keep_ids),
  "\n"
)

cat(
  "PolyA genes filtered out: ",
  length(PolyA_oxy_res$drop_ids),
  "\n"
)


# ============================================================
# STEP 2:
# TAKE PolyA-FILTERED-OUT GENES INTO DNA
# ============================================================

dna_subset <- dna_oxy[
  dna_oxy$gene %in%
    PolyA_oxy_res$drop_ids,
  ,
  drop = FALSE
]


# ============================================================
# DNA SAMPLE METADATA FOR THE SUBSET
# ============================================================

dna_subset_samples <- setdiff(
  names(dna_subset),
  c("gene", "Length")
)

dna_subset_meta <- dna_meta_oxy[
  dna_meta_oxy$sample %in%
    dna_subset_samples,
  ,
  drop = FALSE
]


# Reorder metadata to match DNA sample columns
dna_subset_meta <- dna_subset_meta[
  match(
    dna_subset_samples,
    dna_subset_meta$sample
  ),
  ,
  drop = FALSE
]


# ============================================================
# STEP 3:
# DNA OXYGEN-GROUP FILTER
#
# Same rule:
# Gene must be present in at least one sample
# within EVERY oxygen group
# ============================================================

dna_oxy_res <- keep_present_in_all_oxygen_groups(
  
  df = dna_subset,
  
  sample_meta = dna_subset_meta,
  
  min_value = 1
)


# ============================================================
# SAVE DNA RESULTS
# ============================================================

write.csv(
  
  data.frame(
    gene = dna_oxy_res$keep_ids,
    stringsAsFactors = FALSE
  ),
  
  "dna_keep_after_oxygen_filter.csv",
  
  row.names = FALSE
)


write.csv(
  
  data.frame(
    gene = dna_oxy_res$drop_ids,
    stringsAsFactors = FALSE
  ),
  
  "dna_filtered_out_after_oxygen_filter.csv",
  
  row.names = FALSE
)


# ============================================================
# PRINT DNA RESULTS
# ============================================================

cat("\n========================================\n")
cat("DNA FILTER RESULTS\n")
cat("========================================\n")

cat(
  "DNA genes entering DNA filter: ",
  nrow(dna_subset),
  "\n"
)

cat(
  "DNA genes kept: ",
  length(dna_oxy_res$keep_ids),
  "\n"
)

cat(
  "DNA genes filtered out: ",
  length(dna_oxy_res$drop_ids),
  "\n"
)


# ============================================================
# STEP 4:
# COMBINE ALL KEPT GENES
# ============================================================

all_kept <- unique(
  c(
    PolyA_oxy_res$keep_ids,
    dna_oxy_res$keep_ids
  )
)


# ============================================================
# FINAL PolyA COUNTS
# ============================================================

final_PolyA_counts <- PolyA[
  PolyA$gene %in% all_kept,
  ,
  drop = FALSE
]


# ============================================================
# SAVE FINAL PolyA COUNTS
# ============================================================

write.csv(
  
  final_PolyA_counts,
  
  "genes_from_all_oxygen_subsets_with_PolyA_counts.csv",
  
  row.names = FALSE
)


# ============================================================
# SAVE FINAL GENE LIST
# ============================================================

write.csv(
  
  data.frame(
    gene = all_kept,
    stringsAsFactors = FALSE
  ),
  
  "genes_from_all_oxygen_subsets_gene_ids.csv",
  
  row.names = FALSE
)




# ============================================================
# SUMMARY TABLE
# ============================================================

summary_tbl <- data.frame(
  
  step = c(
    "PolyA input",
    "PolyA after oxygen filter",
    "PolyA filtered out",
    "DNA subset from PolyA-filtered genes",
    "DNA after oxygen filter",
    "DNA filtered out",
    "Final combined gene list"
  ),
  
  genes_before = c(
    
    nrow(PolyA),
    
    nrow(PolyA_oxy),
    
    nrow(PolyA_oxy),
    
    nrow(dna_subset),
    
    nrow(dna_subset),
    
    nrow(dna_subset),
    
    NA
  ),
  
  genes_after = c(
    
    nrow(PolyA),
    
    length(
      PolyA_oxy_res$keep_ids
    ),
    
    length(
      PolyA_oxy_res$drop_ids
    ),
    
    nrow(dna_subset),
    
    length(
      dna_oxy_res$keep_ids
    ),
    
    length(
      dna_oxy_res$drop_ids
    ),
    
    length(all_kept)
  ),
  
  stringsAsFactors = FALSE
)


summary_tbl$genes_removed <-
  summary_tbl$genes_before -
  summary_tbl$genes_after


# ============================================================
# SAVE SUMMARY
# ============================================================

write.csv(
  
  summary_tbl,
  
  "gene_oxygen_filtering_summary.csv",
  
  row.names = FALSE
)


# ============================================================
# PRINT SUMMARY
# ============================================================

cat("\n========================================\n")
cat("FINAL SUMMARY\n")
cat("========================================\n")

print(summary_tbl)







#########################################################################
########################################################################
# Pairwise filtering
#
# 25% sample presence filtering
#
# polyA first, then DNA
#
# A gene is retained if it is present (count >= 1)
# in at least 25% of the samples within EACH target
# oxygen group.
#
# Target groups:
#   Oxycline
#   Lower_Oxycline
########################################################################


# ============================================================
# Read files
# ============================================================

PolyA <- read.csv(
  "gene_counts_length_polyA.csv",
  check.names = FALSE
)

dna <- read.csv(
  "gene_counts_length_poly_DNAA.csv",
  check.names = FALSE
)


# ============================================================
# Standardize gene column name
# ============================================================

if ("Geneid" %in% names(PolyA)) {
  names(PolyA)[names(PolyA) == "Geneid"] <- "gene"
}

if ("Geneid" %in% names(dna)) {
  names(dna)[names(dna) == "Geneid"] <- "gene"
}

if (!"gene" %in% names(PolyA)) {
  stop("PolyA file must contain a gene column.")
}

if (!"gene" %in% names(dna)) {
  stop("DNA file must contain a gene column.")
}


# ============================================================
# Categories to use
# ============================================================

target_categories <- c(
  "Oxycline",
  "Lower_Oxycline"
)


# ============================================================
# Minimum fraction of samples required
# ============================================================

min_fraction <- 0.25


# ============================================================
# Minimum count considered "present"
# ============================================================

min_value <- 1


# ============================================================
# Category lookup table
# ============================================================

cat_lookup <- unique(data.frame(
  
  station = c(
    rep("PS1", 14),
    rep("PS2", 13),
    rep("PS3", 11),
    rep("PS5", 8)
  ),
  
  depth = c(
    
    # PS1
    10, 40, 50, 70, 80, 100, 125, 135,
    150, 250, 373, 615, 1000, 2000,
    
    # PS2
    50, 60, 100, 110, 127, 180, 220, 600,
    637, 673, 1000, 2000, 4000,
    
    # PS3
    10, 50, 125, 140, 180, 200, 320, 350,
    473, 1000, 4700,
    
    # PS5
    10, 110, 120, 160, 260, 300, 473, 2000
  ),
  
  Category = c(
    
    # PS1
    "Surface", "Surface", "Surface",
    "Oxycline", "Oxycline", "Oxycline",
    "Interface", "Interface",
    "Anoxic", "Anoxic", "Anoxic",
    "Lower_Oxycline", "Lower_Oxycline",
    "Deep",
    
    # PS2
    "Surface", "Surface",
    "Oxycline", "Oxycline",
    "Interface",
    "Anoxic", "Anoxic",
    "Lower_Oxycline", "Lower_Oxycline",
    "Lower_Oxycline", "Lower_Oxycline",
    "Lower_Oxycline",
    "Deep",
    
    # PS3
    "Surface", "Surface",
    "Interface",
    "Anoxic", "Anoxic", "Anoxic",
    "Anoxic", "Anoxic", "Anoxic",
    "Lower_Oxycline",
    "Deep",
    
    # PS5
    "Surface",
    "Oxycline", "Oxycline", "Oxycline",
    "Interface",
    "Oxycline",
    "Lower_Oxycline", "Lower_Oxycline"
  ),
  
  stringsAsFactors = FALSE
))

# ============================================================
# Make sample metadata
# ============================================================

make_sample_meta <- function(df, cat_lookup) {
  
  sample_cols <- setdiff(
    names(df),
    c("gene", "Length")
  )
  
  sample_meta <- data.frame(
    sample = sample_cols,
    original_order = seq_along(sample_cols),
    stringsAsFactors = FALSE
  )
  
  # ----------------------------------------------------------
  # Extract station
  # ----------------------------------------------------------
  
  sample_meta$station <- sub(
    "^([^-]+)-.*$",
    "\\1",
    sample_meta$sample
  )
  
  # ----------------------------------------------------------
  # Extract depth
  # ----------------------------------------------------------
  
  sample_meta$depth <- as.numeric(
    sub(
      "^.*-([0-9]+)m-?.*$",
      "\\1",
      sample_meta$sample
    )
  )
  
  # ----------------------------------------------------------
  # Check depth parsing
  # ----------------------------------------------------------
  
  if (any(is.na(sample_meta$depth))) {
    
    bad <- sample_meta$sample[
      is.na(sample_meta$depth)
    ]
    
    stop(
      paste0(
        "Some sample names could not be parsed for depth:\n",
        paste(bad, collapse = "\n")
      )
    )
  }
  
  # ----------------------------------------------------------
  # Match station + depth to category
  # ----------------------------------------------------------
  
  sample_meta <- merge(
    sample_meta,
    cat_lookup,
    by = c("station", "depth"),
    all.x = TRUE,
    sort = FALSE
  )
  
  # Restore original sample order
  sample_meta <- sample_meta[
    order(sample_meta$original_order),
    ,
    drop = FALSE
  ]
  
  # ----------------------------------------------------------
  # Check category matching
  # ----------------------------------------------------------
  
  if (any(is.na(sample_meta$Category))) {
    
    bad <- sample_meta[
      is.na(sample_meta$Category),
      ,
      drop = FALSE
    ]
    
    stop(
      paste0(
        "These samples did not match the station/depth lookup:\n",
        paste(bad$sample, collapse = "\n")
      )
    )
  }
  
  sample_meta$group_oxy <- sample_meta$Category
  
  return(sample_meta)
}


# ============================================================
# Subset metadata to target oxygen groups
# ============================================================

subset_meta_to_categories <- function(
    sample_meta,
    categories
) {
  
  out <- sample_meta[
    sample_meta$Category %in% categories,
    ,
    drop = FALSE
  ]
  
  missing_cats <- setdiff(
    categories,
    unique(out$Category)
  )
  
  if (length(missing_cats) > 0) {
    
    stop(
      paste0(
        "These requested categories were not found: ",
        paste(missing_cats, collapse = ", ")
      )
    )
  }
  
  return(out)
}


# ============================================================
# NEW FILTERING FUNCTION
#
# Keep gene if it is present in at least 25% of samples
# within EACH oxygen group.
# ============================================================

keep_present_in_fraction <- function(
    df,
    sample_meta,
    min_fraction = 0.25,
    min_value = 1
) {
  
  if (nrow(df) == 0) {
    
    return(
      list(
        kept = df,
        dropped = df,
        keep_ids = character(0),
        drop_ids = character(0),
        group_fraction = data.frame()
      )
    )
  }
  
  # ----------------------------------------------------------
  # Identify sample columns
  # ----------------------------------------------------------
  
  sample_cols <- sample_meta$sample
  
  if (!all(sample_cols %in% names(df))) {
    
    missing <- sample_cols[
      !sample_cols %in% names(df)
    ]
    
    stop(
      paste0(
        "These sample columns are missing from the data frame:\n",
        paste(missing, collapse = "\n")
      )
    )
  }
  
  # ----------------------------------------------------------
  # Keep metadata in same order as dataframe
  # ----------------------------------------------------------
  
  sample_meta <- sample_meta[
    match(
      sample_cols,
      sample_meta$sample
    ),
    ,
    drop = FALSE
  ]
  
  # ----------------------------------------------------------
  # Convert counts to numeric
  # ----------------------------------------------------------
  
  mat <- as.matrix(
    df[
      ,
      sample_cols,
      drop = FALSE
    ]
  )
  
  mode(mat) <- "numeric"
  
  # ----------------------------------------------------------
  # Determine oxygen groups
  # ----------------------------------------------------------
  
  groups <- sample_meta$group_oxy
  
  group_levels <- unique(groups)
  
  # ----------------------------------------------------------
  # Matrix storing fraction of samples where each gene
  # is present within each oxygen group
  # ----------------------------------------------------------
  
  group_fraction <- matrix(
    NA_real_,
    nrow = nrow(mat),
    ncol = length(group_levels)
  )
  
  colnames(group_fraction) <- group_levels
  
  # ----------------------------------------------------------
  # Calculate fraction present for each group
  # ----------------------------------------------------------
  
  for (g in group_levels) {
    
    idx <- which(
      groups == g
    )
    
    group_mat <- mat[
      ,
      idx,
      drop = FALSE
    ]
    
    # TRUE = gene present in that sample
    present <- group_mat >= min_value
    
    # Fraction of samples where gene is present
    group_fraction[
      ,
      g
    ] <- rowMeans(
      present,
      na.rm = TRUE
    )
  }
  
  # ----------------------------------------------------------
  # Gene must meet the fraction threshold in EVERY group
  # ----------------------------------------------------------
  
  keep_matrix <- group_fraction >= min_fraction
  
  keep <- apply(
    keep_matrix,
    1,
    all
  )
  
  # ----------------------------------------------------------
  # Return results
  # ----------------------------------------------------------
  
  return(
    list(
      
      kept = df[
        keep,
        ,
        drop = FALSE
      ],
      
      dropped = df[
        !keep,
        ,
        drop = FALSE
      ],
      
      keep_ids = df$gene[
        keep
      ],
      
      drop_ids = df$gene[
        !keep
      ],
      
      group_fraction = data.frame(
        gene = df$gene,
        group_fraction,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    )
  )
}


# ============================================================
# Build metadata
# ============================================================

PolyA_meta <- make_sample_meta(
  PolyA,
  cat_lookup
)

dna_meta <- make_sample_meta(
  dna,
  cat_lookup
)


# ============================================================
# Select target oxygen groups
# ============================================================

PolyA_meta_so <- subset_meta_to_categories(
  PolyA_meta,
  target_categories
)

dna_meta_so <- subset_meta_to_categories(
  dna_meta,
  target_categories
)


# ============================================================
# Print sample counts
# ============================================================

cat("\n========================================\n")
cat("PolyA TARGET GROUPS\n")
cat("========================================\n")

print(
  table(PolyA_meta_so$Category)
)


cat("\n========================================\n")
cat("DNA TARGET GROUPS\n")
cat("========================================\n")

print(
  table(dna_meta_so$Category)
)


# ============================================================
# Print exact 25% requirement
# ============================================================

cat("\n========================================\n")
cat("25% PRESENCE REQUIREMENT\n")
cat("========================================\n")

for (g in target_categories) {
  
  PolyA_n <- sum(
    PolyA_meta_so$Category == g
  )
  
  dna_n <- sum(
    dna_meta_so$Category == g
  )
  
  cat(
    "\n", g, "\n",
    sep = ""
  )
  
  cat(
    "PolyA samples: ",
    PolyA_n,
    " -> required present: ",
    ceiling(PolyA_n * min_fraction),
    "\n",
    sep = ""
  )
  
  cat(
    "DNA samples:  ",
    dna_n,
    " -> required present: ",
    ceiling(dna_n * min_fraction),
    "\n",
    sep = ""
  )
}


# ============================================================
# STEP 1:
# polyA Oxycline + Lower_Oxycline filter
#
# Gene must be present in >= 25% of Oxycline samples
# AND >= 25% of Lower_Oxycline samples.
# ============================================================

PolyA_oxy_res <- keep_present_in_fraction(
  
  df = PolyA,
  
  sample_meta = PolyA_meta_so,
  
  min_fraction = min_fraction,
  
  min_value = min_value
)


PolyA_keep <- PolyA_oxy_res$keep_ids


# Genes that failed the PolyA filter
PolyA_filtered_out <- PolyA_oxy_res$drop_ids


# ============================================================
# Save PolyA kept genes
# ============================================================

write.csv(
  
  data.frame(
    gene = PolyA_keep,
    stringsAsFactors = FALSE
  ),
  
  "PolyA_keep_50percent_Oxycline_Lower_Oxycline.csv",
  
  row.names = FALSE
)


# ============================================================
# Save genes sent to DNA
# ============================================================

write.csv(
  
  data.frame(
    gene = PolyA_filtered_out,
    stringsAsFactors = FALSE
  ),
  
  "genes_sent_to_DNA_after_PolyA_50percent_Oxycline_Lower_Oxycline_filter.csv",
  
  row.names = FALSE
)


# ============================================================
# Save PolyA fraction table
#
# Shows the proportion of samples in each oxygen group
# where each gene was present.
# ============================================================

write.csv(
  
  PolyA_oxy_res$group_fraction,
  
  "PolyA_50percent_Oxycline_Lower_Oxycline_group_presence.csv",
  
  row.names = FALSE
)


# ============================================================
# STEP 2:
# DNA subset from PolyA-filtered-out genes
# ============================================================

dna_subset <- dna[
  dna$gene %in% PolyA_filtered_out,
  ,
  drop = FALSE
]


# ============================================================
# STEP 3:
# DNA Oxycline + Lower_Oxycline filter
#
# Same 25% rule
# ============================================================

dna_oxy_res <- keep_present_in_fraction(
  
  df = dna_subset,
  
  sample_meta = dna_meta_so,
  
  min_fraction = min_fraction,
  
  min_value = min_value
)


dna_keep <- dna_oxy_res$keep_ids


# ============================================================
# Save DNA kept genes
# ============================================================

write.csv(
  
  data.frame(
    gene = dna_keep,
    stringsAsFactors = FALSE
  ),
  
  "dna_keep_50percent_Oxycline_Lower_Oxycline.csv",
  
  row.names = FALSE
)


# ============================================================
# Save DNA fraction table
# ============================================================

write.csv(
  
  dna_oxy_res$group_fraction,
  
  "dna_50percent_Oxycline_Lower_Oxycline_group_presence.csv",
  
  row.names = FALSE
)


# ============================================================
# STEP 4:
# Combine retained genes
# ============================================================

all_kept <- unique(
  c(
    PolyA_keep,
    dna_keep
  )
)


# ============================================================
# Save final gene IDs
# ============================================================

write.csv(
  
  data.frame(
    gene = all_kept,
    stringsAsFactors = FALSE
  ),
  
  "genes_50percent_Oxycline_Lower_Oxycline_combined_gene_ids.csv",
  
  row.names = FALSE
)


# ============================================================
# Save final PolyA counts
# ============================================================

final_PolyA_counts <- PolyA[
  PolyA$gene %in% all_kept,
  ,
  drop = FALSE
]


write.csv(
  
  final_PolyA_counts,
  
  "genes_50percent_Oxycline_Lower_Oxycline_combined_with_PolyA_counts.csv",
  
  row.names = FALSE
)


# ============================================================
# STEP 5:
# Summary
# ============================================================

summary_tbl <- data.frame(
  
  step = c(
    "PolyA input",
    "PolyA after 25% oxygen-group filter",
    "Genes sent to DNA",
    "DNA subset input",
    "DNA after 25% oxygen-group filter",
    "Final combined gene list"
  ),
  
  genes_before = c(
    
    nrow(PolyA),
    
    nrow(PolyA),
    
    nrow(PolyA),
    
    nrow(dna_subset),
    
    nrow(dna_subset),
    
    NA
  ),
  
  genes_after = c(
    
    nrow(PolyA),
    
    length(PolyA_keep),
    
    length(PolyA_filtered_out),
    
    nrow(dna_subset),
    
    length(dna_keep),
    
    length(all_kept)
  ),
  
  stringsAsFactors = FALSE
)


summary_tbl$genes_removed <-
  summary_tbl$genes_before -
  summary_tbl$genes_after


# ============================================================
# Save summary
# ============================================================

write.csv(
  
  summary_tbl,
  
  "gene_filtering_summary_50percent_Oxycline_Lower_Oxycline.csv",
  
  row.names = FALSE
)


# ============================================================
# Print summary
# ============================================================

cat("\n========================================\n")
cat("FINAL SUMMARY\n")
cat("========================================\n")

print(summary_tbl)

cat(
  "\nFinal retained genes: ",
  length(all_kept),
  "\n",
  sep = ""
)


########################################################################
# OPTIONAL BASH COMMAND
#
# Extract final genes from polyA_lca_all_marf.clean.tsv
########################################################################

# awk 'NR==FNR {
#     gsub(/\r/, "", $1)
#     gsub(/"/, "", $1)
#     if (FNR > 1) ids[$1] = 1
#     next
# }
# FNR == 1 { print; next }
# {
#     id = $1
#     gsub(/\r/, "", id)
#     gsub(/"/, "", id)
#     if (id in ids) print
# }' \
# genes_50percent_Oxycline_Lower_Oxycline_combined_gene_ids.csv \
# polyA_lca_all_marf.clean.tsv \
# > polyA_lca_all_marf.clean.Oxycline_Lower_Oxycline_50percent_subset.tsv



########################################################################
# PAIRWISE OXYGEN-GROUP FILTERING
#
# For every unique pair of oxygen groups:
#
#   1. Filter polyA
#   2. Keep genes present in >= 25% of samples in BOTH groups
#   3. Send PolyA-filtered-out genes to DNA
#   4. Apply the same 25% rule to DNA
#
# Presence threshold:
#   count >= 1
#
# Sample prevalence threshold:
#   >= 25% of samples within each group
########################################################################


# ============================================================
# READ DATA
# ============================================================

PolyA <- read.csv(
  "gene_counts_length_polyA.csv",
  check.names = FALSE
)

dna <- read.csv(
  "gene_counts_length_poly_DNAA.csv",
  check.names = FALSE
)


# ============================================================
# STANDARDIZE GENE COLUMN
# ============================================================

if ("Geneid" %in% names(PolyA)) {
  names(PolyA)[names(PolyA) == "Geneid"] <- "gene"
}

if ("Geneid" %in% names(dna)) {
  names(dna)[names(dna) == "Geneid"] <- "gene"
}

if (!"gene" %in% names(PolyA)) {
  stop("PolyA file must contain a gene column.")
}

if (!"gene" %in% names(dna)) {
  stop("DNA file must contain a gene column.")
}


# ============================================================
# SETTINGS
# ============================================================

# All oxygen groups to compare
target_categories <- c(
  "Surface",
  "Oxycline",
  "Interface",
  "Anoxic",
  "Lower_Oxycline",
  "Deep"
)

# Minimum fraction of samples in which gene must be present
min_fraction <- 0.25

# Count threshold for calling a gene present
min_value <- 1


# ============================================================
# CATEGORY LOOKUP TABLE
# ============================================================

cat_lookup <- unique(data.frame(
  
  station = c(
    rep("PS1", 14),
    rep("PS2", 13),
    rep("PS3", 11),
    rep("PS5", 8)
  ),
  
  depth = c(
    
    # PS1
    10, 40, 50, 70, 80, 100, 125, 135,
    150, 250, 373, 615, 1000, 2000,
    
    # PS2
    50, 60, 100, 110, 127, 180, 220, 600,
    637, 673, 1000, 2000, 4000,
    
    # PS3
    10, 50, 125, 140, 180, 200, 320, 350,
    473, 1000, 4700,
    
    # PS5
    10, 110, 120, 160, 260, 300, 473, 2000
  ),
  
  Category = c(
    
    # PS1
    "Surface", "Surface", "Surface",
    "Oxycline", "Oxycline", "Oxycline",
    "Interface", "Interface",
    "Anoxic", "Anoxic", "Anoxic",
    "Lower_Oxycline", "Lower_Oxycline",
    "Deep",
    
    # PS2
    "Surface", "Surface",
    "Oxycline", "Oxycline",
    "Interface",
    "Anoxic", "Anoxic",
    "Lower_Oxycline", "Lower_Oxycline",
    "Lower_Oxycline", "Lower_Oxycline",
    "Lower_Oxycline",
    "Deep",
    
    # PS3
    "Surface", "Surface",
    "Interface",
    "Anoxic", "Anoxic", "Anoxic",
    "Anoxic", "Anoxic", "Anoxic",
    "Lower_Oxycline",
    "Deep",
    
    # PS5
    "Surface",
    "Oxycline", "Oxycline", "Oxycline",
    "Interface",
    "Oxycline",
    "Lower_Oxycline", "Lower_Oxycline"
  ),
  
  stringsAsFactors = FALSE
))


# ============================================================
# FUNCTION: BUILD SAMPLE METADATA
# ============================================================

make_sample_meta <- function(df, cat_lookup) {
  
  sample_cols <- setdiff(
    names(df),
    c("gene", "Length")
  )
  
  sample_meta <- data.frame(
    sample = sample_cols,
    original_order = seq_along(sample_cols),
    stringsAsFactors = FALSE
  )
  
  # Station
  sample_meta$station <- sub(
    "^([^-]+)-.*$",
    "\\1",
    sample_meta$sample
  )
  
  # Depth
  sample_meta$depth <- as.numeric(
    sub(
      "^.*-([0-9]+)m-?.*$",
      "\\1",
      sample_meta$sample
    )
  )
  
  # Check parsing
  if (any(is.na(sample_meta$depth))) {
    
    bad <- sample_meta$sample[
      is.na(sample_meta$depth)
    ]
    
    stop(
      paste0(
        "Could not parse depth from:\n",
        paste(bad, collapse = "\n")
      )
    )
  }
  
  # Match to category lookup
  sample_meta <- merge(
    sample_meta,
    cat_lookup,
    by = c("station", "depth"),
    all.x = TRUE,
    sort = FALSE
  )
  
  # Restore original sample order
  sample_meta <- sample_meta[
    order(sample_meta$original_order),
    ,
    drop = FALSE
  ]
  
  # Check category matching
  if (any(is.na(sample_meta$Category))) {
    
    bad <- sample_meta[
      is.na(sample_meta$Category),
      ,
      drop = FALSE
    ]
    
    stop(
      paste0(
        "These samples did not match the lookup table:\n",
        paste(bad$sample, collapse = "\n")
      )
    )
  }
  
  sample_meta$group_oxy <- sample_meta$Category
  
  return(sample_meta)
}


# ============================================================
# BUILD METADATA
# ============================================================

PolyA_meta <- make_sample_meta(
  PolyA,
  cat_lookup
)

dna_meta <- make_sample_meta(
  dna,
  cat_lookup
)


# ============================================================
# CHECK THAT ALL REQUESTED GROUPS EXIST
# ============================================================

missing_PolyA_groups <- setdiff(
  target_categories,
  unique(PolyA_meta$Category)
)

missing_dna_groups <- setdiff(
  target_categories,
  unique(dna_meta$Category)
)

if (length(missing_PolyA_groups) > 0) {
  stop(
    paste0(
      "PolyA is missing these groups: ",
      paste(missing_PolyA_groups, collapse = ", ")
    )
  )
}

if (length(missing_dna_groups) > 0) {
  stop(
    paste0(
      "DNA is missing these groups: ",
      paste(missing_dna_groups, collapse = ", ")
    )
  )
}


# ============================================================
# FUNCTION:
# FILTER GENES BY 25% PRESENCE IN EACH GROUP
# ============================================================

filter_by_group_fraction <- function(
    df,
    sample_meta,
    categories,
    min_fraction = 0.25,
    min_value = 1
) {
  
  # ----------------------------------------------------------
  # Samples belonging to requested categories
  # ----------------------------------------------------------
  
  meta <- sample_meta[
    sample_meta$Category %in% categories,
    ,
    drop = FALSE
  ]
  
  # ----------------------------------------------------------
  # Make sure all requested categories have samples
  # ----------------------------------------------------------
  
  missing <- setdiff(
    categories,
    unique(meta$Category)
  )
  
  if (length(missing) > 0) {
    
    stop(
      paste0(
        "Missing categories: ",
        paste(missing, collapse = ", ")
      )
    )
  }
  
  # ----------------------------------------------------------
  # Check sample columns
  # ----------------------------------------------------------
  
  sample_cols <- meta$sample
  
  if (!all(sample_cols %in% names(df))) {
    
    missing_samples <- sample_cols[
      !sample_cols %in% names(df)
    ]
    
    stop(
      paste0(
        "Missing sample columns:\n",
        paste(missing_samples, collapse = "\n")
      )
    )
  }
  
  # ----------------------------------------------------------
  # Match metadata to matrix order
  # ----------------------------------------------------------
  
  meta <- meta[
    match(
      sample_cols,
      meta$sample
    ),
    ,
    drop = FALSE
  ]
  
  # ----------------------------------------------------------
  # Count matrix
  # ----------------------------------------------------------
  
  mat <- as.matrix(
    df[
      ,
      sample_cols,
      drop = FALSE
    ]
  )
  
  mode(mat) <- "numeric"
  
  # ----------------------------------------------------------
  # Calculate fraction present within every group
  # ----------------------------------------------------------
  
  group_fraction <- matrix(
    NA_real_,
    nrow = nrow(mat),
    ncol = length(categories)
  )
  
  colnames(group_fraction) <- categories
  
  for (g in categories) {
    
    idx <- which(
      meta$Category == g
    )
    
    group_mat <- mat[
      ,
      idx,
      drop = FALSE
    ]
    
    present <- group_mat >= min_value
    
    group_fraction[
      ,
      g
    ] <- rowMeans(
      present,
      na.rm = TRUE
    )
  }
  
  # ----------------------------------------------------------
  # Gene must pass in EVERY requested group
  # ----------------------------------------------------------
  
  keep_matrix <- group_fraction >= min_fraction
  
  keep <- apply(
    keep_matrix,
    1,
    all
  )
  
  # ----------------------------------------------------------
  # Minimum number of samples actually required
  # ----------------------------------------------------------
  
  required_n <- sapply(
    categories,
    function(g) {
      
      n <- sum(
        meta$Category == g
      )
      
      ceiling(
        n * min_fraction
      )
    }
  )
  
  # ----------------------------------------------------------
  # Return
  # ----------------------------------------------------------
  
  list(
    
    kept = df[
      keep,
      ,
      drop = FALSE
    ],
    
    dropped = df[
      !keep,
      ,
      drop = FALSE
    ],
    
    keep_ids = df$gene[
      keep
    ],
    
    drop_ids = df$gene[
      !keep
    ],
    
    group_fraction = data.frame(
      gene = df$gene,
      group_fraction,
      check.names = FALSE,
      stringsAsFactors = FALSE
    ),
    
    sample_counts = table(
      factor(
        meta$Category,
        levels = categories
      )
    ),
    
    required_n = required_n
  )
}


# ============================================================
# GENERATE ALL UNIQUE PAIRS
# ============================================================

oxygen_pairs <- combn(
  target_categories,
  2,
  simplify = FALSE
)


cat(
  "\n========================================\n"
)

cat(
  "NUMBER OF PAIRWISE COMPARISONS: ",
  length(oxygen_pairs),
  "\n"
)

cat(
  "========================================\n"
)


# ============================================================
# CREATE OUTPUT DIRECTORY
# ============================================================

if (!dir.exists("pairwise_oxygen_results")) {
  
  dir.create(
    "pairwise_oxygen_results"
  )
}


# ============================================================
# STORE OVERALL RESULTS
# ============================================================

pairwise_summary <- list()


# ============================================================
# LOOP THROUGH EVERY OXYGEN-GROUP PAIR
# ============================================================

for (pair in oxygen_pairs) {
  
  group1 <- pair[1]
  group2 <- pair[2]
  
  # ----------------------------------------------------------
  # Make safe file names
  # ----------------------------------------------------------
  
  pair_name <- paste(
    group1,
    "vs",
    group2,
    sep = "_"
  )
  
  cat(
    "\n\n========================================\n"
  )
  
  cat(
    "PROCESSING: ",
    group1,
    " vs ",
    group2,
    "\n",
    sep = ""
  )
  
  cat(
    "========================================\n"
  )
  
  # ----------------------------------------------------------
  # Get PolyA metadata for this pair
  # ----------------------------------------------------------
  
  PolyA_pair_meta <- PolyA_meta[
    PolyA_meta$Category %in% pair,
    ,
    drop = FALSE
  ]
  
  dna_pair_meta <- dna_meta[
    dna_meta$Category %in% pair,
    ,
    drop = FALSE
  ]
  
  # ----------------------------------------------------------
  # Print sample numbers
  # ----------------------------------------------------------
  
  cat(
    "\nPolyA samples:\n"
  )
  
  print(
    table(PolyA_pair_meta$Category)
  )
  
  cat(
    "\nDNA samples:\n"
  )
  
  print(
    table(dna_pair_meta$Category)
  )
  
  # ----------------------------------------------------------
  # PolyA required sample counts
  # ----------------------------------------------------------
  
  PolyA_required <- sapply(
    pair,
    function(g) {
      
      n <- sum(
        PolyA_pair_meta$Category == g
      )
      
      ceiling(
        n * min_fraction
      )
    }
  )
  
  names(PolyA_required) <- pair
  
  cat(
    "\nPolyA required samples at 25%:\n"
  )
  
  print(
    PolyA_required
  )
  
  
  # ==========================================================
  # PolyA FILTER
  # ==========================================================
  
  PolyA_res <- filter_by_group_fraction(
    
    df = PolyA,
    
    sample_meta = PolyA_pair_meta,
    
    categories = pair,
    
    min_fraction = min_fraction,
    
    min_value = min_value
  )
  
  PolyA_keep <- PolyA_res$keep_ids
  
  PolyA_filtered_out <- PolyA_res$drop_ids
  
  
  # ==========================================================
  # SAVE PolyA KEPT GENES
  # ==========================================================
  
  write.csv(
    
    data.frame(
      gene = PolyA_keep,
      stringsAsFactors = FALSE
    ),
    
    file.path(
      "pairwise_oxygen_results",
      paste0(
        "PolyA_keep_",
        pair_name,
        ".csv"
      )
    ),
    
    row.names = FALSE
  )
  
  
  # ==========================================================
  # SAVE PolyA FILTERED-OUT GENES
  # ==========================================================
  
  write.csv(
    
    data.frame(
      gene = PolyA_filtered_out,
      stringsAsFactors = FALSE
    ),
    
    file.path(
      "pairwise_oxygen_results",
      paste0(
        "PolyA_filtered_out_",
        pair_name,
        ".csv"
      )
    ),
    
    row.names = FALSE
  )
  
  
  # ==========================================================
  # SAVE PolyA GROUP FRACTIONS
  # ==========================================================
  
  write.csv(
    
    PolyA_res$group_fraction,
    
    file.path(
      "pairwise_oxygen_results",
      paste0(
        "PolyA_group_fraction_",
        pair_name,
        ".csv"
      )
    ),
    
    row.names = FALSE
  )
  
  
  # ==========================================================
  # DNA SUBSET FROM PolyA-FILTERED-OUT GENES
  # ==========================================================
  
  dna_subset <- dna[
    dna$gene %in% PolyA_filtered_out,
    ,
    drop = FALSE
  ]
  
  
  # ==========================================================
  # DNA FILTER
  # ==========================================================
  
  dna_res <- filter_by_group_fraction(
    
    df = dna_subset,
    
    sample_meta = dna_pair_meta,
    
    categories = pair,
    
    min_fraction = min_fraction,
    
    min_value = min_value
  )
  
  dna_keep <- dna_res$keep_ids
  
  
  # ==========================================================
  # SAVE DNA KEPT GENES
  # ==========================================================
  
  write.csv(
    
    data.frame(
      gene = dna_keep,
      stringsAsFactors = FALSE
    ),
    
    file.path(
      "pairwise_oxygen_results",
      paste0(
        "dna_keep_",
        pair_name,
        ".csv"
      )
    ),
    
    row.names = FALSE
  )
  
  
  # ==========================================================
  # SAVE DNA GROUP FRACTIONS
  # ==========================================================
  
  write.csv(
    
    dna_res$group_fraction,
    
    file.path(
      "pairwise_oxygen_results",
      paste0(
        "dna_group_fraction_",
        pair_name,
        ".csv"
      )
    ),
    
    row.names = FALSE
  )
  
  
  # ==========================================================
  # COMBINE PolyA + DNA
  # ==========================================================
  
  all_kept <- unique(
    c(
      PolyA_keep,
      dna_keep
    )
  )
  
  
  # ==========================================================
  # SAVE COMBINED GENE IDS
  # ==========================================================
  
  write.csv(
    
    data.frame(
      gene = all_kept,
      stringsAsFactors = FALSE
    ),
    
    file.path(
      "pairwise_oxygen_results",
      paste0(
        "combined_genes_",
        pair_name,
        ".csv"
      )
    ),
    
    row.names = FALSE
  )
  
  
  # ==========================================================
  # SAVE PolyA COUNTS FOR COMBINED GENES
  # ==========================================================
  
  final_PolyA_counts <- PolyA[
    PolyA$gene %in% all_kept,
    ,
    drop = FALSE
  ]
  
  
  write.csv(
    
    final_PolyA_counts,
    
    file.path(
      "pairwise_oxygen_results",
      paste0(
        "combined_PolyA_counts_",
        pair_name,
        ".csv"
      )
    ),
    
    row.names = FALSE
  )
  
  
  # ==========================================================
  # STORE SUMMARY
  # ==========================================================
  
  pairwise_summary[[pair_name]] <- data.frame(
    
    oxygen_group_1 = group1,
    
    oxygen_group_2 = group2,
    
    PolyA_samples_group_1 =
      sum(PolyA_pair_meta$Category == group1),
    
    PolyA_samples_group_2 =
      sum(PolyA_pair_meta$Category == group2),
    
    PolyA_required_group_1 =
      PolyA_required[group1],
    
    PolyA_required_group_2 =
      PolyA_required[group2],
    
    PolyA_input_genes =
      nrow(PolyA),
    
    PolyA_kept =
      length(PolyA_keep),
    
    PolyA_filtered_out =
      length(PolyA_filtered_out),
    
    dna_input_genes =
      nrow(dna_subset),
    
    dna_kept =
      length(dna_keep),
    
    final_combined_genes =
      length(all_kept),
    
    stringsAsFactors = FALSE
  )
  
  
  # ==========================================================
  # PRINT RESULTS
  # ==========================================================
  
  cat(
    "\nPolyA genes kept: ",
    length(PolyA_keep),
    "\n",
    sep = ""
  )
  
  cat(
    "PolyA genes sent to DNA: ",
    length(PolyA_filtered_out),
    "\n",
    sep = ""
  )
  
  cat(
    "DNA genes kept: ",
    length(dna_keep),
    "\n",
    sep = ""
  )
  
  cat(
    "Final combined genes: ",
    length(all_kept),
    "\n",
    sep = ""
  )
}


# ============================================================
# COMBINE ALL PAIRWISE SUMMARIES
# ============================================================

pairwise_summary_df <- do.call(
  rbind,
  pairwise_summary
)

rownames(pairwise_summary_df) <- NULL


# ============================================================
# SAVE MASTER SUMMARY
# ============================================================

write.csv(
  
  pairwise_summary_df,
  
  "pairwise_oxygen_results/pairwise_oxygen_summary.csv",
  
  row.names = FALSE
)


# ============================================================
# PRINT MASTER SUMMARY
# ============================================================

cat(
  "\n\n========================================\n"
)

cat(
  "ALL PAIRWISE RESULTS\n"
)

cat(
  "========================================\n\n"
)

print(
  pairwise_summary_df
)