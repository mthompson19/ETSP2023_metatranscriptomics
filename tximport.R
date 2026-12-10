# ============================================================
# Salmon -> tximport -> counts and length CSV
#
#
# - Imports each indexed CDS separately
# - No tx2gene aggregation
# - Keeps Salmon estimated counts
# - Sums technical lanes
# - Averages tximport effective lengths
# - Does NOT perform IS normalization
# ============================================================


# ----------------------------
# 1. Packages
# ----------------------------

# Install once if needed:
# install.packages(c("BiocManager", "stringr"))
# BiocManager::install("tximport")

library(tximport)
library(stringr)


# ----------------------------
# 2. Locations
# ----------------------------

quant_dir <- paste0(
  "/work/mat19/ETSP23/",
  "ribo0_RNA/all_ribo0/salmon_output_619"
)

out_file <- file.path(
  quant_dir,
  "gene_counts_length_ribo0.csv"
)


# ----------------------------
# 3. Find quant.sf files
# ----------------------------

files <- sort(
  list.files(
    path = quant_dir,
    pattern = "^quant\\.sf$",
    recursive = TRUE,
    full.names = TRUE
  )
)

if (length(files) == 0) {
  stop("No quant.sf files found in: ", quant_dir)
}

# Assumes each quant.sf is directly inside its
# sample/lane directory.

lane_names <- basename(
  dirname(files)
)

if (anyDuplicated(lane_names)) {
  stop(
    "Duplicate sample/lane directory names. ",
    "Check the directory layout."
  )
}

names(files) <- lane_names


# ----------------------------
# 4. Import Salmon estimates
# ----------------------------

# The index contains individual CDS features.
# txOut = TRUE retains those features without tx2gene.

txi <- tximport(
  files,
  type = "salmon",
  txOut = TRUE,
  countsFromAbundance = "no"
)


# ----------------------------
# 5. Identify technical lanes
# ----------------------------

# Example:
# PS1-cast16-10m_S12_L004
# PS1-cast16-10m_S12_L005
#
# Both become:
# PS1-cast16-10m_S12
#
# Biological identifiers such as -R1/-R2 are retained.

sample_names <- str_remove(
  lane_names,
  "_L00[0-9]+$"
)

sample_order <- unique(
  sample_names
)

lane_groups <- lapply(
  sample_order,
  function(sample) {
    which(sample_names == sample)
  }
)


# ----------------------------
# 6. Sum counts across lanes
# ----------------------------

collapse_sum <- function(mat) {
  
  result <- matrix(
    NA_real_,
    
    nrow = nrow(mat),
    ncol = length(sample_order),
    
    dimnames = list(
      rownames(mat),
      sample_order
    )
  )
  
  for (j in seq_along(lane_groups)) {
    
    result[, j] <- rowSums(
      mat[
        ,
        lane_groups[[j]],
        drop = FALSE
      ]
    )
  }
  
  result
}

counts_merged <- collapse_sum(
  txi$counts
)


# ----------------------------
# 7. Average lengths
# ----------------------------

collapse_mean <- function(mat) {
  
  result <- matrix(
    NA_real_,
    
    nrow = nrow(mat),
    ncol = length(sample_order),
    
    dimnames = list(
      rownames(mat),
      sample_order
    )
  )
  
  for (j in seq_along(lane_groups)) {
    
    result[, j] <- rowMeans(
      mat[
        ,
        lane_groups[[j]],
        drop = FALSE
      ]
    )
  }
  
  result
}

lengths_merged <- collapse_mean(
  txi$length
)

mean_length <- rowMeans(
  lengths_merged
)


# ----------------------------
# 8. Build output table
# ----------------------------

output <- data.frame(
  gene = rownames(counts_merged),
  
  counts_merged,
  
  Length = mean_length,
  
  check.names = FALSE
)


# ----------------------------
# 9. Save
# ----------------------------

if (file.exists(out_file)) {
  stop(
    "Output already exists. Change out_file ",
    "to avoid overwriting: ",
    out_file
  )
}

write.csv(
  output,
  file = out_file,
  row.names = FALSE,
  quote = TRUE
)

# Save a record of which lanes were combined.

write.csv(
  data.frame(
    lane = lane_names,
    sample = sample_names,
    quant_file = unname(files)
  ),
  
  file = paste0(
    out_file,
    ".sample_map.csv"
  ),
  
  row.names = FALSE
)

message(
  "Imported lane files: ",
  length(files)
)

message(
  "Merged samples: ",
  ncol(counts_merged)
)

message(
  "Indexed CDS features: ",
  nrow(counts_merged)
)

message(
  "Saved: ",
  out_file
)