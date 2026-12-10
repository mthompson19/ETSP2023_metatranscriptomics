
library(data.table)
library(stringr)

# ---------------- User settings ----------------
counts_file <- "gene_counts_length_ribo0.csv"   # CSV input
water_file  <- "volfiltETSP.txt"
tax_file    <- "ribo0_lca_all_marf.clean.tsv"

out_gene_file        <- "gene_counts_length_IS_by_gene_tax.tsv"
out_sample_file      <- "gene_counts_length_ribo0_IS_by_sample.tsv"
out_top10_file       <- "gene_counts_length_ribo0_IS_top10_tax.tsv"
out_top30_file       <- "gene_counts_length_ribo0_IS_top30_tax.tsv"
out_top50_file       <- "gene_counts_length_ribo0_IS_top50_tax.tsv"

out_fungi_gene_file  <- "gene_counts_length_ribo0_IS_fungi_by_gene_tax.tsv"
out_fungi_top10_file <- "gene_counts_length_ribo0_IS_fungi_top10_tax.tsv"
out_fungi_top30_file <- "gene_counts_length_ribo0_IS_fungi_top30_tax.tsv"
out_fungi_top50_file <- "gene_counts_length_ribo0_IS_fungi_top50_tax.tsv"

# ---------------- Helpers ----------------
normalize_count_sample <- function(x) {
  # For count-file column names like: PS1-cast18-70m_S207
  x <- basename(as.character(x))
  x
}

normalize_water_sample <- function(x) {
  # For water-file paths like:
  # ./bowtie/PS1-cast18-70m_S207_L004/PS1-cast18-70m_S207_L004.sorted.bam
  x <- basename(dirname(as.character(x)))   # PS1-cast18-70m_S207_L004
  x <- sub("_L00[1-6]$", "", x)            # PS1-cast18-70m_S207
  x
}

#you will change this based on your sample depths 
get_depth_group <- function(sample_name) {
  depth <- as.numeric(str_extract(sample_name, "(?<=-)(\\d+)(?=m)"))
  if (is.na(depth)) return(NA_real_)
  if (depth >= 0   && depth <= 60)  return(50)
  if (depth >= 61  && depth <= 110) return(80)
  if (depth >= 111 && depth <= 200) return(135)
  if (depth >= 201 && depth <= 325) return(250)
  if (depth >= 326 && depth <= 999) return(373)
  if (depth >= 1000) return(2000)
  NA_real_
}


# Salmon IS conversion equations - this is where your equations go
equation_list <- list(
  `50`   = function(x) 3.833e+05 * x,
  `80`   = function(x) 9.558e+04 * x,
  `135`  = function(x) 1.403e+05 * x,
  `250`  = function(x) 1.298e+05 * x,
  `373`  = function(x) 1.176e+05 * x,
  `2000` = function(x) 2.587e+05 * x
)

make_top_n <- function(dt_in, n, file_out) {
  out <- dt_in[order(-Total_Transcripts_per_L)][1:min(n, .N)]
  fwrite(out, file_out, sep = "\t", quote = FALSE, na = "")
  invisible(out)
}

reorder_gene_table <- function(dt_in, tax_cols, sample_cols) {
  keep_order <- c("Gene", tax_cols, "Length", sample_cols)
  keep_order <- keep_order[keep_order %in% names(dt_in)]
  setcolorder(dt_in, keep_order)
  dt_in
}

reorder_gene_summary <- function(dt_in, tax_cols) {
  keep_order <- c("Gene", tax_cols, "Length", "Total_Transcripts_per_L")
  keep_order <- keep_order[keep_order %in% names(dt_in)]
  setcolorder(dt_in, keep_order)
  dt_in
}


# ---------------- Read counts CSV ----------------
dt <- fread(counts_file, sep = ",", showProgress = TRUE, data.table = TRUE)

if ("Gene" %in% names(dt)) setnames(dt, "Gene", "gene")
if (!("gene" %in% names(dt))) setnames(dt, names(dt)[1], "gene")
if (!("Length" %in% names(dt))) stop("Input file must contain a Length column.")

dt[, Length := as.numeric(Length)]

# Only real sample columns
sample_cols <- grep("^PS", names(dt), value = TRUE)
if (length(sample_cols) == 0) stop("No sample columns detected.")

# Force sample columns numeric
dt[, (sample_cols) := lapply(.SD, as.numeric), .SDcols = sample_cols]

message("Detected ", length(sample_cols), " sample columns.")

# ---------------- Read and collapse water metadata ----------------
water <- fread(water_file, data.table = TRUE)
if (!("Sample" %in% names(water))) stop("volfiltETSP.txt must contain a 'Sample' column.")

water[, Sample := normalize_water_sample(Sample)]

if ("water_filtered" %in% names(water)) {
  setnames(water, "water_filtered", "Water_L")
} else {
  num_candidates <- setdiff(names(water)[sapply(water, is.numeric)], "Sample")
  if (length(num_candidates) == 0) stop("No numeric water volume column found in water file.")
  setnames(water, num_candidates[1], "Water_L")
}

water[, Water_L := as.numeric(Water_L)]


# Keep only one row per sample
water <- water[, .(Water_L = first(Water_L)), by = Sample]

get_water <- function(sample_name) {
  sample_name <- normalize_count_sample(sample_name)
  w <- water[Sample == sample_name, Water_L]
  if (length(w) == 0) return(NA_real_)
  as.numeric(w[1])
}

# ---------------- Read taxonomy ----------------
tax <- fread(tax_file, data.table = TRUE)
if (!("qseqid" %in% names(tax))) stop("Taxonomy file must contain a qseqid column.")

tax[, qseqid := as.character(qseqid)]
tax <- tax[!duplicated(qseqid)]

tax_cols <- setdiff(names(tax), "qseqid")

# ---------------- Output objects ----------------
gene_out <- data.table(Gene = dt$gene, Length = dt$Length)

sample_summary <- data.table(
  Sample = character(),
  Depth_Group = numeric(),
  Water_L = numeric(),
  Sum_Transcripts_per_L = numeric()
)

gene_total <- data.table(
  Gene = dt$gene,
  Length = dt$Length,
  Total_Transcripts_per_L = 0
)



# Optional quick sanity check
matched_n <- sum(normalize_count_sample(sample_cols) %in% water$Sample)
message("Matched samples in water file: ", matched_n, " of ", length(sample_cols))

# ---------------- Loop over samples ----------------
for (s in sample_cols) {
  message("Processing sample: ", s)
  
  sample_base <- normalize_count_sample(s)
  water_L <- get_water(sample_base)
  depth_group <- get_depth_group(sample_base)
  
  if (is.na(water_L) || water_L == 0) {
    warning("Skipping sample with missing/zero water volume: ", sample_base)
    gene_out[, (sample_base) := NA_real_]
    sample_summary <- rbind(
      sample_summary,
      data.table(
        Sample = sample_base,
        Depth_Group = depth_group,
        Water_L = water_L,
        Sum_Transcripts_per_L = NA_real_
      )
    )
    next
  }
  
  eq <- equation_list[[as.character(depth_group)]]
  if (is.null(eq)) {
    warning("No equation found for depth group in sample: ", sample_base)
    gene_out[, (sample_base) := NA_real_]
    sample_summary <- rbind(
      sample_summary,
      data.table(
        Sample = sample_base,
        Depth_Group = depth_group,
        Water_L = water_L,
        Sum_Transcripts_per_L = NA_real_
      )
    )
    next
  }
  
  counts_vec <- as.numeric(dt[[s]])
  
  # Coverage = (Count * 150) / Length
  coverage <- rep(NA_real_, length(counts_vec))
  ok_len <- !is.na(dt$Length) & dt$Length > 0
  coverage[ok_len] <- (counts_vec[ok_len] * 150) / dt$Length[ok_len]
  
  # Molecules
  molecules <- rep(NA_real_, length(coverage))
  ok_cov <- !is.na(coverage)
  molecules[ok_cov] <- eq(coverage[ok_cov])
  
  # Transcripts per L
  t_per_L <- molecules / water_L
  
  # Store per-gene values
  gene_out[, (sample_base) := t_per_L]
  
  # Sum across genes for this sample
  sample_summary <- rbind(
    sample_summary,
    data.table(
      Sample = sample_base,
      Depth_Group = depth_group,
      Water_L = water_L,
      Sum_Transcripts_per_L = sum(t_per_L, na.rm = TRUE)
    )
  )
  
  # Accumulate total abundance per gene
  gene_total[, Total_Transcripts_per_L := Total_Transcripts_per_L + fifelse(is.na(t_per_L), 0, t_per_L)]
  
  rm(counts_vec, coverage, molecules, t_per_L)
  gc()
}

# ---------------- Merge taxonomy after conversion ----------------
gene_annot <- merge(
  gene_out,
  tax,
  by.x = "Gene",
  by.y = "qseqid",
  all.x = TRUE,
  sort = FALSE
)

gene_total_annot <- merge(
  gene_total,
  tax,
  by.x = "Gene",
  by.y = "qseqid",
  all.x = TRUE,
  sort = FALSE
)

# Reorder columns so taxonomy sits next to the gene name
gene_annot <- reorder_gene_table(gene_annot, tax_cols, sample_cols)
gene_total_annot <- reorder_gene_summary(gene_total_annot, tax_cols)

# ---------------- Write full outputs ----------------
fwrite(gene_annot, out_gene_file, sep = "\t", quote = FALSE, na = "")
fwrite(sample_summary[order(-Sum_Transcripts_per_L)], out_sample_file, sep = "\t", quote = FALSE, na = "NA")

#This is optional if you want a fungi only table too
# ---------------- Fungi subset ----------------
fungi_flag <- gene_annot[, apply(.SD, 1, function(x) {
  any(grepl("Fungi", as.character(x), ignore.case = TRUE), na.rm = TRUE)
}), .SDcols = tax_cols]

gene_annot_fungi <- gene_annot[fungi_flag]
gene_total_fungi <- gene_total_annot[fungi_flag]

fwrite(gene_annot_fungi, out_fungi_gene_file, sep = "\t", quote = FALSE, na = "")
