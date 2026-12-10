#!/usr/bin/env Rscript

# ============================================================
# Build ROCker + HMMER consensus calls and validate them with
# eggNOG and InterPro annotations.
#
# Run from inside: gene_consensus_final/
# ============================================================

suppressPackageStartupMessages(library(data.table))

# -----------------------------
# Paths and settings
# -----------------------------

TMP_DIR <- "tmp"
OUT_DIR <- "per_gene"
ANNOTATION_DIR <- file.path(OUT_DIR, "annotation_comparisons")
VALIDATED_DIR <- file.path(OUT_DIR, "confirmed_by_annotation")

EGGNOG_FILE <- "../all_annotation/eggnog.clean.tsv"
INTERPRO_FILE <- "../all_annotation/interpro.sorted.tsv"

GENES <- c(
  "amoa", "blaa", "blac", "dsra", "dsrb", "hao", "ksalpha",
  "mbl", "mbl_s1_s2", "mbl_s3", "narg", "narg_nxra",
  "nifh", "nirk", "nirs", "norb", "nosz", "nrfa", "oxa",
  "oxyt", "p450nor", "rpob", "soxb", "tem", "tetm", "urec"
)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(ANNOTATION_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(VALIDATED_DIR, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# Annotation-validation rules
# -----------------------------
# These terms are searched in the actual annotation fields, not
# the target-gene label added during this workflow.

annotation_rules <- list(
  amoa = c("ammonia monooxygenase.*subunit a", "\\bamoa\\b"),
  dsra = c("dissimilatory sulfite reductase.*alpha", "\\bdsra\\b"),
  dsrb = c("dissimilatory sulfite reductase.*beta", "\\bdsrb\\b"),
  hao = c(
    "hydroxylamine dehydrogenase",
    "hydroxylamine oxidoreductase",
    "\\bhao\\b"
  ),
  ksalpha = c(
    "ketosynthase",
    "beta-ketoacyl synthase",
    "3-oxoacyl.*synthase"
  ),
  mbl = c("metallo[- ]?beta[- ]?lactamase"),
  mbl_s1_s2 = c("metallo[- ]?beta[- ]?lactamase"),
  mbl_s3 = c("metallo[- ]?beta[- ]?lactamase"),
  narg = c("nitrate reductase.*subunit gamma", "\\bnarg\\b"),
  narg_nxra = c(
    "nitrate reductase",
    "nitrite oxidoreductase.*subunit a",
    "\\bnarg\\b",
    "\\bnxra\\b"
  ),
  nifh = c("nitrogenase.*iron protein", "\\bnifh\\b"),
  nirk = c("copper[- ]containing nitrite reductase", "\\bnirk\\b"),
  nirs = c("cytochrome cd1 nitrite reductase", "\\bnirs\\b"),
  norb = c("nitric oxide reductase.*subunit b", "\\bnorb\\b"),
  nosz = c("nitrous oxide reductase", "\\bnosz\\b"),
  nrfa = c(
    "nitrite reductase.*formate",
    "cytochrome c nitrite reductase",
    "\\bnrfa\\b"
  ),
  oxa = c("oxacillinase", "\\boxa[-_ ]?[0-9]"),
  oxyt = c(
    "oxytetracycline resistance",
    "tetracycline resistance.*oxyt",
    "\\boxyt\\b"
  ),
  p450nor = c(
    "cytochrome p450 nitric oxide reductase",
    "p450nor"
  ),
  rpob = c(
    "dna[- ]directed rna polymerase.*subunit beta",
    "rna polymerase.*subunit b",
    "\\brpob\\b"
  ),
  soxb = c("thiosulfate oxidation protein soxb", "\\bsoxb\\b"),
  tem = c("tem[-_ ]?[0-9]", "tem beta[- ]?lactamase"),
  tetm = c(
    "tetracycline resistance protein tetm",
    "ribosomal protection protein tetm",
    "\\btetm\\b"
  ),
  urec = c("urease.*subunit alpha", "\\burec\\b"),
  blaa = c("beta[- ]?lactamase.*blaa", "\\bblaa\\b"),
  blac = c("beta[- ]?lactamase.*blac", "\\bblac\\b")
)

# -----------------------------
# Functions
# -----------------------------

read_protein_ids <- function(file_path) {

  if (!file.exists(file_path) || file.info(file_path)$size == 0) {
    return(character(0))
  }

  lines <- readLines(file_path, warn = FALSE)

  ids <- unlist(
    regmatches(
      lines,
      gregexpr("k[0-9]+_[0-9]+\\.p[0-9]+", lines, perl = TRUE)
    )
  )

  unique(ids[nzchar(ids)])
}

find_annotation_matches <- function(annotation_text, target_gene) {

  patterns <- annotation_rules[[target_gene]]

  if (is.null(patterns) || !nzchar(annotation_text)) {
    return(character(0))
  }

  patterns[
    vapply(
      patterns,
      function(pattern) {
        grepl(
          pattern,
          annotation_text,
          ignore.case = TRUE,
          perl = TRUE
        )
      },
      logical(1)
    )
  ]
}

run_awk_filter <- function(awk_program, id_file, input_file, output_file) {

  status <- system2(
    "awk",
    args = c(
      shQuote(awk_program),
      shQuote(id_file),
      shQuote(input_file)
    ),
    stdout = output_file
  )

  if (status != 0) {
    stop("awk filtering failed for: ", input_file)
  }

  if (!file.exists(output_file) || file.info(output_file)$size == 0) {
    warning("No retained records were found in: ", input_file)
  }
}

# -----------------------------
# Create ROCker + HMMER consensus
# -----------------------------

all_calls <- list()
summary_rows <- list()

for (gene in GENES) {

  rocker_ids <- read_protein_ids(
    file.path(TMP_DIR, paste0("rocker.", gene))
  )

  hmm_ids <- read_protein_ids(
    file.path(TMP_DIR, paste0("hmm.", gene))
  )

  both_ids <- intersect(rocker_ids, hmm_ids)
  rocker_only_ids <- setdiff(rocker_ids, hmm_ids)
  hmm_only_ids <- setdiff(hmm_ids, rocker_ids)

  gene_calls <- rbindlist(list(
    data.table(
      Gene = gene,
      protein_id = both_ids,
      strategy = "both"
    ),
    data.table(
      Gene = gene,
      protein_id = rocker_only_ids,
      strategy = "rocker_only"
    ),
    data.table(
      Gene = gene,
      protein_id = hmm_only_ids,
      strategy = "hmm_only"
    )
  ), fill = TRUE)

  if (nrow(gene_calls) > 0) {
    all_calls[[gene]] <- gene_calls
  }

  summary_rows[[gene]] <- data.table(
    Gene = gene,
    rocker_calls = length(rocker_ids),
    hmm_calls = length(hmm_ids),
    both = length(both_ids),
    rocker_only = length(rocker_only_ids),
    hmm_only = length(hmm_only_ids),
    retained_total = length(unique(c(rocker_ids, hmm_ids)))
  )
}

consensus_calls <- rbindlist(all_calls, fill = TRUE)
gene_summary <- rbindlist(summary_rows, fill = TRUE)

setorder(consensus_calls, Gene, protein_id)
setorder(gene_summary, Gene)

fwrite(consensus_calls, "consensus_gene_calls.tsv", sep = "\t")
fwrite(gene_summary, "gene_summary.tsv", sep = "\t")

# Per-gene union ID lists
for (gene in GENES) {

  ids <- unique(consensus_calls[Gene == gene, protein_id])

  fwrite(
    data.table(protein_id = ids),
    file.path(OUT_DIR, paste0(gene, ".ids")),
    sep = "\t",
    col.names = FALSE
  )
}

# No header, matching your original retained_id_to_gene.tsv
retained_id_to_gene <- consensus_calls[, .(protein_id, Gene)]

fwrite(
  retained_id_to_gene,
  file.path(ANNOTATION_DIR, "retained_id_to_gene.tsv"),
  sep = "\t",
  col.names = FALSE
)

# -----------------------------
# Filter massive annotation files FIRST
# -----------------------------

if (!file.exists(EGGNOG_FILE)) {
  stop("Cannot find eggNOG file: ", EGGNOG_FILE)
}

if (!file.exists(INTERPRO_FILE)) {
  stop("Cannot find InterPro file: ", INTERPRO_FILE)
}

unique_ids <- unique(retained_id_to_gene$protein_id)

ID_LIST_FILE <- file.path(TMP_DIR, "retained_unique_protein_ids.txt")
EGGNOG_SUBSET_FILE <- file.path(TMP_DIR, "eggnog_retained_subset.tsv")
INTERPRO_SUBSET_FILE <- file.path(TMP_DIR, "interpro_retained_subset.tsv")

fwrite(
  data.table(protein_id = unique_ids),
  ID_LIST_FILE,
  sep = "\t",
  col.names = FALSE
)

message("Filtering eggNOG to retained protein IDs...")

# eggNOG has no header; protein ID is assumed to be column 1.
run_awk_filter(
  awk_program = "NR==FNR {wanted[$1]=1; next} ($1 in wanted) {print}",
  id_file = ID_LIST_FILE,
  input_file = EGGNOG_FILE,
  output_file = EGGNOG_SUBSET_FILE
)

message("Filtering InterPro to retained protein IDs...")

# InterPro has a header; preserve it, then filter records by column 1.
run_awk_filter(
  awk_program = paste(
    "NR==FNR {wanted[$1]=1; next}",
    "FNR==1 {print; next}",
    "($1 in wanted) {print}"
  ),
  id_file = ID_LIST_FILE,
  input_file = INTERPRO_FILE,
  output_file = INTERPRO_SUBSET_FILE
)

# -----------------------------
# Read filtered eggNOG subset
# -----------------------------

message("Reading filtered eggNOG annotations...")

eggnog <- fread(
  EGGNOG_SUBSET_FILE,
  header = FALSE,
  sep = "\t",
  fill = TRUE,
  quote = ""
)

setnames(eggnog, 1, "protein_id")

retained_eggnog <- merge(
  retained_id_to_gene,
  eggnog,
  by = "protein_id",
  all = FALSE,
  allow.cartesian = TRUE
)

setcolorder(
  retained_eggnog,
  c(
    "Gene",
    "protein_id",
    setdiff(names(retained_eggnog), c("Gene", "protein_id"))
  )
)

fwrite(
  retained_eggnog,
  file.path(ANNOTATION_DIR, "retained_eggnog.tsv"),
  sep = "\t",
  col.names = FALSE
)

# -----------------------------
# Read filtered InterPro subset
# -----------------------------

message("Reading filtered InterPro annotations...")

interpro <- fread(
  INTERPRO_SUBSET_FILE,
  header = TRUE,
  sep = "\t",
  fill = TRUE,
  quote = ""
)

setnames(interpro, 1, "protein_id")

retained_interpro <- merge(
  retained_id_to_gene,
  interpro,
  by = "protein_id",
  all = FALSE,
  allow.cartesian = TRUE
)

setnames(retained_interpro, "Gene", "retained_gene")

setcolorder(
  retained_interpro,
  c(
    "retained_gene",
    "protein_id",
    setdiff(
      names(retained_interpro),
      c("retained_gene", "protein_id")
    )
  )
)

setnames(retained_interpro, "protein_id", "protein_accession")

fwrite(
  retained_interpro,
  file.path(ANNOTATION_DIR, "retained_interpro.tsv"),
  sep = "\t"
)

# -----------------------------
# Validate with eggNOG/InterPro
# -----------------------------
# Excludes Gene/protein ID columns so an existing label cannot
# falsely validate itself.

eggnog_text <- retained_eggnog[, .(
  protein_id,
  Gene,
  eggnog_annotation = do.call(
    paste,
    c(
      lapply(
        .SD,
        function(x) ifelse(is.na(x) | x == "-", "", as.character(x))
      ),
      sep = " | "
    )
  )
), .SDcols = setdiff(names(retained_eggnog), c("Gene", "protein_id"))]

interpro_text <- retained_interpro[, .(
  protein_id = protein_accession,
  Gene = retained_gene,
  interpro_annotation = do.call(
    paste,
    c(
      lapply(
        .SD,
        function(x) ifelse(is.na(x) | x == "-", "", as.character(x))
      ),
      sep = " | "
    )
  )
), .SDcols = setdiff(
  names(retained_interpro),
  c("retained_gene", "protein_accession")
)]

validation <- merge(
  retained_id_to_gene,
  eggnog_text,
  by = c("protein_id", "Gene"),
  all.x = TRUE
)

validation <- merge(
  validation,
  interpro_text,
  by = c("protein_id", "Gene"),
  all.x = TRUE
)

validation[is.na(eggnog_annotation), eggnog_annotation := ""]
validation[is.na(interpro_annotation), interpro_annotation := ""]

validation[, eggnog_matching_rule := vapply(
  seq_len(.N),
  function(i) {
    hits <- find_annotation_matches(eggnog_annotation[i], Gene[i])
    if (length(hits) == 0) "-" else paste(hits, collapse = ";")
  },
  character(1)
)]

validation[, interpro_matching_rule := vapply(
  seq_len(.N),
  function(i) {
    hits <- find_annotation_matches(interpro_annotation[i], Gene[i])
    if (length(hits) == 0) "-" else paste(hits, collapse = ";")
  },
  character(1)
)]

validation[, supporting_database := fifelse(
  eggnog_matching_rule != "-" & interpro_matching_rule != "-",
  "eggNOG;InterPro",
  fifelse(
    eggnog_matching_rule != "-",
    "eggNOG",
    fifelse(
      interpro_matching_rule != "-",
      "InterPro",
      "none"
    )
  )
)]

validation[, retained_after_annotation_check := fifelse(
  supporting_database == "none",
  "no",
  "yes"
)]

setcolorder(validation, c(
  "protein_id",
  "Gene",
  "retained_after_annotation_check",
  "supporting_database",
  "eggnog_matching_rule",
  "interpro_matching_rule",
  "eggnog_annotation",
  "interpro_annotation"
))

setnames(validation, "Gene", "target_gene")

fwrite(
  validation,
  file.path(ANNOTATION_DIR, "annotation_validation_all.tsv"),
  sep = "\t"
)

confirmed <- validation[
  retained_after_annotation_check == "yes"
]

fwrite(
  confirmed,
  file.path(ANNOTATION_DIR, "retained_confirmed_by_annotation.tsv"),
  sep = "\t"
)

# Final annotation-confirmed ID files by gene
for (gene in GENES) {

  ids <- unique(confirmed[target_gene == gene, protein_id])

  fwrite(
    data.table(protein_id = ids),
    file.path(VALIDATED_DIR, paste0(gene, ".ids")),
    sep = "\t",
    col.names = FALSE
  )
}

validation_summary <- validation[, .(
  consensus_calls = .N,
  annotation_confirmed = sum(retained_after_annotation_check == "yes"),
  not_confirmed = sum(retained_after_annotation_check == "no")
), by = target_gene]

setorder(validation_summary, target_gene)

fwrite(
  validation_summary,
  file.path(ANNOTATION_DIR, "annotation_validation_summary.tsv"),
  sep = "\t"
)

message("\nFinished.")
message("Consensus assignments: ", nrow(retained_id_to_gene))
message("Annotation-confirmed assignments: ", nrow(confirmed))
message("\nMain final files:")
message(file.path(ANNOTATION_DIR, "annotation_validation_summary.tsv"))
message(file.path(ANNOTATION_DIR, "retained_confirmed_by_annotation.tsv"))
message(VALIDATED_DIR)
