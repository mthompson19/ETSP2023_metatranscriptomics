# ============================================================
# Fungal ribosomal-protein (RP) groups from eggNOG + InterPro
# with polyA transcript abundance summed across all samples
#
# Inputs:
#   interproscan.pivoted.tsv
#   eggnog_all.annotations
#   ../gene_counts_length_polyA_IS_by_gene_tax.tsv
#
# Outputs:
#   polyA_fungal_RP_groups_all_and_by_phylum.tsv
#   polyA_fungal_RP_summary.tsv
#   polyA_fungal_RP_gene_assignments.tsv
#
# RP_group is the biological ribosomal-protein family, such as:
#   S3, L7A, L44E, uL3, eS30, MRPS12, or MRPL10
# ============================================================

library(data.table)
library(stringr)

# ----------------------------
# 1. File settings
# ----------------------------

# Run from the directory containing the eggNOG and InterPro files.
INTERPRO_FILE <- "interproscan.pivoted.tsv"
EGGNOG_FILE <- "eggnog_all.annotations"
COUNT_FILE <- "../gene_counts_length_polyA_IS_by_gene_tax.tsv"

GROUP_OUTPUT <- "polyA_fungal_RP_groups_all_and_by_phylum.tsv"
SUMMARY_OUTPUT <- "polyA_fungal_RP_summary.tsv"
GENE_OUTPUT <- "polyA_fungal_RP_gene_assignments.tsv"

required_files <- c(INTERPRO_FILE, EGGNOG_FILE, COUNT_FILE)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop("Missing input file(s): ", paste(missing_files, collapse = ", "))
}

# ----------------------------
# 2. General helpers
# ----------------------------

normalize_name <- function(x) {
  str_replace_all(str_to_lower(x), "[^a-z0-9]", "")
}

find_gene_column <- function(data, source_name) {
  normalized <- normalize_name(names(data))
  candidates <- c(
    "gene", "geneid", "query", "qseqid", "protein",
    "proteinid", "proteinaccession", "sequenceid"
  )
  matches <- names(data)[normalized %in% candidates]

  if (length(matches) == 0) {
    warning(
      "No standard gene-ID header was recognized in ", source_name,
      ". Using the first column: ", names(data)[1]
    )
    return(names(data)[1])
  }

  if (length(matches) > 1) {
    stop(
      "More than one possible gene-ID column was found in ", source_name,
      ": ", paste(matches, collapse = ", ")
    )
  }

  matches[1]
}

read_eggnog <- function(filename) {
  first_lines <- readLines(filename, n = 250, warn = FALSE)
  has_query_header <- any(grepl("^#query\\t", first_lines))

  if (has_query_header) {
    fread(
      filename,
      sep = "\t",
      header = TRUE,
      skip = "#query",
      fill = TRUE,
      quote = "",
      na.strings = c("", "-", "NA"),
      showProgress = TRUE
    )
  } else {
    fread(
      filename,
      sep = "\t",
      header = TRUE,
      fill = TRUE,
      quote = "",
      na.strings = c("", "-", "NA"),
      showProgress = TRUE
    )
  }
}

choose_annotation_columns <- function(data, gene_column) {
  normalized <- normalize_name(names(data))

  useful_pattern <- paste(
    c(
      "description", "preferredname", "annotation", "interpro",
      "pfam", "signature", "proteinname", "eggnog", "ortholog"
    ),
    collapse = "|"
  )

  selected <- names(data)[grepl(useful_pattern, normalized)]
  selected <- setdiff(selected, c(gene_column, "Gene"))

  # If the pivoted table uses unexpected headers, retain all annotation
  # columns rather than silently losing potentially useful descriptions.
  if (length(selected) == 0) {
    selected <- setdiff(names(data), c(gene_column, "Gene"))
  }

  selected
}

make_annotation_text <- function(data, columns) {
  if (length(columns) == 0 || nrow(data) == 0) {
    return(rep("", nrow(data)))
  }

  pieces <- lapply(data[, ..columns], function(x) {
    value <- as.character(x)
    value[is.na(value) | value == "-"] <- ""
    value
  })

  str_squish(do.call(paste, c(pieces, sep = " ; ")))
}

collapse_annotations_for_fungi <- function(
    data,
    gene_column,
    fungal_gene_ids,
    output_column) {

  data[, Gene := str_squish(as.character(get(gene_column)))]
  data <- data[
    !is.na(Gene) &
      Gene != "" &
      !str_starts(Gene, "##") &
      Gene %chin% fungal_gene_ids
  ]

  annotation_columns <- choose_annotation_columns(data, gene_column)
  data[, annotation_text := make_annotation_text(.SD, annotation_columns)]

  result <- data[
    , .(
      collapsed_annotation = paste(
        sort(unique(annotation_text[nzchar(annotation_text)])),
        collapse = " ; "
      )
    ),
    by = Gene
  ]

  setnames(result, "collapsed_annotation", output_column)
  result
}

# ----------------------------
# 3. Extract a biological RP family from annotation text
# ----------------------------

canonicalize_group <- function(group) {
  group <- str_to_upper(group)
  group <- str_replace_all(group, "[-_ ]", "")

  # Convert preferred-name symbols RPL7A/RPS3 to L7A/S3.
  group <- str_replace(group, "^RPL", "L")
  group <- str_replace(group, "^RPS", "S")

  # Preserve the modern u/e prefix but render it lower case.
  modern <- str_detect(group, "^[UE][LS][0-9]")
  group[modern] <- paste0(
    str_to_lower(str_sub(group[modern], 1, 1)),
    str_sub(group[modern], 2)
  )

  group
}

extract_rp_group <- function(annotation_text) {
  # Convert missing annotations to blank strings without requiring tidyr.
  text <- as.character(annotation_text)
  text[is.na(text)] <- ""
  text <- str_to_upper(text)
  result <- rep(NA_character_, length(text))

  fill_unassigned <- function(pattern, formatter) {
    matches <- str_match(text, regex(pattern, ignore_case = TRUE))
    hit <- is.na(result) & !is.na(matches[, 1])

    if (any(hit)) {
      result[hit] <<- formatter(matches[hit, , drop = FALSE])
    }
  }

  # Explicit mitochondrial preferred-name symbols: MRPL10, MRPS12, etc.
  fill_unassigned(
    "\\bMRP([LS])[-_ ]?([0-9]+[A-Z]{0,3})\\b",
    function(m) paste0("MRP", str_to_upper(m[, 2]), str_to_upper(m[, 3]))
  )

  # Mitochondrial ribosomal-protein descriptions.
  fill_unassigned(
    paste0(
      "MITOCHONDRIAL.{0,80}RIBOSOMAL(?:_|[ -])+PROTEIN(?:_|[ -])+",
      "([LS][0-9]+[A-Z]{0,3})\\b"
    ),
    function(m) paste0("MRP", str_to_upper(m[, 2]))
  )

  # Common alternative wording: "39S ribosomal protein L10, mitochondrial"
  # or "ribosomal protein S12, mitochondrial".
  fill_unassigned(
    paste0(
      "RIBOSOMAL(?:_|[ -])+PROTEIN(?:_|[ -])+",
      "([LS][0-9]+[A-Z]{0,3})\\b.{0,80}MITOCHONDRIAL"
    ),
    function(m) paste0("MRP", str_to_upper(m[, 2]))
  )

  # Mitochondrial subunit notation can be supplied without the word
  # mitochondrial, for example 28S/39S/54S/55S ribosomal protein.
  fill_unassigned(
    paste0(
      "(?:28S|39S|54S|55S).{0,30}RIBOSOMAL(?:_|[ -])+",
      "PROTEIN(?:_|[ -])+([LS][0-9]+[A-Z]{0,3})\\b"
    ),
    function(m) paste0("MRP", str_to_upper(m[, 2]))
  )

  # Compound bacterial/organellar groups such as L7/L12.
  fill_unassigned(
    paste0(
      "RIBOSOMAL(?:_|[ -])+PROTEIN(?:_|[ -])+",
      "([LS][0-9]+[A-Z]{0,3}/[LS]?[0-9]+[A-Z]{0,3})\\b"
    ),
    function(m) canonicalize_group(m[, 2])
  )

  # Standard descriptions: 40S ribosomal protein S3, 60S protein L7A,
  # archaeal L44E, modern uL3/eS30, and acidic P0/P1/P2 proteins.
  fill_unassigned(
    paste0(
      "RIBOSOMAL(?:_|[ -])+PROTEIN(?:_|[ -])+",
      "((?:[UE]?[LS][0-9]+[A-Z]{0,3})|(?:[LS]A)|(?:P[0-9]+))\\b"
    ),
    function(m) canonicalize_group(m[, 2])
  )

  # InterPro/Pfam-style labels such as Ribosomal_L16.
  fill_unassigned(
    "RIBOSOMAL(?:_|[ -])+([LS][0-9]+[A-Z]{0,3})\\b",
    function(m) canonicalize_group(m[, 2])
  )

  # Preferred-name symbols such as RPL7A and RPS3.
  fill_unassigned(
    "\\b(RP[LS][0-9]+[A-Z]{0,3})\\b",
    function(m) canonicalize_group(m[, 2])
  )

  # Modern nomenclature when supplied alone: uL3, eL42, uS8, eS10.
  fill_unassigned(
    "\\b([UE][LS][0-9]+[A-Z]{0,3})\\b",
    function(m) canonicalize_group(m[, 2])
  )

  result
}

# ----------------------------
# 4. Read polyA abundance and retain fungal genes
# ----------------------------

counts <- fread(
  COUNT_FILE,
  sep = "\t",
  header = TRUE,
  fill = TRUE,
  quote = "",
  na.strings = c("", "NA"),
  showProgress = TRUE
)

count_gene_column <- find_gene_column(counts, COUNT_FILE)

sample_columns <- grep(
  "^PS[1235][-._]cast",
  names(counts),
  value = TRUE
)

if (length(sample_columns) == 0) {
  stop("No PS1, PS2, PS3, or PS5 sample columns were found in ", COUNT_FILE)
}

taxonomy_candidates <- c(
  "assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
  "LCA_phylum", "LCA_class", "LCA_order", "LCA_family",
  "LCA_genus", "LCA_species"
)
taxonomy_columns <- intersect(taxonomy_candidates, names(counts))

if (length(taxonomy_columns) == 0) {
  stop("No expected taxonomy columns were found in ", COUNT_FILE)
}

if (!"LCA_phylum" %in% names(counts)) {
  stop(COUNT_FILE, " must contain LCA_phylum for the phylum summaries.")
}

fungal_pattern <- "(^|[^A-Za-z])Fungi([^A-Za-z]|$)"

is_fungal <- Reduce(
  `|`,
  lapply(taxonomy_columns, function(column_name) {
    grepl(
      fungal_pattern,
      fifelse(
        is.na(counts[[column_name]]),
        "",
        as.character(counts[[column_name]])
      ),
      ignore.case = TRUE,
      perl = TRUE
    )
  })
)

fungal_counts <- copy(counts[is_fungal])

if (nrow(fungal_counts) == 0) {
  stop("No fungal genes were identified in ", COUNT_FILE)
}

fungal_counts[, Gene := str_squish(as.character(get(count_gene_column)))]
fungal_counts[, Phylum := str_squish(as.character(LCA_phylum))]
fungal_counts[
  is.na(Phylum) | Phylum == "",
  Phylum := "Unclassified_fungi"
]

fungal_counts[, (sample_columns) := lapply(
  .SD,
  function(x) {
    value <- suppressWarnings(as.numeric(as.character(x)))
    value[is.na(value)] <- 0
    value
  }
), .SDcols = sample_columns]

if (any(vapply(
  fungal_counts[, ..sample_columns],
  function(x) any(!is.finite(x)),
  logical(1)
))) {
  stop("Non-finite abundance values were found in the sample columns.")
}

if (any(vapply(
  fungal_counts[, ..sample_columns],
  function(x) any(x < 0),
  logical(1)
))) {
  stop("Negative abundance values were found in the sample columns.")
}

fungal_counts[
  , Total_abundance_across_samples := rowSums(.SD, na.rm = TRUE),
  .SDcols = sample_columns
]

fungal_abundance <- fungal_counts[
  !is.na(Gene) & Gene != "",
  .(
    Phylum = first(Phylum),
    Total_abundance_across_samples = sum(
      Total_abundance_across_samples,
      na.rm = TRUE
    )
  ),
  by = Gene
]

fungal_gene_ids <- fungal_abundance$Gene

# ----------------------------
# 5. Read and collapse annotations for fungal genes only
# ----------------------------

eggnog <- read_eggnog(EGGNOG_FILE)
eggnog_gene_column <- find_gene_column(eggnog, EGGNOG_FILE)

eggnog_fungal <- collapse_annotations_for_fungi(
  eggnog,
  eggnog_gene_column,
  fungal_gene_ids,
  "eggNOG_annotation"
)

rm(eggnog)
invisible(gc())

interpro <- fread(
  INTERPRO_FILE,
  sep = "\t",
  header = TRUE,
  fill = TRUE,
  quote = "",
  na.strings = c("", "-", "NA"),
  showProgress = TRUE
)

interpro_gene_column <- find_gene_column(interpro, INTERPRO_FILE)

interpro_fungal <- collapse_annotations_for_fungi(
  interpro,
  interpro_gene_column,
  fungal_gene_ids,
  "InterPro_annotation"
)

rm(interpro)
invisible(gc())

# ----------------------------
# 6. Assign one RP group per fungal gene
# ----------------------------

rp_genes <- merge(
  fungal_abundance,
  eggnog_fungal,
  by = "Gene",
  all.x = TRUE
)

rp_genes <- merge(
  rp_genes,
  interpro_fungal,
  by = "Gene",
  all.x = TRUE
)

rp_genes[
  is.na(eggNOG_annotation),
  eggNOG_annotation := ""
]
rp_genes[
  is.na(InterPro_annotation),
  InterPro_annotation := ""
]

rp_genes[, eggNOG_RP_group := extract_rp_group(eggNOG_annotation)]
rp_genes[, InterPro_RP_group := extract_rp_group(InterPro_annotation)]

# Prefer the eggNOG assignment when both sources identify a group. Conflicts
# remain visible in the gene-level audit table and trigger a warning below.
rp_genes[, RP_group := fifelse(
  !is.na(eggNOG_RP_group),
  eggNOG_RP_group,
  InterPro_RP_group
)]

rp_genes[, Annotation_source := fcase(
  !is.na(eggNOG_RP_group) &
    !is.na(InterPro_RP_group) &
    eggNOG_RP_group == InterPro_RP_group,
  "eggNOG + InterPro",
  !is.na(eggNOG_RP_group) & !is.na(InterPro_RP_group),
  "eggNOG + InterPro conflict; eggNOG retained",
  !is.na(eggNOG_RP_group),
  "eggNOG",
  !is.na(InterPro_RP_group),
  "InterPro",
  default = NA_character_
)]

conflicting_assignments <- rp_genes[
  !is.na(eggNOG_RP_group) &
    !is.na(InterPro_RP_group) &
    eggNOG_RP_group != InterPro_RP_group
]

if (nrow(conflicting_assignments) > 0) {
  warning(
    nrow(conflicting_assignments),
    " fungal genes received different RP groups from eggNOG and InterPro. ",
    "The eggNOG group was retained; inspect ", GENE_OUTPUT, "."
  )
}

rp_genes <- rp_genes[!is.na(RP_group) & RP_group != ""]

if (nrow(rp_genes) == 0) {
  stop(
    "No fungal ribosomal-protein families could be extracted from the ",
    "eggNOG or InterPro annotations. Inspect the annotation wording and ",
    "adjust extract_rp_group() if necessary."
  )
}

# ----------------------------
# 7. Count RP groups and sum abundance
# ----------------------------

all_fungi_groups <- rp_genes[
  , .(
    Unique_gene_count = uniqueN(Gene),
    Total_abundance_across_samples = sum(
      Total_abundance_across_samples,
      na.rm = TRUE
    )
  ),
  by = RP_group
][order(-Total_abundance_across_samples, RP_group)]

all_fungi_groups[, `:=`(
  Scope = "All fungi",
  Phylum = "All fungi"
)]

phylum_groups <- rp_genes[
  , .(
    Unique_gene_count = uniqueN(Gene),
    Total_abundance_across_samples = sum(
      Total_abundance_across_samples,
      na.rm = TRUE
    )
  ),
  by = .(Phylum, RP_group)
][order(Phylum, -Total_abundance_across_samples, RP_group)]

phylum_groups[, Scope := "Per phylum"]

group_output <- rbindlist(
  list(
    all_fungi_groups[
      , .(
        Scope,
        Phylum,
        RP_group,
        Unique_gene_count,
        Total_abundance_across_samples
      )
    ],
    phylum_groups[
      , .(
        Scope,
        Phylum,
        RP_group,
        Unique_gene_count,
        Total_abundance_across_samples
      )
    ]
  ),
  use.names = TRUE
)

summary_all <- rp_genes[
  , .(
    Unique_RP_group_count = uniqueN(RP_group),
    Unique_RP_gene_count = uniqueN(Gene),
    Total_RP_abundance_across_samples = sum(
      Total_abundance_across_samples,
      na.rm = TRUE
    )
  )
]
summary_all[, `:=`(Scope = "All fungi", Phylum = "All fungi")]

summary_phylum <- rp_genes[
  , .(
    Unique_RP_group_count = uniqueN(RP_group),
    Unique_RP_gene_count = uniqueN(Gene),
    Total_RP_abundance_across_samples = sum(
      Total_abundance_across_samples,
      na.rm = TRUE
    )
  ),
  by = Phylum
][order(Phylum)]
summary_phylum[, Scope := "Per phylum"]

summary_output <- rbindlist(
  list(
    summary_all[
      , .(
        Scope,
        Phylum,
        Unique_RP_group_count,
        Unique_RP_gene_count,
        Total_RP_abundance_across_samples
      )
    ],
    summary_phylum[
      , .(
        Scope,
        Phylum,
        Unique_RP_group_count,
        Unique_RP_gene_count,
        Total_RP_abundance_across_samples
      )
    ]
  ),
  use.names = TRUE
)

gene_output <- rp_genes[
  order(Phylum, RP_group, -Total_abundance_across_samples),
  .(
    GeneID = Gene,
    Phylum,
    RP_group,
    Total_abundance_across_samples,
    Annotation_source,
    eggNOG_RP_group,
    InterPro_RP_group,
    eggNOG_annotation,
    InterPro_annotation
  )
]

# ----------------------------
# 8. Write output files
# ----------------------------

fwrite(group_output, GROUP_OUTPUT, sep = "\t", quote = FALSE, na = "")
fwrite(summary_output, SUMMARY_OUTPUT, sep = "\t", quote = FALSE, na = "")
fwrite(gene_output, GENE_OUTPUT, sep = "\t", quote = FALSE, na = "")

message("Fungal genes in abundance table: ", nrow(fungal_abundance))
message("Fungal RP genes identified: ", uniqueN(rp_genes$Gene))
message("Unique fungal RP groups: ", uniqueN(rp_genes$RP_group))
message("Saved: ", normalizePath(GROUP_OUTPUT))
message("Saved: ", normalizePath(SUMMARY_OUTPUT))
message("Saved: ", normalizePath(GENE_OUTPUT))


