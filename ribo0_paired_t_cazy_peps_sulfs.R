# Paired, two-sided t-tests of taxonomic relative transcript percentages.
# Run: Rscript extracellular_enzyme_taxon_paired_ttests.R
# Tests: fungi vs other eukaryotes, fungi vs prokaryotes, and other eukaryotes
# vs prokaryotes, separately for ribo0 extracellular CAZymes, peptidases and
# sulfatases. Each is tested across all depths and within each oxygen group.
#
# Uses the PER-SAMPLE percentage CSVs from the relative-profile scripts.
# Denominators are unchanged: all extracellular transcripts in the respective
# enzyme pool/sample, including unclassified taxonomy. Values are percentages
# on a 0-100 scale; differences and confidence intervals are percentage points.
# Genes are never treated as statistical replicates.
#
# Default unit: one station/cast/depth collection, averaging R1/R2 records.
# Distinct casts at the same station/depth remain separate collections.
# This is an explicit replicate-handling assumption. Set ANALYSIS_UNIT to
# "sample" if each input sample is an independent biological observation.
# T-tests assume independent analysis units and approximately normal paired
# differences. They do not model station/depth correlation or compositional
# constraints. Interpret these as comparisons of relative shares.
#
# No t-test is reported for fewer than two complete pairs or undefined/constant
# differences. Missing observations are dropped as complete PAIRS only.
# BH and Holm adjustments are global across all planned comparisons in this run.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
})

BASE_DIR <- "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/all_annotation"
DATASETS <- c(
  CAZymes = file.path(BASE_DIR, "CAZymes", "ribo0_cazy_relative_percent_profiles",
    "ribo0_CAZymes_relative_percent_by_sample.csv"),
  Peptidases = file.path(BASE_DIR, "merops_relative_percent_profiles",
    "ribo0_MEROPS_relative_percent_by_sample.csv"),
  Sulfatases = file.path(BASE_DIR, "sulfatase_relative_percent_profiles",
    "ribo0_sulfatases_relative_percent_by_sample.csv")
)
OUTDIR <- file.path(BASE_DIR, "extracellular_enzyme_taxon_paired_ttests")
METADATA_FILE <- NULL # Set a full path here if sample_metadata.csv is elsewhere.
METADATA_CANDIDATES <- c(
  file.path(BASE_DIR, "sample_metadata.csv"),
  file.path(BASE_DIR, "../IS_conversion/sample_metadata.csv"),
  file.path(BASE_DIR, "../sample_metadata.csv"),
  file.path(getwd(), "sample_metadata.csv")
)
ANALYSIS_UNIT <- "collection" # "collection" or "sample"
CONFIDENCE_LEVEL <- .95
ALPHA <- .05
GROUPS <- c("Fungi", "Other eukaryotes", "Prokaryotes")
OXYGEN_GROUPS <- c("Surface", "Upper_Oxycline", "Interface", "Anoxic", "Lower_Oxycline", "Deep")
STATIONS <- c("PS1", "PS2", "PS3", "PS5")

canonical_sample_id <- function(x) {
  tolower(gsub("[^A-Za-z0-9]+", "", sub("_S[0-9]+$", "", as.character(x))))
}

normalize_oxygen <- function(x) {
  key <- tolower(gsub("[^A-Za-z0-9]", "", trimws(x)))
  allowed <- tolower(gsub("[^A-Za-z0-9]", "", OXYGEN_GROUPS))
  OXYGEN_GROUPS[match(key, allowed)]
}

read_oxygen_metadata <- function(path) {
  m <- read_csv(path, col_types = cols(.default = col_character()),
    name_repair = "minimal", progress = FALSE)
  required <- c("sample_name", "Category", "station", "depth")
  if (!all(required %in% names(m))) stop("Oxygen metadata requires: ", paste(required, collapse = ", "))
  m <- m %>% filter(str_detect(replace_na(sample_name, ""), "^PS")) %>% transmute(
    Key = canonical_sample_id(sample_name),
    Oxygen = normalize_oxygen(Category),
    Metadata_station = trimws(station),
    Metadata_depth = suppressWarnings(as.numeric(depth))
  ) %>% distinct()
  if (anyDuplicated(m$Key)) stop("Repeated/conflicting normalized sample IDs in oxygen metadata.")
  m
}

read_percentages <- function(path, enzyme, oxygen_metadata) {
  d <- read_csv(path, col_types = cols(.default = col_character()), progress = FALSE)
  required <- c("Sample", "Group", "Station", "Depth", "Percent")
  if (!all(required %in% names(d))) stop(enzyme, " input requires: ", paste(required, collapse = ", "))
  d <- d %>% filter(Group %in% GROUPS)
  if (!nrow(d) || !all(GROUPS %in% d$Group)) stop("Missing taxonomic groups in ", enzyme)
  if (anyNA(d$Sample) || any(!nzchar(trimws(d$Sample)))) stop("Missing sample IDs in ", enzyme)
  d$Sample <- trimws(d$Sample)
  d$Station <- trimws(d$Station)
  d$Depth <- suppressWarnings(as.numeric(d$Depth))
  raw_percent <- d$Percent
  d$Percent <- suppressWarnings(as.numeric(raw_percent))
  malformed <- !is.na(raw_percent) & nzchar(trimws(raw_percent)) & is.na(d$Percent)
  if (any(malformed) || any(!is.na(d$Percent) & (!is.finite(d$Percent) | d$Percent < 0 | d$Percent > 100 + 1e-6))) {
    stop("Invalid percentage values in ", enzyme)
  }
  if (any(!is.finite(d$Depth)) || any(!d$Station %in% STATIONS)) stop("Invalid station/depth in ", enzyme)
  if (anyDuplicated(d[c("Sample", "Group")])) stop("Duplicate sample/group percentage rows in ", enzyme)
  sample_info <- d %>% distinct(Sample, Station, Depth) %>% mutate(Key = canonical_sample_id(Sample))
  if (anyDuplicated(sample_info$Sample) || anyDuplicated(sample_info$Key)) {
    stop("Repeated/conflicting normalized sample records in ", enzyme)
  }
  per_sample <- d %>% count(Sample, name = "Number_of_groups")
  if (any(per_sample$Number_of_groups != length(GROUPS))) {
    stop("Every sample must have an explicit percentage row for all three groups in ", enzyme)
  }
  d <- d %>% mutate(Key = canonical_sample_id(Sample)) %>% left_join(oxygen_metadata, by = "Key")
  if (anyNA(d$Oxygen)) stop("No valid oxygen category for ", enzyme, " sample(s): ",
    paste(unique(d$Sample[is.na(d$Oxygen)]), collapse = ", "))
  mismatch <- is.na(d$Metadata_station) | is.na(d$Metadata_depth) |
    d$Station != d$Metadata_station | d$Depth != d$Metadata_depth
  if (any(mismatch)) stop("Station/depth mismatch against oxygen metadata for ", enzyme)
  d <- d %>% mutate(
    Enzyme = enzyme,
    Cast = str_extract(Sample, regex("cast[0-9]+", ignore_case = TRUE)),
    Collection = paste(Station, tolower(Cast), format(Depth, scientific = FALSE, trim = TRUE), sep = "::"),
    Unit = if (ANALYSIS_UNIT == "collection") Collection else Key
  )
  if (anyNA(d$Cast)) stop("Cannot parse cast from sample IDs in ", enzyme)
  unit_metadata <- d %>% distinct(Unit, Station, Cast, Depth, Oxygen) %>% count(Unit)
  if (any(unit_metadata$n > 1)) stop("An analysis unit spans conflicting station/depth/oxygen records in ", enzyme)
  d %>% select(Enzyme, Unit, Collection, Sample, Key, Station, Cast, Depth, Oxygen, Group, Percent)
}

paired_test <- function(d, enzyme, stratum, group_a, group_b, test_id) {
  pairs <- full_join(
    d %>% filter(Group == group_a) %>% select(Unit, Station, Cast, Depth, Oxygen, Value_a = Percent),
    d %>% filter(Group == group_b) %>% select(Unit, Value_b = Percent), by = "Unit") %>%
    mutate(Complete_pair = is.finite(Value_a) & is.finite(Value_b),
      Difference_percentage_points = if_else(Complete_pair, Value_a - Value_b, NA_real_),
      Test_ID = test_id, Enzyme = enzyme, Stratum = stratum,
      Group_a = group_a, Group_b = group_b)
  n_total <- nrow(pairs)
  complete <- pairs %>% filter(Complete_pair)
  a <- complete$Value_a
  b <- complete$Value_b
  diffs <- a - b
  n_pairs <- length(diffs)
  result <- tibble(
    Test_ID = test_id, Enzyme = enzyme, Stratum = stratum,
    Group_a = group_a, Group_b = group_b, Analysis_unit = ANALYSIS_UNIT,
    Units_in_stratum = n_total, Complete_pairs = n_pairs, Excluded_incomplete_pairs = n_total - n_pairs,
    Mean_a_percent = if (n_pairs) mean(a) else NA_real_,
    Mean_b_percent = if (n_pairs) mean(b) else NA_real_,
    Mean_difference_percentage_points = if (n_pairs) mean(diffs) else NA_real_,
    SD_difference_percentage_points = if (n_pairs > 1) sd(diffs) else NA_real_,
    CI_lower_percentage_points = NA_real_, CI_upper_percentage_points = NA_real_,
    T_statistic = NA_real_, Degrees_of_freedom = NA_real_, P_value = NA_real_,
    Status = "not_run", Detail = ""
  )
  if (n_pairs < 2) {
    result$Status <- "insufficient_pairs"
    result$Detail <- "At least two complete analysis-unit pairs are required."
  } else if (sd(diffs) == 0) {
    result$Status <- "constant_differences"
    result$Detail <- "The paired differences have zero variance; the t-test is undefined."
  } else {
    test <- tryCatch(stats::t.test(a, b, paired = TRUE, alternative = "two.sided",
      conf.level = CONFIDENCE_LEVEL), error = function(e) e)
    if (inherits(test, "error")) {
      result$Status <- "test_error"
      result$Detail <- conditionMessage(test)
    } else {
      result$CI_lower_percentage_points <- unname(test$conf.int[1])
      result$CI_upper_percentage_points <- unname(test$conf.int[2])
      result$T_statistic <- unname(test$statistic)
      result$Degrees_of_freedom <- unname(test$parameter)
      result$P_value <- test$p.value
      result$Status <- "ok"
    }
  }
  list(result = result, pairs = pairs)
}

# ============================== RUN ==============================
if (!ANALYSIS_UNIT %in% c("collection", "sample")) stop("ANALYSIS_UNIT must be collection or sample.")
if (CONFIDENCE_LEVEL <= 0 || CONFIDENCE_LEVEL >= 1) stop("Invalid confidence level.")
for (path in DATASETS) if (!file.exists(path)) stop("Missing per-sample percentage file: ", path,
  "\nRun the corresponding relative-percent profile script first.")
metadata_paths <- if (is.null(METADATA_FILE)) METADATA_CANDIDATES else METADATA_FILE
hit <- metadata_paths[file.exists(metadata_paths)]
if (!length(hit)) stop("sample_metadata.csv not found; set METADATA_FILE near the top.")
oxygen_metadata <- read_oxygen_metadata(hit[1])
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
write_csv(oxygen_metadata, file.path(OUTDIR, "oxygen_metadata_used.csv"))
raw <- bind_rows(lapply(names(DATASETS), function(enzyme) {
  read_percentages(DATASETS[[enzyme]], enzyme, oxygen_metadata)
}))
write_csv(raw, file.path(OUTDIR, "per_sample_percentages_with_oxygen.csv"))
units <- raw %>% group_by(Enzyme, Unit, Collection, Station, Cast, Depth, Oxygen, Group) %>% summarise(
  Number_of_input_samples = n(), Number_of_defined_samples = sum(is.finite(Percent)),
  Input_samples = paste(sort(unique(Sample)), collapse = ";"),
  Percent = if (all(is.na(Percent))) NA_real_ else mean(Percent, na.rm = TRUE), .groups = "drop")
write_csv(units, file.path(OUTDIR, "analysis_unit_percentages.csv"))
write_csv(units %>% filter(Number_of_input_samples > 1), file.path(OUTDIR, "averaged_replicate_records.csv"))
write_csv(units %>% group_by(Enzyme, Oxygen, Group) %>% summarise(
  Analysis_units = n(), Defined_units = sum(is.finite(Percent)),
  Mean_percent = if (all(is.na(Percent))) NA_real_ else mean(Percent, na.rm = TRUE),
  SD_percent = if (sum(is.finite(Percent)) > 1) sd(Percent, na.rm = TRUE) else NA_real_,
  .groups = "drop"), file.path(OUTDIR, "oxygen_group_descriptive_statistics.csv"))

comparisons <- combn(GROUPS, 2, simplify = FALSE)
results <- list()
pair_values <- list()
test_number <- 0L
for (enzyme in names(DATASETS)) {
  for (stratum in c("All_depths", OXYGEN_GROUPS)) {
    d <- units %>% filter(Enzyme == enzyme)
    if (stratum != "All_depths") d <- d %>% filter(Oxygen == stratum)
    for (comparison in comparisons) {
      test_number <- test_number + 1L
      test <- paired_test(d, enzyme, stratum, comparison[1], comparison[2], sprintf("T%03d", test_number))
      results[[test_number]] <- test$result
      pair_values[[test_number]] <- test$pairs
    }
  }
}
results <- bind_rows(results)
# n includes the entire planned family, including untestable combinations.
results$P_adjusted_BH <- stats::p.adjust(results$P_value, method = "BH", n = nrow(results))
results$P_adjusted_Holm <- stats::p.adjust(results$P_value, method = "holm", n = nrow(results))
results$Significant_BH <- ifelse(is.finite(results$P_adjusted_BH), results$P_adjusted_BH < ALPHA, NA)
results$Significant_Holm <- ifelse(is.finite(results$P_adjusted_Holm), results$P_adjusted_Holm < ALPHA, NA)
write_csv(results, file.path(OUTDIR, "paired_ttests_all_results.csv"))
write_csv(results %>% filter(Stratum == "All_depths"), file.path(OUTDIR, "paired_ttests_all_depths.csv"))
write_csv(results %>% filter(Stratum != "All_depths"), file.path(OUTDIR, "paired_ttests_by_oxygen_group.csv"))
write_csv(bind_rows(pair_values), file.path(OUTDIR, "values_used_for_each_pairwise_test.csv"))
for (enzyme in names(DATASETS)) write_csv(results %>% filter(Enzyme == enzyme),
  file.path(OUTDIR, paste0(tolower(enzyme), "_paired_ttests.csv")))
writeLines(c(
  paste("Analysis unit:", ANALYSIS_UNIT),
  "collection = mean per-sample % at the same station, cast and depth; distinct casts remain separate.",
  "sample = one pair per normalized input sample ID.",
  "Tests compare taxonomic groups within the same enzyme pool, not enzymes against each other.",
  "Each unit supplies a paired value for each taxonomic-group comparison.",
  "Mean differences and confidence limits are Group_a minus Group_b in percentage points.",
  "All_depths combines all oxygen groups and depths; each other stratum restricts to its oxygen category.",
  paste("Planned tests in the global BH/Holm adjustment family:", nrow(results)),
  paste("Confidence level:", CONFIDENCE_LEVEL), paste("Significance threshold:", ALPHA),
  paste("Metadata:", normalizePath(hit[1])),
  "T-tests assume independent units and approximately normal paired differences.",
  "These tests do not model correlation among stations/depths or compositional constraints."
), file.path(OUTDIR, "analysis_settings.txt"))
print(results %>% select(Enzyme, Stratum, Group_a, Group_b, Complete_pairs,
  Mean_difference_percentage_points, P_value, P_adjusted_BH, Status), n = nrow(results))
message("Finished. Results and paired values: ", normalizePath(OUTDIR))

