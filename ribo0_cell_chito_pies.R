# Kingdom and CAZyme-family composition of extracellular genes annotated with cellulose
# and/or chitosan. Each selected gene contributes its abundance once, even
# when both substrates are listed. Percentages pool abundance across samples.
# Run: Rscript ribo0_cazy_cellulose_chitosan_pie.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(scales)
})

RESULTS_DIR <- paste0(
  "/work/mat19/ETSP23/ribo0_RNA/all_ribo0/all_annotation/CAZymes/",
  "ribo0_cazy_abundance_kingdom_profiles"
)
INFILE <- file.path(RESULTS_DIR, "ribo0_extracellular_CAZymes_annotations_abundances_taxonomy.tsv")
COLOR_FILE <- file.path(RESULTS_DIR, "ribo0_extracellular_CAZymes_kingdom_colors.csv")
OUTDIR <- file.path(RESULTS_DIR, "cellulose_chitosan")
DPI <- 400
BASE_SIZE <- 16

fill_cols <- c(
  "Other" = "grey55", "GH7" = "paleturquoise3", "GH5" = "yellowgreen",
  "GH27" = "deeppink4", "GH18" = "darkorange3", "CE13" = "darkseagreen2",
  "GH16" = "thistle3", "GH31" = "slateblue3", "CE2" = "tan3",
  "GH43" = "mediumpurple3", "GH54" = "palevioletred3", "GH2" = "darkorchid3",
  "CBM47" = "skyblue3", "GH78" = "saddlebrown", "GH128" = "orchid",
  "GH1" = "steelblue3", "GH33" = "firebrick3", "GH79" = "lightsteelblue1",
  "CE20" = "khaki2", "GH6" = "darkcyan", "GH30" = "mediumseagreen",
  "GH55" = "red3", "GH3" = "goldenrod3", "GH28" = "darkcyan"
)

if (!file.exists(INFILE)) stop("Run the CAZyme kingdom analysis first. Missing input: ", INFILE)
x <- read_tsv(INFILE, col_types = cols(.default = col_character()),
  quote = "", name_repair = "minimal", progress = FALSE)
if (anyDuplicated(names(x)) || nrow(problems(x))) stop("Malformed input headers or rows.")
required <- c("Gene", "Substrate", "LCA_kingdom")
if (!all(required %in% names(x))) stop("Input needs columns: ", paste(required, collapse = ", "))
if (anyNA(x$Gene) || any(!nzchar(trimws(x$Gene))) || anyDuplicated(x$Gene)) {
  stop("Input must contain one nonempty, unique gene ID per row.")
}
samples <- names(x)[str_detect(names(x), "^PS[1235][-._]cast")]
if (!length(samples)) stop("No sample abundance columns found.")

# Whole substrate names: matches cellulose;chitosan, but not hemicellulose.
pattern <- regex("(^|[^A-Za-z])(cellulose|chitosan)([^A-Za-z]|$)", ignore_case = TRUE)
selected <- x %>% filter(str_detect(replace_na(Substrate, ""), pattern))
if (!nrow(selected)) stop("No extracellular genes have cellulose/chitosan substrate annotations.")
for (s in samples) {
  selected[[s]] <- suppressWarnings(as.numeric(selected[[s]]))
  if (any(!is.finite(selected[[s]]) | selected[[s]] < 0)) stop("Missing/invalid abundance in ", s)
}
selected$Sum_across_samples <- rowSums(as.matrix(selected[samples]))
selected$Mean_transcripts_per_mL <- selected$Sum_across_samples / length(samples)
# Recompute kingdom labels from raw taxonomy. This also works if the input
# table was exported before the broadened Protista rule was introduced.
has_assignment <- function(x) {
  !is.na(x) & !tolower(trimws(x)) %in%
    c("", "-", "na", "n/a", "none", "null", "unknown", "unassigned", "unclassified", "not assigned")
}
taxonomy_cols <- intersect(c("assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
  "LCA_phylum", "LCA_class", "LCA_order", "LCA_family", "LCA_genus", "LCA_species"), names(selected))
is_euk <- Reduce(`|`, lapply(selected[taxonomy_cols], function(v) {
  str_detect(replace_na(v, ""), regex("(^|[^A-Za-z])(Eukaryota|Eukarya)([^A-Za-z]|$)", ignore_case = TRUE))
}), init = rep(FALSE, nrow(selected)))
lower_taxonomy_cols <- intersect(
  c("LCA_phylum", "LCA_class", "LCA_order", "LCA_family", "LCA_genus", "LCA_species"), names(selected))
has_lower_taxonomy <- Reduce(`|`, lapply(selected[lower_taxonomy_cols], has_assignment),
                            init = rep(FALSE, nrow(selected)))
has_kingdom <- has_assignment(selected$LCA_kingdom)
protista <- is_euk & has_lower_taxonomy & !has_kingdom
selected$Kingdom_plot <- case_when(
  has_kingdom ~ trimws(selected$LCA_kingdom),
  protista ~ "Protista",
  TRUE ~ "Unclassified"
)
selected$Kingdom_assignment <- case_when(
  has_kingdom ~ "Original LCA_kingdom",
  protista ~ "Eukaryotic with lower-rank taxonomy but no kingdom",
  TRUE ~ "No kingdom assignment"
)

# Use the first recommended CAZyme family, matching the supplied reference.
recommend_cols <- names(selected)[
  tolower(gsub("[^A-Za-z0-9]", "", names(selected))) == "recommendresults"
]
if (length(recommend_cols) != 1) stop("Cannot uniquely identify Recommend.Results.")
annotation <- replace_na(selected[[recommend_cols[1]]], "")
all_families <- lapply(str_extract_all(annotation,
  regex("(GH|CE|PL|AA|CBM)[0-9]+", ignore_case = TRUE)), function(z) unique(toupper(z)))
selected$CAZyme_families_detected <- vapply(all_families, paste, collapse = ";", FUN.VALUE = character(1))
selected$Multiple_CAZyme_families <- lengths(all_families) > 1
selected$CAZyme_first_family <- vapply(all_families,
  function(z) if (length(z)) z[1] else NA_character_, character(1))
selected$CAZyme_family <- if_else(selected$CAZyme_first_family %in% names(fill_cols),
                                 selected$CAZyme_first_family, "Other")
# Unknown/unlisted families stay in Other so both pies have the same denominator.
# The exported Broad_group carries the same fungal classification as the profiles.
if ("Broad_group" %in% names(selected)) {
  selected$Is_fungal <- tolower(trimws(replace_na(selected$Broad_group, ""))) == "fungi"
} else {
  taxonomy_cols <- intersect(c("assigned_name", "LCA_superkingdom", "LCA_domain", "LCA_kingdom",
    "LCA_phylum", "LCA_class", "LCA_order", "LCA_family", "LCA_genus", "LCA_species"), names(selected))
  if (!length(taxonomy_cols)) stop("No taxonomy available for fungal partitioning.")
  selected$Is_fungal <- Reduce(`|`, lapply(taxonomy_cols, function(col) {
    str_detect(replace_na(selected[[col]], ""), regex("(^|[^A-Za-z])Fungi([^A-Za-z]|$)", ignore_case = TRUE))
  }))
  if ("LCA_phylum" %in% names(selected)) selected$Is_fungal <- selected$Is_fungal |
    tolower(replace_na(selected$LCA_phylum, "")) %in% tolower(c("Ascomycota", "Chytridiomycota",
      "Basidiomycota", "Mucoromycota", "Zoopagomycota", "Blastocladiomycota", "Microsporidia",
      "Cryptomycota", "Olpidiomycota"))
}

# Kingdom_plot uses the updated any-lower-rank Protista reassignment rule.
summary <- selected %>% group_by(Kingdom_plot) %>% summarise(
  Number_of_genes = n(), Sum_across_samples = sum(Sum_across_samples), .groups = "drop") %>%
  arrange(desc(Sum_across_samples), Kingdom_plot)
pool <- sum(summary$Sum_across_samples)
if (!is.finite(pool) || pool <= 0) stop("The selected genes have zero total abundance; percentages are undefined.")
summary <- summary %>% mutate(Total_percent = 100 * Sum_across_samples / pool)
stopifnot(abs(sum(summary$Total_percent) - 100) < 1e-6)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
prefix <- file.path(OUTDIR, "ribo0_extracellular_CAZymes_cellulose_chitosan")
write_tsv(selected %>% arrange(desc(Sum_across_samples), Gene), paste0(prefix, "_genes_taxonomy_abundances.tsv"))
writeLines(selected$Gene, paste0(prefix, "_gene_ids.txt"))
write_csv(summary, paste0(prefix, "_kingdom_total_percent.csv"))

kingdoms <- summary$Kingdom_plot
colors <- setNames(hue_pal()(length(kingdoms)), kingdoms)
if (file.exists(COLOR_FILE)) {
  existing <- read_csv(COLOR_FILE, col_types = cols(.default = col_character()), progress = FALSE)
  if (!all(c("Kingdom_plot", "Color") %in% names(existing)) || anyDuplicated(existing$Kingdom_plot)) {
    stop("The existing kingdom color table is malformed.")
  }
  for (k in kingdoms) {
    j <- match(k, existing$Kingdom_plot)
    if (!is.na(j) && !is.na(existing$Color[j])) colors[k] <- existing$Color[j]
  }
} else {
  fixed <- c(fungi = "red3", protista = "#D55E00", metazoa = "#0072B2",
    viridiplantae = "#009E73", bacteria = "#332288", archaea = "#AA4499", unclassified = "grey65")
  for (k in kingdoms) if (tolower(k) %in% names(fixed)) colors[k] <- fixed[[tolower(k)]]
}
write_csv(tibble(Kingdom_plot = names(colors), Color = unname(colors)), paste0(prefix, "_kingdom_colors.csv"))
d <- summary %>% filter(Total_percent > 0) %>% mutate(
  Kingdom_plot = factor(Kingdom_plot, levels = kingdoms),
  Slice_label = if_else(Total_percent >= 3, sprintf("%.1f%%", Total_percent), ""))
labels <- setNames(paste0(as.character(d$Kingdom_plot), " (", sprintf("%.1f", d$Total_percent), "%)"),
                   as.character(d$Kingdom_plot))
p <- ggplot(d, aes(x = "", y = Total_percent, fill = Kingdom_plot)) +
  geom_col(width = 1, color = "white", linewidth = .4) +
  geom_text(aes(label = Slice_label), position = position_stack(vjust = .5), size = 4) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = colors, breaks = levels(droplevels(d$Kingdom_plot)),
    labels = function(z) unname(labels[z]), name = NULL) +
  theme_void(base_size = BASE_SIZE) +
  theme(legend.position = "right", plot.margin = margin(10, 10, 10, 10))
height <- max(7, .32 * nrow(d) + 1)
ggsave(paste0(prefix, "_kingdom_pie_total_percent.png"), p,
  width = 12, height = height, dpi = DPI, bg = "white", limitsize = FALSE)
svg(paste0(prefix, "_kingdom_pie_total_percent.svg"), width = 12, height = height, bg = "white")
tryCatch(print(p), finally = dev.off())
print(as.data.frame(summary), row.names = FALSE)



# ================== CAZYME FAMILY / FUNGAL PARTITION ==================
# Match the reference: use the FIRST family in Recommend.Results, and group
# families outside the established palette as Other. This prevents a gene's
# abundance from being counted twice if multiple family names are listed.
GAP_PROPORTION <- 0.035
FUNGAL_EXPLODE_OFFSET <- 0.055
family_summary <- selected %>% group_by(CAZyme_family) %>% summarise(
  Number_of_genes = n(),
  total_transcripts = sum(Sum_across_samples),
  fungal_transcripts = sum(Sum_across_samples[Is_fungal]),
  nonfungal_transcripts = sum(Sum_across_samples[!Is_fungal]), .groups = "drop") %>%
  filter(total_transcripts > 0) %>% arrange(desc(total_transcripts), CAZyme_family) %>%
  mutate(
    total_fraction = total_transcripts / sum(total_transcripts),
    total_percent = 100 * total_fraction,
    fungal_fraction = fungal_transcripts / total_transcripts,
    nonfungal_fraction = nonfungal_transcripts / total_transcripts,
    fungal_percent_within_family = 100 * fungal_fraction,
    nonfungal_percent_within_family = 100 * nonfungal_fraction,
    fungal_percent_of_subset = 100 * fungal_transcripts / pool,
    nonfungal_percent_of_subset = 100 * nonfungal_transcripts / pool
  )
stopifnot(abs(sum(family_summary$total_transcripts) - pool) <= 1e-8 * max(1, pool),
          abs(sum(family_summary$total_percent) - 100) < 1e-6)
write_csv(family_summary, paste0(prefix, "_family_total_percent.csv"))

grand_total <- sum(family_summary$total_transcripts)
family_summary <- family_summary %>% mutate(
  xmin = lag(cumsum(total_transcripts), default = 0), xmax = cumsum(total_transcripts),
  wedge_width = xmax - xmin, gap = wedge_width * GAP_PROPORTION,
  family_xmin = xmin + gap / 2, family_xmax = xmax - gap / 2,
  family_width = family_xmax - family_xmin,
  fungal_xmin = family_xmin,
  fungal_xmax = family_xmin + family_width * fungal_fraction,
  nonfungal_xmin = fungal_xmax, nonfungal_xmax = family_xmax
)
observed <- family_summary$CAZyme_family
family_levels <- c(intersect(setdiff(names(fill_cols), "Other"), observed),
                   if ("Other" %in% observed) "Other")
family_summary$CAZyme_family <- factor(family_summary$CAZyme_family, levels = family_levels)
family_labels <- setNames(
  paste0(as.character(family_summary$CAZyme_family), " (", sprintf("%.1f", family_summary$total_percent), "%)"),
  as.character(family_summary$CAZyme_family))

make_diagonal_hatch <- function(xmin, xmax, ymin, ymax, n_lines) {
  bind_rows(lapply(seq(-.92, .92, length.out = n_lines), function(offset) {
    intersections <- tibble(u = c(0, 1, -offset, 1 - offset),
      v = c(offset, 1 + offset, 0, 1)) %>%
      filter(u >= 0, u <= 1, v >= 0, v <= 1) %>%
      mutate(u = round(u, 12), v = round(v, 12)) %>% distinct(u, v)
    if (nrow(intersections) < 2) return(tibble())
    ends <- intersections[c(1, nrow(intersections)), ]
    tibble(x = xmin + ends$u[1] * (xmax - xmin),
      y = ymin + ends$v[1] * (ymax - ymin),
      xend = xmin + ends$u[2] * (xmax - xmin),
      yend = ymin + ends$v[2] * (ymax - ymin))
  }))
}

# Typed empty data also supports a selected subset containing no fungal genes.
hatches <- tibble(x = double(), y = double(), xend = double(), yend = double())
for (i in seq_len(nrow(family_summary))) {
  row_i <- family_summary[i, ]
  if (row_i$fungal_fraction <= 0 || row_i$fungal_xmax <= row_i$fungal_xmin) next
  n_lines <- max(5, min(18, ceiling(5 + 65 * row_i$fungal_transcripts / grand_total)))
  hatches <- bind_rows(hatches, make_diagonal_hatch(
    row_i$fungal_xmin, row_i$fungal_xmax,
    FUNGAL_EXPLODE_OFFSET, 1 + FUNGAL_EXPLODE_OFFSET, n_lines))
}
family_plot <- ggplot() +
  geom_rect(data = filter(family_summary, nonfungal_fraction > 0),
    aes(xmin = nonfungal_xmin, xmax = nonfungal_xmax, ymin = 0, ymax = 1, fill = CAZyme_family),
    color = "white", linewidth = .65) +
  geom_rect(data = filter(family_summary, fungal_fraction > 0),
    aes(xmin = fungal_xmin, xmax = fungal_xmax,
        ymin = FUNGAL_EXPLODE_OFFSET, ymax = 1 + FUNGAL_EXPLODE_OFFSET, fill = CAZyme_family),
    color = "white", linewidth = .65) +
  geom_segment(data = hatches, aes(x = x, y = y, xend = xend, yend = yend),
    inherit.aes = FALSE, color = "black", linewidth = .38, alpha = .72, lineend = "butt") +
  scale_fill_manual(values = fill_cols[family_levels], breaks = family_levels,
    labels = function(z) unname(family_labels[z]), drop = FALSE) +
  scale_x_continuous(limits = c(0, grand_total), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.13), expand = c(0, 0)) +
  coord_polar(theta = "x", start = -pi / 2, clip = "off") +
  labs(fill = "CAZyme family") +
  guides(fill = guide_legend(nrow = min(4L, length(family_levels)), byrow = TRUE, title.position = "top")) +
  theme_void(base_size = 15) + theme(
    legend.position = "bottom", legend.direction = "horizontal",
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11), legend.key.size = grid::unit(.58, "cm"),
    plot.margin = margin(12, 18, 12, 18))
ggsave(paste0(prefix, "_family_fungal_partition_pie_total_percent.png"), family_plot,
  width = 11, height = 10, dpi = DPI, bg = "white")
svg(paste0(prefix, "_family_fungal_partition_pie_total_percent.svg"), width = 11, height = 10,
    pointsize = 12, bg = "white")
tryCatch(print(family_plot), finally = dev.off())
write_csv(tibble(CAZyme_family = family_levels, Color = unname(fill_cols[family_levels])),
          paste0(prefix, "_family_colors.csv"))
print(as.data.frame(family_summary %>% select(CAZyme_family, total_percent,
  fungal_percent_within_family, fungal_percent_of_subset)), row.names = FALSE)

message("Selected genes: ", nrow(selected), "; kingdom and family pies saved in: ", normalizePath(OUTDIR))

