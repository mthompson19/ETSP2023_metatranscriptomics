# ============================================================

# PCA and NMDS on filtered subset counts

# Labels = depth from sample names

# ============================================================

# Install if needed:

# install.packages(c("ggplot2", "ggrepel"))

# BiocManager::install(c("edgeR", "vegan"))

setwd("~/OneDrive - University of South Carolina/PengLab/MTfiles/ETSP23/RNA/Ribo0/DEG")

library(edgeR)
library(vegan)
library(ggplot2)
library(ggrepel)

# ----------------------------

# Read filtered counts table

# ----------------------------

counts_df <- read.csv(
  "genes_from_all_subsets_with_ribo_counts.csv",
  check.names = FALSE
)

# Keep PS columns only

ps_cols <- grep("^PS", names(counts_df), value = TRUE)
if (length(ps_cols) == 0) stop("No PS columns found in the input file.")

counts <- as.matrix(counts_df[, ps_cols, drop = FALSE])
storage.mode(counts) <- "numeric"

# Check lengths

if (!("Length" %in% names(counts_df))) {
  stop("The input file must contain a Length column.")
}

# ----------------------------

# Parse depth from sample names

# Example: PS5-cast90-110m-R1_S247 -> 110

# ----------------------------

sample_depth <- as.numeric(sub("^.*-([0-9]+)m.*$", "\\1", ps_cols))
if (any(is.na(sample_depth))) {
  stop("Could not parse depth from one or more sample names.")
}

sample_info <- data.frame(
  sample = ps_cols,
  depth = sample_depth,
  stringsAsFactors = FALSE
)

# ----------------------------

# TMM normalization + logCPM

# ----------------------------

dge <- DGEList(counts = counts)
dge <- calcNormFactors(dge, method = "TMM")

logCPM <- cpm(dge, log = TRUE, prior.count = 2)

# Samples as rows for ordination

mat_samples <- t(logCPM)
rownames(mat_samples) <- sample_info$sample

# ----------------------------

# PCA

# ----------------------------

pca <- prcomp(mat_samples, center = TRUE, scale. = TRUE)

pca_df <- data.frame(
  sample = sample_info$sample,
  depth = sample_info$depth,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  stringsAsFactors = FALSE
)

p1 <- ggplot(pca_df, aes(x = PC1, y = PC2, label = depth, color = depth)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3, max.overlaps = Inf) +
  theme_classic() +
  labs(
    title = "PCA of filtered genes",
    x = paste0("PC1 (", round(summary(pca)$importance[2, 1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(summary(pca)$importance[2, 2] * 100, 1), "%)")
  )

print(p1)

ggsave("PCA_depth_labels.png", p1, width = 8, height = 6, dpi = 300)

# ----------------------------

# NMDS

# ----------------------------

# Bray-Curtis on samples

set.seed(123)
dge <- DGEList(counts = counts)
dge <- calcNormFactors(dge, method = "TMM")

tmm_cpm <- cpm(dge, log = FALSE, normalized.lib.sizes = TRUE)
mat_samples <- t(tmm_cpm)

nmds <- metaMDS(mat_samples, distance = "bray", k = 2, trymax = 100, autotransform = FALSE)

nmds_df <- data.frame(
  sample = sample_info$sample,
  depth = sample_info$depth,
  NMDS1 = nmds$points[, 1],
  NMDS2 = nmds$points[, 2],
  stringsAsFactors = FALSE
)

p2 <- ggplot(nmds_df, aes(x = NMDS1, y = NMDS2, label = depth, color = depth)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3, max.overlaps = Inf) +
  theme_classic() +
  labs(
    title = "NMDS of filtered genes",
    x = "NMDS1",
    y = "NMDS2"
  )

print(p2)

ggsave("NMDS_depth_labels.png", p2, width = 8, height = 6, dpi = 300)

# ----------------------------

# Save coordinates

# ----------------------------

write.csv(pca_df, "PCA_coordinates_depth_labels.csv", row.names = FALSE)
write.csv(nmds_df, "NMDS_coordinates_depth_labels.csv", row.names = FALSE)

# ----------------------------

# Optional: color by station instead of depth

# ----------------------------

sample_info$station <- sub("-.*$", "", sample_info$sample)

pca_df$station <- sample_info$station
nmds_df$station <- sample_info$station

p1_station <- ggplot(pca_df, aes(x = PC1, y = PC2, label = depth, color = station)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3, max.overlaps = Inf) +
  theme_classic() +
  labs(title = "PCA of filtered genes", x = "PC1", y = "PC2")

p2_station <- ggplot(nmds_df, aes(x = NMDS1, y = NMDS2, label = depth, color = station)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3, max.overlaps = Inf) +
  theme_classic() +
  labs(title = "NMDS of filtered genes", x = "NMDS1", y = "NMDS2")

print(p1_station)
print(p2_station)

ggsave("PCA_station_colors_depth_labels.png", p1_station, width = 8, height = 6, dpi = 300)
ggsave("NMDS_station_colors_depth_labels.png", p2_station, width = 8, height = 6, dpi = 300)








# ----------------------------
# Hierarchical clustering
# Uses Bray-Curtis dissimilarity among samples
# ----------------------------

# Bray-Curtis distance matrix from TMM-normalized CPM values
bray_dist <- vegdist(mat_samples, method = "bray")

# Average linkage (UPGMA); appropriate for Bray-Curtis distances
hc <- hclust(bray_dist, method = "average")

# Label samples by depth
hc_labels <- paste0(
  sample_info$station,
  " | ",
  sample_info$depth,
  " m"
)

# Ensure labels stay in the same order as the count matrix columns/samples
names(hc_labels) <- sample_info$sample
hc$labels <- hc_labels[hc$labels]

# Plot and save dendrogram
png(
  "Hierarchical_clustering_BrayCurtis.png",
  width = 2600,
  height = 1600,
  res = 300
)

plot(
  hc,
  main = "Hierarchical clustering of filtered gene expression",
  sub = "Bray-Curtis dissimilarity of TMM-normalized CPM",
  xlab = "",
  ylab = "Bray-Curtis dissimilarity",
  hang = -1,
  cex = 0.8
)

dev.off()

# Optional: define four clusters and save cluster assignments
sample_info$HC_cluster <- cutree(hc, k = 4)

write.csv(
  sample_info,
  "Hierarchical_clustering_sample_groups.csv",
  row.names = FALSE
)


# ----------------------------
# Hierarchical clustering figure:
# station colors + station/depth labels
# ----------------------------

# Make sure station is available before plotting
sample_info$station <- sub("-.*$", "", sample_info$sample)

# Bray-Curtis distance matrix from TMM-normalized CPM
bray_dist <- vegdist(mat_samples, method = "bray")

# Hierarchical clustering using average linkage
hc <- hclust(bray_dist, method = "average")

# Create one color per station
station_levels <- sort(unique(sample_info$station))
station_colors <- setNames(
  grDevices::hcl.colors(length(station_levels), palette = "Dark 3"),
  station_levels
)

# Create labels for each sample
label_by_sample <- setNames(
  paste0(sample_info$station, " | ", sample_info$depth, " m"),
  sample_info$sample
)

station_by_sample <- setNames(
  sample_info$station,
  sample_info$sample
)

# Put labels and colors in dendrogram leaf order
ordered_samples <- hc$labels[hc$order]
tip_labels <- label_by_sample[ordered_samples]
tip_colors <- station_colors[station_by_sample[ordered_samples]]

# Save figure
png(
  "Hierarchical_clustering_BrayCurtis_station_depth.png",
  width = 3200,
  height = 2000,
  res = 300
)

max_height <- max(hc$height)

par(mar = c(10, 4, 4, 2) + 0.1)

plot(
  hc,
  labels = FALSE,
  hang = -0.05,
  main = "Hierarchical clustering of filtered gene expression",
  sub = "Bray-Curtis dissimilarity of TMM-normalized CPM",
  xlab = "",
  ylab = "Bray-Curtis dissimilarity",
  ylim = c(-0.25 * max_height, max_height)
)

# Colored points at the dendrogram tips
points(
  x = seq_along(ordered_samples),
  y = rep(0, length(ordered_samples)),
  pch = 16,
  col = tip_colors,
  cex = 1.1
)

# Colored station | depth labels
text(
  x = seq_along(ordered_samples),
  y = rep(-0.03 * max_height, length(ordered_samples)),
  labels = tip_labels,
  srt = 90,
  adj = 1,
  col = tip_colors,
  cex = 0.75,
  xpd = TRUE
)

legend(
  "topright",
  legend = station_levels,
  col = station_colors[station_levels],
  pch = 16,
  title = "Station",
  bty = "n",
  cex = 0.9
)

dev.off()

# Optional: assign samples to four groups
sample_info$HC_cluster <- cutree(hc, k = 4)

write.csv(
  sample_info,
  "Hierarchical_clustering_sample_groups.csv",
  row.names = FALSE
)





