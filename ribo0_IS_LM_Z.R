# Set working directory
setwd("~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/IS")




library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(ggpubr)

# Load Data
# -----------------
data <- read.table("ERCC_bbmap_featureCounts.txt", header = TRUE, sep = "\t")

# Extract key info
ercc_ids <- data$Geneid
lengths <- data$Length
concentration <- data$concentration_Mix1  # attomol/µL

# Keep only sample columns (remove metadata)
data_clean <- data[, 7:(ncol(data) - 1)]
colnames(data_clean) <- gsub("(_L00[1-6]\\.sorted\\.bam)", "", colnames(data_clean))
# Add identifiers
data_clean$ERCC_ID <- ercc_ids
data_clean$Length <- lengths
data_clean$concentration_Mix1 <- concentration

# -----------------
# Select all IS technical replicate columns
# -----------------
is_sample_cols <- grep("IS", colnames(data_clean), value = TRUE)
if (length(is_sample_cols) < 1) stop("❌ No IS sample columns found.")

# -----------------
# Pivot data to long format
# -----------------
is_data_long <- data_clean %>%
  select(all_of(is_sample_cols), ERCC_ID, Length, concentration_Mix1) %>%
  pivot_longer(cols = all_of(is_sample_cols), names_to = "Sample", values_to = "Count") %>%
  mutate(
    Coverage = (Count * 150) / Length,
    Molecules_Added = concentration_Mix1 * 0.5 * (6.022e23 / 1e18)
  )


# ---------------------------
# Extract depth from sample name
# ---------------------------
extract_depth <- function(name) {
  as.numeric(str_extract(name, "\\d+"))
}

# Add depth info to the data
is_data_long <- is_data_long %>%
  mutate(Depth = extract_depth(Sample))

# Get ordered samples by depth
ordered_samples <- is_data_long %>%
  distinct(Sample, Depth) %>%
  arrange(Depth) %>%
  pull(Sample)

# Depth to sample mapping (adjust these names as they appear in your data)
depth_order <- c(50, 80, 135, 250, 373, 2000)

# Match depths to sample names
depth_sample_map <- is_data_long %>%
  distinct(Sample, Depth) %>%
  filter(Depth %in% depth_order) %>%
  arrange(match(Depth, depth_order))  # Match exact desired order

# Create and store plots in a list in the correct order
plot_list_ordered <- list()

for (sample in ordered_samples) {
  df <- filter(is_data_long, Sample == sample)
  
  # Force regression through the origin
  model <- lm(Molecules_Added ~ 0 + Coverage, data = df)
  summary_model <- summary(model)
  
  slope <- coef(model)[1]
  r2 <- summary_model$r.squared
  
  p <- ggplot(df, aes(x = Coverage, y = Molecules_Added)) +
    geom_point(color = "blue", size = 3) +
    geom_smooth(method = "lm", formula = y ~ 0 + x, color = "red", se = FALSE) +
    labs(
      title = sample,
      subtitle = paste0(
        "y = ", format(slope, digits = 4, scientific = TRUE), "x",
        " | R² = ", round(r2, 4)
      ),
      x = "Coverage (Count × 150 / Length)",
      y = "Molecules of ERCC added"
    ) +
    theme_classic(base_size = 14)
  
  plot_list_ordered[[sample]] <- p
}

# Combine using ggarrange (3 rows × 2 columns)
combined_plot <- ggarrange(
  plotlist = plot_list_ordered,
  ncol = 2,
  nrow = 3,
  labels = LETTERS[1:6]
)

# Save the combined plot
ggsave("IS_sample_curves/IS_standard_curves_combined_Z.png",
       plot = combined_plot, width = 9.5, height = 12)

