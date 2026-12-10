library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(ggpubr)

setwd("~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/RNA/PolyA")

# make sure output folder exists
dir.create("IS_sample_curves", showWarnings = FALSE, recursive = TRUE)

# ----------------- Load data -----------------
data <- read.csv("gene_counts_trueLength_allLanes_conc.csv", header = TRUE)

# ----------------- Keep all IS lane columns -----------------
# Adjust this if your metadata columns are different
sample_cols <- grep("^PS1\\.cast.*IS.*_L00[1-6]$", colnames(data), value = TRUE)

if (length(sample_cols) == 0) stop("No lane-specific IS columns found.")

# ----------------- Long format -----------------
is_data_long <- data %>%
  select(gene, Length, concentration_Mix1, all_of(sample_cols)) %>%
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "Sample",
    values_to = "Count"
  ) %>%
  mutate(
    # remove only the lane suffix so L001/L002/L003 stay as separate points in the data,
    # but the sample groups collapse to one panel each
    SampleGroup = str_remove(Sample, "_L00[1-6]$"),
    
    # extract the cast depth correctly: 10, 14, 17, 20, 23, 25
    Depth = as.numeric(str_match(SampleGroup, "cast(\\d+)")[, 2]),
    
    Coverage = (Count * 150) / Length,
    Molecules_Added = concentration_Mix1 * 0.5 * (6.022e23 / 1e18)
  )

# ----------------- Order panels by depth -----------------
ordered_samples <- is_data_long %>%
  distinct(SampleGroup, Depth) %>%
  arrange(Depth) %>%
  pull(SampleGroup)

# ----------------- Make one plot per sample group -----------------
plot_list_ordered <- list()

for (sample in ordered_samples) {
  df <- filter(is_data_long, SampleGroup == sample)
  
  model <- lm(Molecules_Added ~ 0 + Coverage, data = df)
  slope <- coef(model)[1]
  r2 <- summary(model)$r.squared
  
  p <- ggplot(df, aes(x = Coverage, y = Molecules_Added)) +
    geom_point(color = "blue", size = 3) +
    geom_smooth(method = "lm", formula = y ~ 0 + x, color = "red", se = FALSE) +
    labs(
      title = sample,
      subtitle = paste0(
        "y = ", format(slope, digits = 4, scientific = TRUE), "x",
        " | R² = ", round(r2, 4)
      ),
      x = "Coverage (Count × 150 / Salmon Length)",
      y = "Molecules of ERCC added"
    ) +
    theme_classic(base_size = 14)
  
  plot_list_ordered[[sample]] <- p
}

# ----------------- Combine into 6-panel figure -----------------
combined_plot <- ggarrange(
  plotlist = plot_list_ordered,
  ncol = 2,
  nrow = 3,
  labels = LETTERS[1:6]
)

# print it to the screen if running interactively
print(combined_plot)

# ----------------- Save as ONE file -----------------
png(
  filename = "IS_sample_curves/IS_standard_curves_combined_Z.png",
  width = 9.5,
  height = 12,
  units = "in",
  res = 300
)
print(combined_plot)
dev.off()