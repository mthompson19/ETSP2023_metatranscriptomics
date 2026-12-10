library(ggplot2)
library(tidyr)
library(readr)
library(dplyr)
library(ggpubr)

# Set working directory (modify accordingly)
setwd("~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/Phys_Chem")

#### ========================== CAST COLORS & HIGHLIGHTS ==========================
# (your highlight_data_PS1... and cast_colors_PS* definitions go here)
# ... (KEEP EXACTLY AS YOU ALREADY HAVE THEM) ...

#### ========================== HELPER: compute limits ==========================

stations <- c("PS1", "PS2", "PS3", "PS5")
vars <- c("sigma","salinity","temp","chla","oxygen")

# read a station/var file robustly
read_var <- function(station, varname) {
  path <- paste0(station, "_", varname, ".csv")
  df <- read.csv(path)
  df <- df %>% mutate(across(-Depth, as.numeric))
  return(df)
}

# collect global x-limits for each variable across all stations & casts
compute_global_x_limits <- function() {
  out <- list()
  for (v in vars) {
    vals <- c()
    for (st in stations) {
      df <- read_var(st, v)
      # gather all non-Depth numeric values
      vals <- c(vals, df %>% select(-Depth) %>% unlist(use.names = FALSE))
    }
    vals <- vals[!is.na(vals)]
    if (length(vals)==0) {
      out[[v]] <- c(NA, NA)
    } else {
      mn <- min(vals); mx <- max(vals)
      pad <- (mx - mn) * 0.03
      if (mn == mx) { pad <- abs(mn) * 0.05 + 0.01 }
      out[[v]] <- c(mn - pad, mx + pad)
    }
  }
  return(out)
}

global_x_limits <- compute_global_x_limits()

# compute per-station depth limits (shared across that station's five panels)
compute_station_depth_limits <- function() {
  out <- list()
  for (st in stations) {
    depths <- c()
    for (v in vars) {
      df <- read_var(st, v)
      depths <- c(depths, df$Depth)
    }
    depths <- depths[!is.na(depths)]
    if (length(depths)==0) {
      out[[st]] <- c(0, 2000)
    } else {
      minD <- min(depths); maxD <- max(depths)
      padD <- (maxD - minD) * 0.02
      out[[st]] <- c(minD - padD, maxD + padD)
    }
  }
  return(out)
}

station_depth_limits <- compute_station_depth_limits()

#### ========================== PLOTTING FUNCTION (modified to accept limits) ==========================

create_profile_plot <- function(data_long, highlight_data, cast_colors, x_label, zoom,
                                x_lim = c(NA, NA), y_lim = c(NA, NA), font_size = 22) {
  highlight_points <- data_long %>% inner_join(highlight_data, by = c("Cast", "Depth"))
  
  p <- ggplot(data_long, aes(x = Value, y = Depth, color = Cast)) +
    geom_path(size = 1) +
    geom_point(data = highlight_points, aes(x = Value, y = Depth),
               size = 2, shape = 21, stroke = 1.5, color = "black") +
    # apply y and x scales WITH limits (do not use ylim()); for reversed axis use scale_y_reverse(limits = c(max, min))
    scale_y_reverse(expand = c(0,0)) +
    scale_x_continuous(position = "top", expand = c(0,0)) +
    scale_color_manual(values = cast_colors) +
    labs(x = x_label, y = "Depth (m)", color = "Cast") +
    theme_classic() +
    theme(
      legend.position = "right",
      text = element_text(size = font_size, color = "black"),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )
  
  # If x limits provided, set them via scale_x_continuous (this ensures consistent x axes across stations)
  if (!any(is.na(x_lim))) {
    p <- p + scale_x_continuous(position = "top", limits = x_lim, expand = c(0,0))
  }
  
  # If y limits provided, apply them to scale_y_reverse: NOTE: supply c(max, min) so top=0, bottom=maxDepth
  if (!any(is.na(y_lim))) {
    # y_lim is c(minDepth, maxDepth) from our computation; for scale_y_reverse we must pass limits = c(maxDepth, minDepth)
    p <- p + scale_y_reverse(limits = c(y_lim[2], y_lim[1]), expand = c(0,0))
  } else {
    # keep default scale_y_reverse if no y_lim provided
    p <- p + scale_y_reverse()
  }
  
  # Zoom argument: if you still want the specific "zoom", keep it but using coord_cartesian with same orientation;
  # NOTE: using zoom = TRUE will set y limits to 0-2000 (surface to 2000m) but we will set correctly using y_lim instead,
  # so you can safely ignore zoom or keep it for a specific choice. Here we respect y_lim and ignore zoom to avoid flips.
  return(p)
}

#### ========================== LOAD AND PLOT EACH STATION (uses the per-station y-limits and global x-limits) ==========================

station_labels <- c("Station 1", "Station 2", "Station 3", "Station 5")

# helper to create labelled row for a station with fixed axes
make_station_row <- function(station, station_label, start_label_index) {
  # Load data
  sigma_data <- read.csv(paste0(station, "_sigma.csv"))
  salinity_data <- read.csv(paste0(station, "_salinity.csv"))
  temp_data <- read.csv(paste0(station, "_temp.csv"))
  chla_data <- read.csv(paste0(station, "_chla.csv"))
  oxygen_data <- read.csv(paste0(station, "_oxygen.csv"))
  
  # Convert all but Depth to numeric
  sigma_data <- sigma_data %>% mutate(across(-Depth, as.numeric))
  salinity_data <- salinity_data %>% mutate(across(-Depth, as.numeric))
  temp_data <- temp_data %>% mutate(across(-Depth, as.numeric))
  chla_data <- chla_data %>% mutate(across(-Depth, as.numeric))
  oxygen_data <- oxygen_data %>% mutate(across(-Depth, as.numeric))
  
  # Convert data to long format
  sigma_long <- pivot_longer(sigma_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  salinity_long <- pivot_longer(salinity_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  temp_long <- pivot_longer(temp_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  chla_long <- pivot_longer(chla_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  oxygen_long <- pivot_longer(oxygen_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  
  # Get corresponding highlight data and cast colors
  highlight_data <- get(paste0("highlight_data_", station))
  cast_colors <- get(paste0("cast_colors_", station))
  
  # fetch the appropriate global x-limits and station y-limits
  sigma_xlim    <- global_x_limits[["sigma"]]
  salinity_xlim <- global_x_limits[["salinity"]]
  temp_xlim     <- global_x_limits[["temp"]]
  chla_xlim     <- global_x_limits[["chla"]]
  oxygen_xlim   <- global_x_limits[["oxygen"]]
  
  ylims <- station_depth_limits[[station]]  # this is c(minDepth, maxDepth)
  
  # Generate plots (we pass x_lim and y_lim into create_profile_plot)
  p_sigma <- create_profile_plot(sigma_long, highlight_data, cast_colors,
                                 expression("Sigma-theta ("*kg/m^3*")"),
                                 zoom = FALSE, x_lim = sigma_xlim, y_lim = ylims, font_size = 22)
  p_salinity <- create_profile_plot(salinity_long, highlight_data, cast_colors,
                                    "Salinity (ppt)",
                                    zoom = FALSE, x_lim = salinity_xlim, y_lim = ylims, font_size = 22)
  p_temp <- create_profile_plot(temp_long, highlight_data, cast_colors,
                                expression("Temperature ("*degree*"C)"),
                                zoom = FALSE, x_lim = temp_xlim, y_lim = ylims, font_size = 22)
  p_chla <- create_profile_plot(chla_long, highlight_data, cast_colors,
                                "Fluorescence (mg/mL)",
                                zoom = FALSE, x_lim = chla_xlim, y_lim = ylims, font_size = 22)
  p_oxygen <- create_profile_plot(oxygen_long, highlight_data, cast_colors,
                                  expression("Oxygen ("*mu*"mol/kg)"),
                                  zoom = FALSE, x_lim = oxygen_xlim, y_lim = ylims, font_size = 22)
  
  # label set (A–E, F–J, etc.)
  label_indices <- start_label_index:(start_label_index + 4)
  label_vector <- LETTERS[label_indices]
  
  # assemble row with common legend (per row)
  row_plot <- ggarrange(p_sigma, p_salinity, p_temp, p_chla, p_oxygen,
                        labels = label_vector,
                        font.label = list(size = 24, color = "black", face = "bold"),
                        common.legend = TRUE, legend = "right", ncol = 5, nrow = 1)
  
  # add left station label (bigger font)
  labeled_row <- annotate_figure(row_plot,
                                 left = text_grob(station_label, face = "bold", size = 26, rot = 90, vjust = 0.5))
  
  return(labeled_row)
}

# Build rows with sequential panel letters
row_PS1 <- make_station_row("PS1", "Station 1", start_label_index = 1)   # A–E
row_PS2 <- make_station_row("PS2", "Station 2", start_label_index = 6)   # F–J
row_PS3 <- make_station_row("PS3", "Station 3", start_label_index = 11)  # K–O
row_PS5 <- make_station_row("PS5", "Station 5", start_label_index = 16)  # P–T

# Stack rows vertically
final_plot <- ggarrange(row_PS1, row_PS2, row_PS3, row_PS5,
                        ncol = 1, nrow = 4,
                        heights = c(1, 1, 1, 1))

# Save figure
final_width_cm  <- 60
final_height_cm <- 55
ggsave("AllStations_AtoT_with_consistent_axes.svg",
       plot = final_plot,
       device = "svg",
       width = final_width_cm, height = final_height_cm,
       units = "cm", dpi = 300, limitsize = FALSE)

# Load required libraries
library(ggplot2)
library(tidyr)
library(readr)
library(dplyr)
library(ggpubr)

# Set working directory (modify accordingly)
setwd("~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/Phys_Chem")

#### ========================== CAST COLORS & HIGHLIGHTS ========================== ####

# Define separate highlight data for each station
highlight_data_PS1 <- tibble(
  Cast = c("Cast16", "Cast26", "Cast14", "Cast18", "Cast17", "Cast17", 
           "Cast9", "Cast10", "Cast24", "Cast10", "Cast19", "Cast23", 
           "Cast24", "Cast10", "Cast10"),
  Depth = c(10, 40, 50, 70, 80, 100, 125, 135, 150, 250, 250, 373, 615, 1000, 2000)
)

highlight_data_PS2 <- tibble(
  Cast = c("Cast52", "Cast51", "Cast46", "Cast44", "Cast34", "Cast52", 
           "Cast35", "Cast37", "Cast39", "Cast47", "Cast39", "Cast35", 
           "Cast35", "Cast35"),
  Depth = c(50, 60, 100, 110, 127, 180, 220, 220, 600, 637, 673, 1000, 2000, 3990)
)

highlight_data_PS3 <- tibble(
  Cast = c("Cast73", "Cast59", "Cast67", "Cast70", "Cast70", "Cast63", 
           "Cast73", "Cast69", "Cast73", "Cast74", "Cast74"),
  Depth = c(10, 50, 125, 140, 180, 200, 320, 350, 473, 1000, 4695)
)

highlight_data_PS5 <- tibble(
  Cast = c("Cast97", "Cast103", "Cast90", "Cast90", "Cast89", "Cast94", 
           "Cast103", "Cast88", "Cast99", "Cast90", "Cast90", "Cast89", 
           "Cast94", "Cast102"),
  Depth = c(10, 120, 110, 110, 110, 110, 160, 260, 300, 473, 473, 473, 473, 2000)
)

# Define separate cast colors for each station
cast_colors_PS1 <- c("Cast9" = "#1f77b4", "Cast10" = "#ff7f0e", "Cast14" = "#2ca02c", 
                     "Cast16" = "#d62728", "Cast17" = "#9467bd", "Cast18" = "#8c564b", 
                     "Cast19" = "#e377c2",  "Cast26" = "#ff1493")

cast_colors_PS2 <- c("Cast34" = "#1f77b4", "Cast35" = "#ff7f0e", "Cast37" = "#2ca02c",
                     "Cast39" = "#d62728", "Cast44" = "#9467bd", "Cast46" = "#8c564b",
                     "Cast52" = "#ff1493")

cast_colors_PS3 <- c("Cast59" = "#e377c2", "Cast63" = "#ff7f0e", "Cast67" = "#2ca02c",
                     "Cast69" = "#d62728", "Cast70" = "#9467bd", "Cast73" = "#8c564b",
                     "Cast74" = "#1f77b4")

cast_colors_PS5 <- c("Cast88" = "#1f77b4", "Cast89" = "#ff7f0e", "Cast90" = "#2ca02c",
                     "Cast94" = "#d62728", "Cast97" = "#9467bd", "Cast102" = "#e377c2",
                     "Cast103" = "#17becf")

#### ========================== PLOTTING FUNCTION ========================== ####

create_profile_plot <- function(data_long, highlight_data, cast_colors, x_label, zoom) {
  highlight_points <- data_long %>% 
    inner_join(highlight_data, by = c("Cast", "Depth"))
  
  p <- ggplot(data_long, aes(x = Value, y = Depth, color = Cast)) +
    geom_path(size = 1) +
    geom_point(data = highlight_points, aes(x = Value, y = Depth), 
               size = 2, shape = 21, stroke= 1.5, color = "black") +  # Hollow black points
    scale_y_reverse() +
    scale_x_continuous(position = "top") +
    scale_color_manual(values = cast_colors) +
    labs(x = x_label, y = "Depth (m)", color = "Cast") +
    theme_classic() +
    theme(
      legend.position = "right",
      text = element_text(size = 22, color = "black"),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )
  
  # Zoomed-in version (upper 500m)
  if (zoom) {
    p <- p + ylim(2000, 0)
  }
  
  return(p)
}

#### ========================== LOAD AND PLOT EACH STATION ========================== ####

stations <- c("PS1", "PS2", "PS3", "PS5")

for (station in stations) {
  # Load data
  sigma_data <- read.csv(paste0(station, "_sigma.csv"))
  salinity_data <- read.csv(paste0(station, "_salinity.csv"))
  temp_data <- read.csv(paste0(station, "_temp.csv"))
  chla_data <- read.csv(paste0(station, "_chla.csv"))
  oxygen_data <- read.csv(paste0(station, "_oxygen.csv"))
  
  # Convert all but Depth to numeric
  sigma_data <- sigma_data %>% mutate(across(-Depth, as.numeric))
  salinity_data <- salinity_data %>% mutate(across(-Depth, as.numeric))
  temp_data <- temp_data %>% mutate(across(-Depth, as.numeric))
  chla_data <- chla_data %>% mutate(across(-Depth, as.numeric))
  oxygen_data <- oxygen_data %>% mutate(across(-Depth, as.numeric))
  
  # Convert data to long format
  sigma_long <- pivot_longer(sigma_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  salinity_long <- pivot_longer(salinity_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  temp_long <- pivot_longer(temp_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  chla_long <- pivot_longer(chla_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  oxygen_long <- pivot_longer(oxygen_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  
  # Get corresponding highlight data and cast colors
  highlight_data <- get(paste0("highlight_data_", station))
  cast_colors <- get(paste0("cast_colors_", station))
  
  # Generate plots
  assign(paste0(station, "_sigma_plot"), create_profile_plot(sigma_long, highlight_data, cast_colors, 
                                                             expression("Sigma-theta ("*kg/m^3*")"), zoom = FALSE))
  assign(paste0(station, "_salinity_plot"), create_profile_plot(salinity_long, highlight_data, cast_colors, "Salinity (ppt)", zoom = FALSE))
  assign(paste0(station, "_temp_plot"), create_profile_plot(temp_long, highlight_data, cast_colors, 
                                                            expression("Temperature ("*degree*"C)"), zoom = FALSE))
  assign(paste0(station, "_chla_plot"), create_profile_plot(chla_long, highlight_data, cast_colors, "Fluorescence (mg/mL)", zoom = FALSE))
  assign(paste0(station, "_oxygen_plot"), create_profile_plot(oxygen_long, highlight_data, cast_colors, 
                                                              expression("Oxygen ("*mu*"mol/kg)"), zoom = FALSE))
  
  # Zoomed-in versions
  assign(paste0(station, "_sigma_zoom"), create_profile_plot(sigma_long, highlight_data, cast_colors, 
                                                             expression("Sigma-theta ("*kg/m^3*")"), zoom = TRUE))
  assign(paste0(station, "_salinity_zoom"), create_profile_plot(salinity_long, highlight_data, cast_colors, "Salinity (ppt)", zoom = TRUE))
  assign(paste0(station, "_temp_zoom"), create_profile_plot(temp_long, highlight_data, cast_colors, 
                                                            expression("Temperature ("*degree*"C)"), zoom = TRUE))
  assign(paste0(station, "_chla_zoom"), create_profile_plot(chla_long, highlight_data, cast_colors, "Fluorescence (mg/mL)", zoom = TRUE))
  assign(paste0(station, "_oxygen_zoom"), create_profile_plot(oxygen_long, highlight_data, cast_colors, 
                                                              expression("Oxygen ("*mu*"mol/kg)"), zoom = TRUE))
  
  # Arrange and save station-level plots
  assign(paste0(station, "_physchem"), ggarrange(
    get(paste0(station, "_sigma_zoom")), get(paste0(station, "_salinity_zoom")), 
    get(paste0(station, "_temp_zoom")), get(paste0(station, "_chla_zoom")), get(paste0(station, "_oxygen_zoom")),
    labels = c("A", "B", "C", "D", "E"),
    font.label = list(size = 12, color = "black", face = "bold"),
    common.legend = TRUE, legend = "right", ncol = 5, nrow = 1
  ))
  
  # Save station-level plot
  ggsave(paste0(station, "_physchem_2000_new.png"), plot = get(paste0(station, "_physchem")), 
         device = "png", width = 50, height = 12, units = "cm", dpi = 300, limitsize = FALSE)
  
}

library(ggplot2)
library(tidyr)
library(readr)
library(dplyr)
library(ggpubr)

# --- assumes create_profile_plot, highlight_data_PS*, cast_colors_PS* already defined ---

stations <- c("PS1", "PS2", "PS3", "PS5")
station_labels <- c("Station 1", "Station 2", "Station 3", "Station 5")

make_station_row <- function(station, station_label, start_label_index) {
  # Load data
  sigma_data    <- read.csv(paste0(station, "_sigma.csv"))
  salinity_data <- read.csv(paste0(station, "_salinity.csv"))
  temp_data     <- read.csv(paste0(station, "_temp.csv"))
  chla_data     <- read.csv(paste0(station, "_chla.csv"))
  oxygen_data   <- read.csv(paste0(station, "_oxygen.csv"))
  
  # Coerce numeric
  sigma_data    <- sigma_data    %>% mutate(across(-Depth, as.numeric))
  salinity_data <- salinity_data %>% mutate(across(-Depth, as.numeric))
  temp_data     <- temp_data     %>% mutate(across(-Depth, as.numeric))
  chla_data     <- chla_data     %>% mutate(across(-Depth, as.numeric))
  oxygen_data   <- oxygen_data   %>% mutate(across(-Depth, as.numeric))
  
  # long format
  sigma_long    <- pivot_longer(sigma_data,    cols = -Depth, names_to = "Cast", values_to = "Value")
  salinity_long <- pivot_longer(salinity_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  temp_long     <- pivot_longer(temp_data,     cols = -Depth, names_to = "Cast", values_to = "Value")
  chla_long     <- pivot_longer(chla_data,     cols = -Depth, names_to = "Cast", values_to = "Value")
  oxygen_long   <- pivot_longer(oxygen_data,   cols = -Depth, names_to = "Cast", values_to = "Value")
  
  highlight_data <- get(paste0("highlight_data_", station))
  cast_colors    <- get(paste0("cast_colors_", station))
  
  # create zoomed (0-2000 m) plots
  p_sigma <- create_profile_plot(sigma_long, highlight_data, cast_colors,
                                 expression("Sigma-theta ("*kg/m^3*")"), zoom = TRUE)
  p_sal   <- create_profile_plot(salinity_long, highlight_data, cast_colors, "Salinity (ppt)", zoom = TRUE)
  p_temp  <- create_profile_plot(temp_long, highlight_data, cast_colors,
                                 expression("Temperature ("*degree*"C)"), zoom = TRUE)
  p_chla  <- create_profile_plot(chla_long, highlight_data, cast_colors, "Fluorescence (mg/mL)", zoom = TRUE)
  p_o2    <- create_profile_plot(oxygen_long, highlight_data, cast_colors,
                                 expression("Oxygen ("*mu*"mol/kg)"), zoom = TRUE)
  
  # label set (A–E, F–J, etc.)
  label_indices <- start_label_index:(start_label_index + 4)
  label_vector  <- LETTERS[label_indices]
  
  # assemble 5 panels with legend
  row_plot <- ggarrange(p_sigma, p_sal, p_temp, p_chla, p_o2,
                        ncol = 5, nrow = 1,
                        labels = label_vector,
                        font.label = list(size = 24, color = "black", face = "bold"),
                        common.legend = TRUE, legend = "right")
  
  # add left label with padding to preserve space
  labeled_row <- annotate_figure(
    row_plot,
    left = text_grob(station_label, face = "bold", size = 26, rot = 90, vjust = 0.5)
  )
  
  # give extra left margin so label isn’t cut off
  labeled_row <- ggarrange(labeled_row, ncol = 1) +
    theme(plot.margin = margin(t = 5, r = 5, b = 5, l = 25))
  
  return(labeled_row)
}

# Build rows with sequential panel letters
row_PS1 <- make_station_row("PS1", "Station 1", start_label_index = 1)   # A–E
row_PS2 <- make_station_row("PS2", "Station 2", start_label_index = 6)   # F–J
row_PS3 <- make_station_row("PS3", "Station 3", start_label_index = 11)  # K–O
row_PS5 <- make_station_row("PS5", "Station 5", start_label_index = 16)  # P–T

# Stack rows vertically
final_plot <- ggarrange(row_PS1, row_PS2, row_PS3, row_PS5,
                        ncol = 1, nrow = 4,
                        heights = c(1, 1, 1, 1))

# Save figure
final_width_cm  <- 60   # a bit wider to fit labels and legends
final_height_cm <- 55
ggsave("AllStations_AtoT_with_StationLabels_BIGFONT.svg",
       plot = final_plot,
       device = "svg",
       width = final_width_cm, height = final_height_cm,
       units = "cm", dpi = 300, limitsize = FALSE)


# Load and process DNA/RNA data
dna_rna_norm <- function(file_name, x_label) {
  data <- read.csv(file_name)
  data_long <- tidyr::pivot_longer(data, cols = -Depth, names_to = "Station", values_to = "Value") %>%
    mutate(Depth = as.numeric(Depth)) %>%
    filter(!is.na(Value)) %>%
    arrange(Station, Depth)
  
  ggplot(data_long, aes(y = Depth, x = Value, color = Station)) +    
    geom_point(size = 2) +  
    geom_path(size = 1) +  
    scale_y_reverse() +  
    scale_x_continuous(position = "top") + 
    labs(
      x = x_label,
      y = "Depth (m)",
      color = "Station"
    ) +    
    theme_classic() +    
    theme(legend.position = "right", text = element_text(size = 14, color = "black"))
}

# Generate DNA/RNA plots
dna_plot <- dna_rna_norm("DNA_Norm.csv", expression("Normalized DNA Concentration (ng/"*mu*"L)"))
rna_plot <- dna_rna_norm("RNA_Norm.csv", expression("Normalized RNA Concentration (ng/"*mu*"L)"))

# Save DNA/RNA plots
ggsave("DNA_RNA_norm.png", 
       plot = ggpubr::ggarrange(dna_plot, rna_plot, 
                                ncol = 2, labels = c("A", "B"), 
                                common.legend = TRUE, legend = "right"),
       device = "png", width = 25, height = 15, units = "cm", dpi = 300, limitsize = FALSE)


# Arrange all 4 station oxygen profiles into one figure
all_oxygen_profiles <- ggarrange(
  PS1_oxygen_plot, PS2_oxygen_plot, PS3_oxygen_plot, PS5_oxygen_plot,
  labels = c("A. PS1", "B. PS2", "C. PS3", "D. PS5"),
  font.label = list(size = 14, face = "bold"),
  ncol = 2, nrow = 2,
  common.legend = FALSE  # ⬅️ this keeps individual legends
)


# Save the combined figure
ggsave("All_Stations_Oxygen_Profiles.png",
       plot = all_oxygen_profiles,
       width = 25, height = 25, units = "cm", dpi = 300)



# Load required libraries
library(ggplot2)
library(tidyr)
library(readr)
library(dplyr)
library(ggpubr)
install.packages("ggarrange")
library(ggarrange)

# Set working directory (modify accordingly)
setwd("~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/Phys_Chem")

#### ========================== CAST COLORS & HIGHLIGHTS ========================== ####

# Define highlight data and cast colors for each station
highlight_data_PS1 <- tibble(
  Cast = c("Cast16", "Cast26", "Cast14", "Cast18", "Cast17", "Cast17", 
           "Cast9", "Cast20", "Cast24", "Cast10", "Cast19", "Cast23", 
           "Cast24", "Cast10", "Cast10"),
  Depth = c(10, 40, 50, 70, 80, 100, 125, 135, 150, 250, 250, 373, 615, 1000, 2000)
)
highlight_data_PS2 <- tibble(
  Cast = c("Cast52", "Cast51", "Cast46", "Cast44", "Cast34", "Cast52", 
           "Cast35", "Cast37", "Cast39", "Cast47", "Cast39", "Cast35", 
           "Cast35", "Cast35"),
  Depth = c(50, 60, 100, 110, 127, 180, 220, 220, 600, 637, 673, 1000, 2000, 3990)
)
highlight_data_PS3 <- tibble(
  Cast = c("Cast73", "Cast59", "Cast67", "Cast70", "Cast70", "Cast63", 
           "Cast73", "Cast69", "Cast73", "Cast74", "Cast74"),
  Depth = c(10, 50, 125, 140, 180, 200, 320, 350, 473, 1000, 4695)
)
highlight_data_PS5 <- tibble(
  Cast = c("Cast97", "Cast103", "Cast90", "Cast90", "Cast89", "Cast94", 
           "Cast103", "Cast88", "Cast99", "Cast90", "Cast90", "Cast89", 
           "Cast94", "Cast102"),
  Depth = c(10, 120, 110, 110, 110, 110, 160, 260, 300, 473, 473, 473, 473, 2000)
)

cast_colors_PS1 <- c("Cast9" = "#1f77b4", "Cast10" = "#ff7f0e", "Cast14" = "#2ca02c", 
                     "Cast16" = "#d62728", "Cast17" = "#9467bd", "Cast18" = "#8c564b", 
                     "Cast19" = "#e377c2", "Cast20" = "#7f7f7f", "Cast26" = "#ff1493")
cast_colors_PS2 <- c("Cast34" = "#1f77b4", "Cast35" = "#ff7f0e", "Cast37" = "#2ca02c",
                     "Cast39" = "#d62728", "Cast44" = "#9467bd", "Cast46" = "#8c564b",
                     "Cast52" = "#ff1493")
cast_colors_PS3 <- c("Cast59" = "#e377c2", "Cast63" = "#ff7f0e", "Cast67" = "#2ca02c",
                     "Cast69" = "#d62728", "Cast70" = "#9467bd", "Cast73" = "#8c564b",
                     "Cast74" = "#1f77b4")
cast_colors_PS5 <- c("Cast88" = "#1f77b4", "Cast89" = "#ff7f0e", "Cast90" = "#2ca02c",
                     "Cast94" = "#d62728", "Cast97" = "#9467bd", "Cast102" = "#e377c2",
                     "Cast103" = "#17becf")

#### ========================== PLOTTING FUNCTION ========================== ####

create_profile_plot <- function(data_long, is_long = NULL, highlight_data, cast_colors, x_label, zoom) {
  highlight_points <- data_long %>%
    inner_join(highlight_data, by = c("Cast", "Depth"))
  
  # Compute axis limits
  oxygen_min <- min(data_long$Value, na.rm = TRUE)
  oxygen_max <- max(data_long$Value, na.rm = TRUE)
  
  p <- ggplot(data_long, aes(x = Value, y = Depth, color = Cast)) +
    geom_path(size = 1) +
    geom_point(data = highlight_points, aes(x = Value, y = Depth),
               size = 2, shape = 21, stroke = 1.5, color = "black") +
    scale_y_reverse() +
    scale_color_manual(values = cast_colors) +
    theme_classic() +
    theme(
      legend.position = "right",
      text = element_text(size = 14, color = "black"),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )
  
  # Add IS with scaling if provided
  if (!is.null(is_long)) {
    is_filtered <- is_long %>% filter(Cast %in% unique(data_long$Cast))
    is_min <- min(is_filtered$IS_Value, na.rm = TRUE)
    is_max <- max(is_filtered$IS_Value, na.rm = TRUE)
    
    # Compute scaling factor to match IS to oxygen scale
    scale_factor <- (oxygen_max - oxygen_min) / (is_max - is_min)
    
    # Rescale IS values to overlay on oxygen axis
    is_filtered <- is_filtered %>%
      mutate(IS_Value_scaled = (IS_Value - is_min) * scale_factor + oxygen_min)
    
    # Add rescaled IS points and line
    p <- p +
      geom_line(data = is_filtered, aes(x = IS_Value_scaled, y = Depth, group = Cast),
                inherit.aes = FALSE, color = "black", size = 1) +
      geom_point(data = is_filtered, aes(x = IS_Value_scaled, y = Depth),
                 inherit.aes = FALSE, color = "black", shape = 16, size = 2.5) +
      scale_x_continuous(
        name = "Oxygen (µmol/kg)",  # bottom axis
        sec.axis = sec_axis(~ (. - oxygen_min) / scale_factor + is_min, name = "IS (norm)"),  # top axis
        position = "bottom"
      )
  } else {
    p <- p + scale_x_continuous(name = "Oxygen (µmol/kg)", position = "bottom")
  }
  
  if (zoom) {
    p <- p + ylim(500, 0)
  }
  
  return(p)
}


#### ========================== LOAD AND PLOT EACH STATION ========================== ####



stations <- c("PS1", "PS2", "PS3", "PS5")

for (station in stations) {
  sigma_data <- read.csv(paste0(station, "_sigma.csv"))
  salinity_data <- read.csv(paste0(station, "_salinity.csv"))
  temp_data <- read.csv(paste0(station, "_temp.csv"))
  chla_data <- read.csv(paste0(station, "_chla.csv"))
  oxygen_data <- read.csv(paste0(station, "_oxygen.csv"))
  
  sigma_data <- sigma_data %>% mutate(across(-Depth, as.numeric))
  salinity_data <- salinity_data %>% mutate(across(-Depth, as.numeric))
  temp_data <- temp_data %>% mutate(across(-Depth, as.numeric))
  chla_data <- chla_data %>% mutate(across(-Depth, as.numeric))
  oxygen_data <- oxygen_data %>% mutate(across(-Depth, as.numeric))
  
  sigma_long <- pivot_longer(sigma_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  salinity_long <- pivot_longer(salinity_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  temp_long <- pivot_longer(temp_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  chla_long <- pivot_longer(chla_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  oxygen_long <- pivot_longer(oxygen_data, cols = -Depth, names_to = "Cast", values_to = "Value")
  
  highlight_data <- get(paste0("highlight_data_", station))
  cast_colors <- get(paste0("cast_colors_", station))
  
  # Filter IS data for current station
  is_long <- is_long_all %>% filter(Cast %in% names(cast_colors))
  
  assign(paste0(station, "_sigma_plot"), create_profile_plot(sigma_long, NULL, highlight_data, cast_colors, 
                                                             expression("Sigma-theta ("*kg/m^3*")"), zoom = FALSE))
  assign(paste0(station, "_salinity_plot"), create_profile_plot(salinity_long, NULL, highlight_data, cast_colors, "Salinity (ppt)", zoom = FALSE))
  assign(paste0(station, "_temp_plot"), create_profile_plot(temp_long, NULL, highlight_data, cast_colors, 
                                                            expression("Temperature ("*degree*"C)"), zoom = FALSE))
  assign(paste0(station, "_chla_plot"), create_profile_plot(chla_long, NULL, highlight_data, cast_colors, "Fluorescence (mg/mL)", zoom = FALSE))
  assign(paste0(station, "_oxygen_plot"), create_profile_plot(oxygen_long, is_long, highlight_data, cast_colors, 
                                                              expression("Oxygen ("*mu*"mol/kg)"), zoom = FALSE))
  
  assign(paste0(station, "_sigma_zoom"), create_profile_plot(sigma_long, NULL, highlight_data, cast_colors, 
                                                             expression("Sigma-theta ("*kg/m^3*")"), zoom = TRUE))
  assign(paste0(station, "_salinity_zoom"), create_profile_plot(salinity_long, NULL, highlight_data, cast_colors, "Salinity (ppt)", zoom = TRUE))
  assign(paste0(station, "_temp_zoom"), create_profile_plot(temp_long, NULL, highlight_data, cast_colors, 
                                                            expression("Temperature ("*degree*"C)"), zoom = TRUE))
  assign(paste0(station, "_chla_zoom"), create_profile_plot(chla_long, NULL, highlight_data, cast_colors, "Fluorescence (mg/mL)", zoom = TRUE))
  assign(paste0(station, "_oxygen_zoom"), create_profile_plot(oxygen_long, is_long, highlight_data, cast_colors, 
                                                              expression("Oxygen ("*mu*"mol/kg)"), zoom = TRUE))
  
  assign(paste0(station, "_physchem"), ggarrange(
    get(paste0(station, "_sigma_plot")), get(paste0(station, "_salinity_plot")), 
    get(paste0(station, "_temp_plot")), get(paste0(station, "_chla_plot")), get(paste0(station, "_oxygen_plot")),
    labels = c("A", "B", "C", "D", "E"),
    font.label = list(size = 10, color = "black", face = "bold"),
    common.legend = TRUE, legend = "right", ncol = 5, nrow = 2
  ))
  
  ggsave(paste0(station, "_physchem.png"), plot = get(paste0(station, "_physchem")), 
         device = "png", width = 40, height = 20, units = "cm", dpi = 300, limitsize = FALSE)
}





plot_oxygen_with_is <- function(station, oxygen_data, is_data, highlight_data, cast_colors) {
  # Prepare oxygen data (long)
  oxygen_long <- pivot_longer(oxygen_data, cols = -Depth, names_to = "Cast", values_to = "Oxygen")
  
  # Prepare highlight points
  highlight_points <- oxygen_long %>%
    inner_join(highlight_data, by = c("Cast", "Depth"))
  
  # Extract IS column for this station
  is_col <- grep(paste0("^", station, "_IS$"), names(is_data), value = TRUE)
  if (length(is_col) == 0) stop("No IS column found for ", station)
  
  is_station <- is_data %>%
    select(Depth, IS = all_of(is_col)) %>%
    filter(!is.na(IS))
  
  # Compute scaling factors for IS -> Oxygen axis alignment
  oxygen_min <- min(oxygen_long$Oxygen, na.rm = TRUE)
  oxygen_max <- max(oxygen_long$Oxygen, na.rm = TRUE)
  is_min <- min(is_station$IS, na.rm = TRUE)
  is_max <- max(is_station$IS, na.rm = TRUE)
  
  scale_factor <- (oxygen_max - oxygen_min) / (is_max - is_min)
  
  # Rescale IS to plot on oxygen axis
  is_station <- is_station %>%
    mutate(IS_scaled = (IS - is_min) * scale_factor + oxygen_min)
  
  # Build plot
  p <- ggplot() +
    geom_path(data = oxygen_long, aes(x = Oxygen, y = Depth, color = Cast), size = 1) +
    geom_point(data = highlight_points, aes(x = Oxygen, y = Depth), color = "black",
               shape = 21, size = 2.5, stroke = 1.2) +
    geom_line(data = is_station, aes(x = IS_scaled, y = Depth), color = "red", size = 1) +
    geom_point(data = is_station, aes(x = IS_scaled, y = Depth), color = "red", size = 2) +
    scale_y_reverse() +
    scale_color_manual(values = cast_colors) +
    scale_x_continuous(
      name = "Oxygen (µmol/kg)",           # Top axis
      sec.axis = sec_axis(
        ~ (. - oxygen_min) / scale_factor + is_min,
        name = "RNA abudnance (Internal standard normalized)"
      ),
      position = "top"  # Places oxygen on top, IS on bottom
    ) +
    labs(y = "Depth (m)", color = "Cast") +
    theme_classic() +
    theme(
      legend.position = "right",
      text = element_text(size = 14),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )
  
  return(p)
}

# Read IS data
is_data <- read.csv("../Ribo0/fungal_profile_IS.txt")


# Read one station's oxygen data
oxygen_data <- read.csv("PS1_oxygen.csv") %>% mutate(across(-Depth, as.numeric))

# Highlight & color definitions
highlight_data <- highlight_data_PS1
cast_colors <- cast_colors_PS1

# Plot it!
ps1_plot <- plot_oxygen_with_is("PS1", oxygen_data, is_data, highlight_data, cast_colors)

# View or save
print(ps1_plot)
ggsave("PS1_Oxygen_IS_plot.png", ps1_plot, width = 5, height = 6, dpi = 300)



# Load libraries
library(ggplot2)
library(tidyr)
library(dplyr)
library(readr)
library(ggpubr)
setwd("~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/Ribo0")

# === Load and reshape IS data ===
is_long_all <- read.delim("fungal_profile_IS.txt") %>%
  rename(IS = Fungal_Molecules_per_L_avg) %>%
  filter(!is.na(IS)) %>%
  mutate(Depth = as.numeric(Depth))

# === Define station metadata ===
stations <- c("PS1", "PS5")

highlight_list <- list(
  PS1 = highlight_data_PS1,
  PS5 = highlight_data_PS5
)

cast_colors_list <- list(
  PS1 = cast_colors_PS1,
  PS5 = cast_colors_PS5
)

# === Plotting function ===

plot_oxygen_with_is <- function(station, oxygen_data, is_long_all, highlight_data, cast_colors) {
  # Prepare oxygen data
  oxygen_long <- pivot_longer(oxygen_data, cols = -Depth, names_to = "Cast", values_to = "Oxygen")
  highlight_points <- inner_join(oxygen_long, highlight_data, by = c("Cast", "Depth"))
  
  # Filter and prepare IS data
  is_station <- is_long_all %>%
    filter(Station == station, !is.na(IS)) %>%
    mutate(
      Depth = round(as.numeric(Depth), 2),
      IS_scaled_val = IS / 1e8
    ) %>%
    arrange(Depth) %>%
    group_by(Depth) %>%
    mutate(
      Depth = Depth + 0.1 * (row_number() - 1)  # Add 0.1m per duplicate
    ) %>%
    ungroup()
  
  
  
  # Force fixed range for fungal transcripts: 0 to 2 × 10^8
  is_min <- 0
  is_max <- 2.5
  
  # Oxygen range
  oxygen_min <- min(oxygen_long$Oxygen, na.rm = TRUE)
  oxygen_max <- max(oxygen_long$Oxygen, na.rm = TRUE)
  
  # Scaling factor
  scale_factor <- (oxygen_max - oxygen_min) / (is_max - is_min)
  
  # Scaled IS values for plotting
  is_station <- is_station %>%
    mutate(IS_scaled = (IS_scaled_val - is_min) * scale_factor + oxygen_min)
  
  # Line segments
  is_segments <- is_station %>%
    mutate(x = IS_scaled, y = Depth) %>%
    mutate(xend = lead(x), yend = lead(y)) %>%
    filter(!is.na(xend) & !is.na(yend))
  
  # Plot
  p <- ggplot() +
    geom_path(data = oxygen_long, aes(x = Oxygen, y = Depth, color = Cast), size = 1) +
    geom_point(data = highlight_points, aes(x = Oxygen, y = Depth), color = "black",
               shape = 21, size = 2.5, stroke = 1.2) +
    geom_segment(data = is_segments,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 color = "black", size = 1.5) +
    geom_point(data = is_station,
               aes(x = IS_scaled, y = Depth),
               color = "black", size = 2.5) +
    scale_y_reverse() +
    scale_color_manual(values = cast_colors) +
    scale_x_continuous(
      name = "Oxygen (µmol/kg)",
      limits = c(0, 250),
      breaks = seq(0, 250, by = 50),
      sec.axis = sec_axis(
        ~ (. - oxygen_min) / scale_factor + is_min,
        name = expression("Fungal transcripts (×10"^8*" per L)"),
        breaks = seq(0, 2.5, by = 0.5)
      ),
      position = "top"
    ) +
    coord_cartesian(ylim = c(2000, 0)) +
    labs(y = "Depth (m)", color = "Cast") +
    theme_classic() +
    theme(
      legend.position = "right",
      text = element_text(size = 14),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  return(p)
}



# === Generate and collect plots ===
plot_list <- list()
setwd("~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/Phys_Chem")
oxygen_data <- read.csv(paste0(station, "_oxygen.csv"))
str(oxygen_data)

for (station in stations) {
  oxygen_data <- read.csv(paste0(station, "_oxygen.csv")) %>%
    mutate(across(-Depth, ~ as.numeric(gsub("[^0-9\\.]", "", .))))
  highlight_data <- highlight_list[[station]]
  cast_colors <- cast_colors_list[[station]]
  
  plot <- plot_oxygen_with_is(station, oxygen_data, is_long_all, highlight_data, cast_colors)
  plot_list[[station]] <- plot
}

# === Combine all into one figure ===
final_plot <- ggarrange(
  plot_list$PS1,  plot_list$PS5,
  labels = c("A. Station 1", "B. Station 5"),
  font.label = list(size = 12, face = "bold"),
  ncol = 2, nrow = 1,
  common.legend = F, legend = "right"
)

# === Save the figure ===
ggsave("All_Stations_Oxygen_Fungi_IS_Profile_15.png", final_plot, width = 10, height = 6, dpi = 300)


plot_oxygen_with_is_zoom <- function(station, oxygen_data, is_long_all, highlight_data, cast_colors) {
  # Prepare oxygen data
  oxygen_long <- pivot_longer(oxygen_data, cols = -Depth, names_to = "Cast", values_to = "Oxygen")
  highlight_points <- inner_join(oxygen_long, highlight_data, by = c("Cast", "Depth"))
  
  # Prepare IS data and scale fungal transcripts
  is_station <- is_long_all %>%
    filter(Station == station, !is.na(IS)) %>%
    mutate(
      Depth = round(as.numeric(Depth), 2),
      IS_scaled_val = IS / 1e8
    ) %>%
    arrange(Depth) %>%
    group_by(Depth) %>%
    mutate(
      Depth = Depth + 0.1 * (row_number() - 1)  # Add 0.1m per duplicate
    ) %>%
    ungroup()
  
  
  # Fixed range for fungal transcripts
  is_min <- 0
  is_max <- 2.5
  
  # Fixed range for oxygen
  oxygen_min <- 0
  oxygen_max <- 2000
  
  # Scale factor
  scale_factor <- (oxygen_max - oxygen_min) / (is_max - is_min)
  
  # Scale IS values
  is_station <- is_station %>%
    mutate(IS_scaled = (IS_scaled_val - is_min) * scale_factor + oxygen_min)
  
  # Line segments
  is_segments <- is_station %>%
    mutate(x = IS_scaled, y = Depth) %>%
    mutate(xend = lead(x), yend = lead(y)) %>%
    filter(!is.na(xend) & !is.na(yend))
  
  # Plot
  p <- ggplot() +
    geom_path(data = oxygen_long, aes(x = Oxygen, y = Depth, color = Cast), size = 2) +
    geom_point(data = highlight_points, aes(x = Oxygen, y = Depth), color = "black",
               shape = 21, size = 2.5, stroke = 1.2) +
    geom_segment(data = is_segments, aes(x = x, y = y, xend = xend, yend = yend), color = "black", size = 1.5) +
    geom_point(data = is_station, aes(x = IS_scaled, y = Depth), color = "black", size = 4) +
    scale_y_reverse() +
    scale_color_manual(values = cast_colors) +
    scale_x_continuous(
      name = "Oxygen (µmol/kg)",
      limits = c(0, 250),
      breaks = seq(0, 250, by = 50),
      sec.axis = sec_axis(
        ~ (. - oxygen_min) / scale_factor + is_min,
        name = expression("Fungal transcripts (×10"^8*" per L)"),
        breaks = seq(0, 2.5, by = 0.5)
      ),
      position = "top"
    ) +
    coord_cartesian(ylim = c(2000, 0)) +  # Zoom to 0–500 m
    labs(y = "Depth (m)", color = "Cast") +
    theme_classic() +
    theme(
      legend.position = "right",
      text = element_text(size = 14),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  return(p)
}




# === Generate and collect zoomed (0–500 m) plots ===
zoom_plot_list <- list()

for (station in stations) {
  # Load and clean oxygen data
  oxygen_data <- read.csv(paste0(station, "_oxygen.csv")) %>%
    mutate(across(-Depth, ~ as.numeric(gsub("[^0-9\\.]", "", .)))) %>%
    mutate(Depth = as.numeric(Depth))
  
  highlight_data <- highlight_list[[station]]
  cast_colors <- cast_colors_list[[station]]
  
  # Generate zoomed plot
  zoom_plot <- plot_oxygen_with_is_zoom(station, oxygen_data, is_long_all, highlight_data, cast_colors)
  zoom_plot_list[[station]] <- zoom_plot
}


# Combine into one 2x2 figure
final_zoom_plot <- ggarrange(
  zoom_plot_list$PS1, zoom_plot_list$PS5,
  labels = c("A. Station 1", "B. Station 5"),
  font.label = list(size = 12, face = "bold"),
  ncol = 2, nrow = 1,
  common.legend = F, legend = "right"
)

# Save the zoomed figure
ggsave("All_Stations_Oxygen_Fungi_IS_Profile_0_2000m.png", final_zoom_plot, width = 10, height = 8, dpi = 300)

 
plot_list <- list()

for (station in stations) {
  oxygen_data <- read.csv(paste0(station, "_oxygen.csv")) %>%
    mutate(across(-Depth, ~ as.numeric(gsub("[^0-9\\.]", "", .)))) %>%
    mutate(Depth = as.numeric(Depth))
  
  highlight_data <- highlight_list[[station]]
  cast_colors <- cast_colors_list[[station]]
  
  plot <- plot_oxygen_with_is(station, oxygen_data, is_long_all, highlight_data, cast_colors)
  plot_list[[station]] <- plot
  
  # Save individual full-depth plot
  ggsave(
    filename = paste0("Oxygen_IS_Profile_", station, ".png"),
    plot = plot,
    width = 6,
    height = 8,
    dpi = 300
  )
}


plot_is_only <- function(station, is_long_all) {
  # Filter and prepare IS data
  is_station <- is_long_all %>%
    filter(Station == station, !is.na(IS)) %>%
    mutate(Depth = round(as.numeric(Depth), 2)) %>%
    arrange(Depth) %>%
    distinct(Depth, .keep_all = TRUE)
  
  # Line segments
  is_segments <- is_station %>%
    mutate(x = IS, y = Depth) %>%
    mutate(xend = lead(x), yend = lead(y)) %>%
    filter(!is.na(xend) & !is.na(yend))
  
  # Plot
  p <- ggplot() +
    geom_segment(data = is_segments,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 color = "red", size = 1) +
    geom_point(data = is_station,
               aes(x = IS, y = Depth),
               color = "red", size = 2) +
    scale_y_reverse() +
    labs(
      x = "RNA abundance (Internal Standard normalized)",
      y = "Depth (m)",
      title = paste("IS Profile -", station)
    ) +
    theme_classic() +
    theme(
      text = element_text(size = 12),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  return(p)
}

is_plot_list <- list()

for (station in stations) {
  is_plot <- plot_is_only(station, is_long_all)
  is_plot_list[[station]] <- is_plot
}

final_is_plot <- ggarrange(
  is_plot_list$PS1, is_plot_list$PS2, is_plot_list$PS3, is_plot_list$PS5,
  labels = c("A. PS1", "B. PS2", "C. PS3", "D. PS5"),
  font.label = list(size = 12, face = "bold"),
  ncol = 2, nrow = 2
)

ggsave("IS_Only_Profiles.png", final_is_plot, width = 8, height = 12, dpi = 300)

