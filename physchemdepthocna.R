# ============================================================
# Environmental depth profiles
#
# Row 1:
#   Oxygen = blue, upper x-axis
#   Chlorophyll a = green, lower x-axis
#
# Row 2:
#   Nitrite = purple, upper x-axis
#   Ammonium = yellow, lower x-axis
#
# Black points:
#   Oxygen for the oxygen/chlorophyll plots
#   Nitrite for PS1, PS3, and PS5 nutrient plots
#   Ammonium for PS2 because PS2 nitrite is excluded
#
# Outputs:
#   1. Full depth: 0-4700 m
#   2. Upper 500 m with recalculated x-axis ranges
#
# Negative nitrite and NH4 values are changed to zero.
# ============================================================

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

setwd(
  "~/Library/CloudStorage/OneDrive-UniversityofSouthCarolina/PengLab/MTfiles/ETSP23/Main_figs/Phys_Chem"
)

stations <- c("PS1", "PS2", "PS3", "PS5")

# ------------------------------------------------------------
# Mean that returns NA when every value is missing
# ------------------------------------------------------------
mean_or_na <- function(x) {
  
  if (all(is.na(x))) {
    NA_real_
  } else {
    mean(x, na.rm = TRUE)
  }
}

# ------------------------------------------------------------
# Read and average one wide cast-profile file
#
# Expected format:
# Depth, Cast.1, Cast.2, Cast.3, ...
# ------------------------------------------------------------
read_cast_profile <- function(
    filename,
    station,
    variable
) {
  
  read_csv(
    filename,
    show_col_types = FALSE,
    na = c("", "NA", "NaN")
  ) %>%
    pivot_longer(
      cols = -Depth,
      names_to = "Cast",
      values_to = "Value"
    ) %>%
    mutate(
      Station = station,
      Variable = variable,
      Depth = as.numeric(Depth),
      Value = as.numeric(Value)
    ) %>%
    group_by(
      Station,
      Variable,
      Depth
    ) %>%
    summarise(
      n_casts = sum(!is.na(Value)),
      Value = mean_or_na(Value),
      .groups = "drop"
    )
}

# ============================================================
# SAMPLE METADATA
# ============================================================

sample_metadata <- read_csv(
  "sample_metadata.csv",
  show_col_types = FALSE
) %>%
  transmute(
    sample_name = sample_name,
    Station = as.character(station),
    Depth = as.numeric(depth),
    Category = Category
  ) %>%
  filter(
    Station %in% stations,
    is.finite(Depth)
  ) %>%
  distinct(
    Station,
    Depth
  ) %>%
  mutate(
    Station = factor(
      Station,
      levels = stations
    )
  )

# ============================================================
# OXYGEN
# ============================================================

oxygen_profiles <- bind_rows(
  read_cast_profile(
    "PS1_oxygen.csv",
    "PS1",
    "Oxygen"
  ),
  read_cast_profile(
    "PS2_oxygen.csv",
    "PS2",
    "Oxygen"
  ),
  read_cast_profile(
    "PS3_oxygen.csv",
    "PS3",
    "Oxygen"
  ),
  read_cast_profile(
    "PS5_oxygen.csv",
    "PS5",
    "Oxygen"
  )
)

# ============================================================
# CHLOROPHYLL A
# ============================================================

chla_profiles <- bind_rows(
  read_cast_profile(
    "PS1_chla.csv",
    "PS1",
    "Chlorophyll a"
  ),
  read_cast_profile(
    "PS2_chla.csv",
    "PS2",
    "Chlorophyll a"
  ),
  read_cast_profile(
    "PS3_chla.csv",
    "PS3",
    "Chlorophyll a"
  ),
  read_cast_profile(
    "PS5_chla.csv",
    "PS5",
    "Chlorophyll a"
  )
)

# ============================================================
# NITRITE AND AMMONIUM
# ============================================================

nutrients <- read_csv(
  "931516_v1_rr2311_no2_nh4.csv",
  show_col_types = FALSE,
  na = c("", "NA", "NaN")
) %>%
  mutate(
    Station = as.character(Station),
    Cast_Number = as.character(Cast_Number),
    Target_Depth = as.numeric(Target_Depth),
    CTD_Depth = as.numeric(CTD_Depth),
    Nitrite = as.numeric(Nitrite),
    NH4 = as.numeric(NH4),
    
    # Use target depth when available
    Depth = if_else(
      !is.na(Target_Depth),
      Target_Depth,
      CTD_Depth
    ),
    
    # Change negative nutrient values to zero
    Nitrite = if_else(
      !is.na(Nitrite) & Nitrite < 0,
      0,
      Nitrite
    ),
    
    NH4 = if_else(
      !is.na(NH4) & NH4 < 0,
      0,
      NH4
    )
  ) %>%
  filter(
    Station %in% stations
  )

# ------------------------------------------------------------
# Average nitrite across casts
# PS2 nitrite is excluded
# ------------------------------------------------------------
nitrite_profiles <- nutrients %>%
  filter(
    Station != "PS2"
  ) %>%
  group_by(
    Station,
    Depth
  ) %>%
  summarise(
    n_casts = sum(!is.na(Nitrite)),
    Value = mean_or_na(Nitrite),
    .groups = "drop"
  ) %>%
  mutate(
    Variable = "Nitrite"
  )

# ------------------------------------------------------------
# Average ammonium across casts
# ------------------------------------------------------------
ammonium_profiles <- nutrients %>%
  group_by(
    Station,
    Depth
  ) %>%
  summarise(
    n_casts = sum(!is.na(NH4)),
    Value = mean_or_na(NH4),
    .groups = "drop"
  ) %>%
  mutate(
    Variable = "Ammonium"
  )

# ============================================================
# CLEAN PROFILE TABLES
# ============================================================

clean_profile <- function(profile_data) {
  
  profile_data %>%
    filter(
      Station %in% stations,
      is.finite(Depth),
      is.finite(Value)
    ) %>%
    mutate(
      Station = factor(
        Station,
        levels = stations
      )
    ) %>%
    arrange(
      Station,
      Depth
    )
}

oxygen_profiles <- clean_profile(oxygen_profiles)
chla_profiles <- clean_profile(chla_profiles)
nitrite_profiles <- clean_profile(nitrite_profiles)
ammonium_profiles <- clean_profile(ammonium_profiles)

# ============================================================
# FUNCTION TO CREATE BLACK SAMPLING POINTS
#
# The value at each metadata depth is interpolated from the
# averaged environmental profile. This allows a black point
# even when the exact metadata depth is not present in the
# environmental table.
# ============================================================

make_sampling_points <- function(
    profile_data,
    metadata_data,
    selected_stations,
    maximum_depth,
    conversion_factor = 1
) {
  
  if (length(selected_stations) == 0) {
    return(
      tibble(
        Station = factor(
          character(0),
          levels = stations
        ),
        Depth = numeric(0),
        Plot_value = numeric(0)
      )
    )
  }
  
  point_list <- lapply(
    selected_stations,
    function(stn) {
      
      station_profile <- profile_data %>%
        filter(
          as.character(Station) == stn,
          Depth >= 0,
          Depth <= maximum_depth,
          is.finite(Value)
        ) %>%
        arrange(Depth)
      
      station_depths <- metadata_data %>%
        filter(
          as.character(Station) == stn,
          Depth >= 0,
          Depth <= maximum_depth
        ) %>%
        distinct(Depth) %>%
        arrange(Depth)
      
      if (
        nrow(station_profile) < 2 ||
        nrow(station_depths) == 0
      ) {
        return(NULL)
      }
      
      # Only retain sampling depths within the measured range
      station_depths <- station_depths %>%
        filter(
          Depth >= min(station_profile$Depth),
          Depth <= max(station_profile$Depth)
        )
      
      if (nrow(station_depths) == 0) {
        return(NULL)
      }
      
      interpolated_values <- approx(
        x = station_profile$Depth,
        y = station_profile$Value,
        xout = station_depths$Depth,
        ties = mean,
        rule = 1
      )$y
      
      tibble(
        Station = stn,
        Depth = station_depths$Depth,
        Plot_value =
          interpolated_values * conversion_factor
      )
    }
  )
  
  bind_rows(point_list) %>%
    filter(
      is.finite(Plot_value)
    ) %>%
    mutate(
      Station = factor(
        Station,
        levels = stations
      )
    )
}

# ============================================================
# FUNCTION TO CREATE ONE DUAL-AXIS PROFILE ROW
#
# Upper-axis variable is drawn first.
# Lower-axis variable is drawn second so its line appears above
# the upper-axis line when they overlap.
#
# Black points are placed:
#   - On upper-axis variable by default
#   - On lower-axis variable for stations listed in
#     bottom_sample_stations
# ============================================================

make_dual_profile_row <- function(
    top_data,
    bottom_data,
    top_group,
    bottom_group,
    top_color,
    bottom_color,
    top_axis_title,
    bottom_axis_title,
    profile_depth_max,
    display_depth_max,
    sample_points = NULL,
    bottom_sample_stations = character(0)
) {
  
  # ----------------------------------------------------------
  # Filter before calculating x-axis ranges
  # ----------------------------------------------------------
  top_plot <- top_data %>%
    filter(
      Depth >= 0,
      Depth <= profile_depth_max
    )
  
  bottom_plot <- bottom_data %>%
    filter(
      Depth >= 0,
      Depth <= profile_depth_max
    )
  
  # ----------------------------------------------------------
  # Calculate shared maxima across all stations
  # ----------------------------------------------------------
  max_top <- max(
    top_plot$Value,
    na.rm = TRUE
  )
  
  max_bottom <- max(
    bottom_plot$Value,
    na.rm = TRUE
  )
  
  if (
    !is.finite(max_top) ||
    !is.finite(max_bottom) ||
    max_top <= 0 ||
    max_bottom <= 0
  ) {
    stop(
      "Cannot create ",
      plot_title,
      ": one variable has no positive values."
    )
  }
  
  # Plot coordinate uses the lower-axis scale
  axis_conversion <- max_bottom / max_top
  
  # ----------------------------------------------------------
  # Prepare upper-axis variable
  # ----------------------------------------------------------
  top_plot_data <- top_plot %>%
    transmute(
      Station,
      Depth,
      Group = top_group,
      Original_value = Value,
      Plot_value = Value * axis_conversion
    ) %>%
    mutate(
      Station = factor(
        Station,
        levels = stations
      )
    )
  
  # ----------------------------------------------------------
  # Prepare lower-axis variable
  # ----------------------------------------------------------
  bottom_plot_data <- bottom_plot %>%
    transmute(
      Station,
      Depth,
      Group = bottom_group,
      Original_value = Value,
      Plot_value = Value
    ) %>%
    mutate(
      Station = factor(
        Station,
        levels = stations
      )
    )
  
  # ----------------------------------------------------------
  # Create black sampling points
  # ----------------------------------------------------------
  highlight_points <- NULL
  
  if (!is.null(sample_points)) {
    
    # Stations receiving points on the upper-axis variable
    top_sample_stations <- setdiff(
      stations,
      bottom_sample_stations
    )
    
    top_highlights <- make_sampling_points(
      profile_data = top_plot,
      metadata_data = sample_points,
      selected_stations = top_sample_stations,
      maximum_depth = profile_depth_max,
      conversion_factor = axis_conversion
    )
    
    # Stations receiving points on the lower-axis variable
    bottom_highlights <- make_sampling_points(
      profile_data = bottom_plot,
      metadata_data = sample_points,
      selected_stations = bottom_sample_stations,
      maximum_depth = profile_depth_max,
      conversion_factor = 1
    )
    
    highlight_points <- bind_rows(
      top_highlights,
      bottom_highlights
    )
  }
  
  # ----------------------------------------------------------
  # Colors
  # ----------------------------------------------------------
  group_colors <- c(
    top_color,
    bottom_color
  )
  
  names(group_colors) <- c(
    top_group,
    bottom_group
  )
  
  # Give the maximum 5% additional room
  bottom_axis_max <- max_bottom * 1.05
  
  # ----------------------------------------------------------
  # Depth-axis breaks
  # ----------------------------------------------------------
  if (display_depth_max > 1000) {
    
    depth_breaks <- unique(
      c(
        seq(
          0,
          floor(display_depth_max / 1000) * 1000,
          by = 1000
        ),
        display_depth_max
      )
    )
    
  } else {
    
    depth_breaks <- seq(
      0,
      display_depth_max,
      by = 100
    )
  }
  
  # ----------------------------------------------------------
  # Build plot
  # ----------------------------------------------------------
  p <- ggplot() +
    
    # Upper-axis profile drawn first
    geom_path(
      data = top_plot_data,
      aes(
        x = Plot_value,
        y = Depth,
        color = Group,
        group = interaction(
          Station,
          Group
        )
      ),
      linewidth = 1
    ) +
    
    geom_point(
      data = top_plot_data,
      aes(
        x = Plot_value,
        y = Depth,
        color = Group
      ),
      size = 2
    ) +
    
    # Lower-axis profile drawn second
    geom_path(
      data = bottom_plot_data,
      aes(
        x = Plot_value,
        y = Depth,
        color = Group,
        group = interaction(
          Station,
          Group
        )
      ),
      linewidth = 1
    ) +
    
    geom_point(
      data = bottom_plot_data,
      aes(
        x = Plot_value,
        y = Depth,
        color = Group
      ),
      size = 2
    ) +
    
    scale_y_reverse(
      limits = c(
        display_depth_max,
        0
      ),
      breaks = depth_breaks,
      expand = expansion(
        mult = c(0.01, 0.01)
      )
    ) +
    
    scale_x_continuous(
      position = "bottom",
      
      # Lower axis
      name = bottom_axis_title,
      
      limits = c(
        0,
        bottom_axis_max
      ),
      
      breaks = scales::breaks_pretty(
        n = 5
      ),
      
      labels = scales::label_number(
        accuracy = 0.1
      ),
      
      expand = expansion(
        mult = c(0, 0)
      ),
      
      # Upper axis
      sec.axis = sec_axis(
        transform = ~ . / axis_conversion,
        
        name = top_axis_title,
        
        # Fewer breaks to avoid overlapping labels
        breaks = scales::breaks_pretty(
          n = 4
        ),
        
        # Oxygen and nitrite shown without decimals
        labels = scales::label_number(
          accuracy = 1
        )
      )
    ) +
    
    scale_color_manual(
      values = group_colors,
      breaks = c(
        top_group,
        bottom_group
      ),
      name = NULL
    ) +
    
    facet_wrap(
      ~ Station,
      nrow = 1,
      drop = FALSE
    ) +
    
    labs(
      y = "Depth (m)"
    ) +
    
    theme_classic(
      base_size = 20
    ) +
    
    theme(
      strip.background = element_rect(
        fill = "grey95",
        color = NA
      ),
      
      strip.text = element_text(
        face = "bold",
        size = 20
      ),
      
      # Lower-axis colors
      axis.title.x.bottom = element_text(
        face = "bold",
        color = bottom_color
      ),
      
      axis.text.x.bottom = element_text(
        color = bottom_color
      ),
      
      axis.ticks.x.bottom = element_line(
        color = bottom_color
      ),
      
      # Upper-axis colors
      axis.title.x.top = element_text(
        face = "bold",
        color = top_color
      ),
      
      axis.text.x.top = element_text(
        color = top_color
      ),
      
      axis.ticks.x.top = element_line(
        color = top_color
      ),
      
      axis.title.y = element_text(
        face = "bold"
      ),
      
      legend.position = "top",
      
      legend.text = element_text(
        size = 20
      ),
      
      panel.spacing = grid::unit(
        1.3,
        "lines"
      )
    )
  
  # ----------------------------------------------------------
  # Add black sampling points last
  # ----------------------------------------------------------
  if (
    !is.null(highlight_points) &&
    nrow(highlight_points) > 0
  ) {
    
    p <- p +
      geom_point(
        data = highlight_points,
        aes(
          x = Plot_value,
          y = Depth
        ),
        inherit.aes = FALSE,
        color = "black",
        fill = "black",
        shape = 21,
        size = 3.2,
        stroke = 0.8,
        show.legend = FALSE
      )
  }
  
  return(p)
}

# ============================================================
# FULL-DEPTH FIGURE: 0-4700 m
# ============================================================

# ------------------------------------------------------------
# Row 1: Oxygen + chlorophyll a
#
# Black points are placed on oxygen for all stations.
# ------------------------------------------------------------
oxygen_chla_full <- make_dual_profile_row(
  top_data = oxygen_profiles,
  bottom_data = chla_profiles,
  
  top_group = "Oxygen",
  bottom_group = "Chlorophyll a",
  
  top_color = "#0072B2",
  bottom_color = "#009E73",
  
  top_axis_title = expression(
    "Oxygen (" * mu * "mol kg"^{-1} * ")"
    ),
  
  bottom_axis_title =
    expression("Chlorophyll a (" * mu * "g L"^{-1} * ")"),
  

  
  profile_depth_max = 4700,
  display_depth_max = 4700,
  
  sample_points = sample_metadata,
  
  # No stations use Chl a for black points
  bottom_sample_stations = character(0)
)

# ------------------------------------------------------------
# Row 2: Nitrite + ammonium
#
# Black points:
#   PS1, PS3, PS5 = nitrite
#   PS2 = ammonium
# ------------------------------------------------------------
nutrients_full <- make_dual_profile_row(
  top_data = nitrite_profiles,
  bottom_data = ammonium_profiles,
  
  top_group = "Nitrite",
  bottom_group = "Ammonium",
  
  top_color = "darkblue",
  bottom_color = "#ED820E",
  
  top_axis_title = expression(
    "Nitrite, NO"[2]^"-" * " (" * mu * "M)"
  ),
  
  bottom_axis_title = expression(
    "Ammonium, NH"[4]^"+" * " (" * mu * "M)"
  ),
  

  
  profile_depth_max = 4700,
  display_depth_max = 4700,
  
  sample_points = sample_metadata,
  
  # PS2 has no valid nitrite profile
  bottom_sample_stations = "PS2"
)

# ------------------------------------------------------------
# Combine full-depth rows
# ------------------------------------------------------------
full_depth_figure <- ggarrange(
  oxygen_chla_full,
  nutrients_full,
  ncol = 1,
  nrow = 2,
  heights = c(1, 1),
  align = "v"
)

print(full_depth_figure)

# ============================================================
# UPPER-500-M FIGURE
#
# X-axis ranges and conversion factors are recalculated using
# only data from 0 to 500 m.
# ============================================================

# ------------------------------------------------------------
# Row 1: Oxygen + chlorophyll a
# ------------------------------------------------------------
oxygen_chla_upper500 <- make_dual_profile_row(
  top_data = oxygen_profiles,
  bottom_data = chla_profiles,
  
  top_group = "Oxygen",
  bottom_group = "Chlorophyll a",
  
  top_color = "#0072B2",
  bottom_color = "#009E73",
  
  top_axis_title = expression(
    "Oxygen (" * mu * "mol kg"^{-1} * ")"
    ),
  
  bottom_axis_title =
    expression("Chlorophyll a (" * mu * "g L"^{-1} * ")"),
  

  
  profile_depth_max = 500,
  display_depth_max = 500,
  
  sample_points = sample_metadata,
  
  bottom_sample_stations = character(0)
)

# ------------------------------------------------------------
# Row 2: Nitrite + ammonium
#
# Black points:
#   PS1, PS3, PS5 = nitrite
#   PS2 = ammonium
# ------------------------------------------------------------
nutrients_upper500 <- make_dual_profile_row(
  top_data = nitrite_profiles,
  bottom_data = ammonium_profiles,
  
  top_group = "Nitrite",
  bottom_group = "Ammonium",
  
  top_color = "darkblue",
  bottom_color = "#ED820E",
  
  top_axis_title = expression(
    "Nitrite, NO"[2]^"-" * " (" * mu * "M)"
  ),
  
  bottom_axis_title = expression(
    "Ammonium, NH"[4]^"+" * " (" * mu * "M)"
  ),
  

  
  profile_depth_max = 500,
  display_depth_max = 500,
  
  sample_points = sample_metadata,
  
  bottom_sample_stations = "PS2"
)

# ------------------------------------------------------------
# Combine upper-500-m rows
# ------------------------------------------------------------
upper500_figure <- ggarrange(
  oxygen_chla_upper500,
  nutrients_upper500,
  ncol = 1,
  nrow = 2,
  heights = c(1, 1),
  align = "v"
)

print(upper500_figure)

# ============================================================
# SAVE FULL-DEPTH FIGURE
# ============================================================

ggsave(
  filename =
    "environmental_profiles_full_depth_0_to_4700m.png",
  plot = full_depth_figure,
  width = 14,
  height = 13,
  dpi = 300,
  bg = "white"
)

grDevices::svg(
  filename =
    "environmental_profiles_full_depth_0_to_4700m.svg",
  width = 14,
  height = 13,
  bg = "white"
)

print(full_depth_figure)

grDevices::dev.off()

# ============================================================
# SAVE UPPER-500-M FIGURE
# ============================================================

ggsave(
  filename =
    "environmental_profiles_upper500m.png",
  plot = upper500_figure,
  width = 14,
  height = 13,
  dpi = 300,
  bg = "white"
)

grDevices::svg(
  filename =
    "environmental_profiles_upper500m.svg",
  width = 14,
  height = 13,
  bg = "white"
)

print(upper500_figure)

grDevices::dev.off()

# ============================================================
# SAVE AVERAGED ENVIRONMENTAL VALUES
# ============================================================

averaged_profile_values <- bind_rows(
  oxygen_profiles %>%
    select(
      Station,
      Depth,
      Variable,
      Value,
      n_casts
    ),
  
  chla_profiles %>%
    select(
      Station,
      Depth,
      Variable,
      Value,
      n_casts
    ),
  
  nitrite_profiles %>%
    select(
      Station,
      Depth,
      Variable,
      Value,
      n_casts
    ),
  
  ammonium_profiles %>%
    select(
      Station,
      Depth,
      Variable,
      Value,
      n_casts
    )
)

write_tsv(
  averaged_profile_values,
  "averaged_environmental_depth_profile_values.tsv"
)