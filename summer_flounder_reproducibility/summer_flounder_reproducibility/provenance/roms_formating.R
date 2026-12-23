#Extract ROMS Doppio Real-Time Operational PSAS Forecast System (2017–present) best-estimate archive 
#Fisheries Research: SF manunscript
#dlm: 11/24/2026
#---------------

#wd
setwd("T:/! ! ! MANUSCRIPT FOLDER ! ! !/Active/summer flounder estuary to ocean (wunder)/revised_analysis/glmms/raw_data")

#packages
library(ncdf4)
library(dplyr)


# 1. Read lon, lat, h, mask from your first .dods file
raw_grid <- readBin("Averages_Offset_12.0hr.dods", what = "raw", n = file.size("Averages_Offset_12.0hr.dods"))
con_grid <- rawConnection(raw_grid[which(raw_grid == as.raw(0)):length(raw_grid)], open = "rb")

read_dods_2d <- function(con, n_eta = 106, n_xi = 242) {
  hdr  <- readBin(con, what = "integer", n = 2, size = 4, endian = "big")
  vals <- readBin(con, what = "numeric", n = n_eta * n_xi, size = 8, endian = "big")
  matrix(vals, nrow = n_eta, ncol = n_xi, byrow = TRUE)
}

lon  <- read_dods_2d(con_grid, 106, 242)
lat  <- read_dods_2d(con_grid, 106, 242)
h    <- read_dods_2d(con_grid, 106, 242)
mask <- read_dods_2d(con_grid, 106, 242)
close(con_grid)

# 2. Read ONLY temp [time=366, s_rho=1, eta=23, xi=28] from your new temp_nj_2025.dods file
raw_temp <- readBin("temp_nj_2025.dods", what = "raw", n = file.size("temp_nj_2025.dods"))
con_temp <- rawConnection(raw_temp[which(raw_temp == as.raw(0)):length(raw_temp)], open = "rb")

t_hdr  <- readBin(con_temp, what = "integer", n = 2, size = 4, endian = "big")
n_time <- 366; n_eta <- 23; n_xi <- 28
t_vals <- readBin(con_temp, what = "numeric", n = n_time * n_eta * n_xi, size = 4, endian = "big")
close(con_temp)

# Replace ROMS missing fill values (> 1e10) with NA and reshape to [xi=28, eta=23, time=366]
t_vals[abs(t_vals) > 1e10] <- NA_real_
temp <- array(t_vals, dim = c(n_xi, n_eta, n_time))

# 3. Subset 2D grids to match your exact OPeNDAP slice (0-based 71:93 -> R 72:94, 0-based 69:96 -> R 70:97)
sub_lat  <- t(lat[72:94, 70:97])
sub_lon  <- t(lon[72:94, 70:97])
sub_h    <- t(h[72:94, 70:97])
sub_mask <- t(mask[72:94, 70:97])

dates <- seq(as.Date("2024-12-31"), by = "day", length.out = n_time)

# 4. Filter to the 166 NJ shelf ocean cells (< 40m depth) and strictly 2025 dates
valid_cells <- which(
  sub_lat >= 38.8 & sub_lat <= 40.5 &
    sub_lon >= -75.0 & sub_lon <= -73.8 &
    sub_h < 40.0 &
    sub_mask == 1,
  arr.ind = TRUE
)

nj_bottom_2025 <- bind_rows(lapply(seq_len(nrow(valid_cells)), function(i) {
  r <- valid_cells[i, 1]
  c <- valid_cells[i, 2]
  data.frame(
    date          = dates,
    lat           = sub_lat[r, c],
    lon           = sub_lon[r, c],
    depth_m       = sub_h[r, c],
    bottom_temp_c = temp[r, c, ]
  )
})) %>%
  filter(.data$date >= as.Date("2025-01-01") & .data$date <= as.Date("2025-12-31"))

# 5. Export final CSV
write.csv(nj_bottom_2025, "doppio_nj_bottom_temp_2025_lt40m.csv", row.names = FALSE)
print(paste("Success! Saved", nrow(nj_bottom_2025), "rows to doppio_nj_bottom_temp_2025_lt40m.csv"))
head(nj_bottom_2025)
summary(nj_bottom_2025)


#---
#spatial plot check
library(tigris)
library(sf)
library(MBA)
library(ggplot2)
library(dplyr)

# Cache Census shapefiles locally so it only downloads once
options(tigris_use_cache = TRUE)

# 1. Fetch high-resolution NJ (and neighboring DE/NY) shoreline polygons (cb = FALSE = full detail)
coast_sf <- states(cb = FALSE, year = 2023) %>%
  filter(STUSPS %in% c("NJ", "DE", "NY")) %>%
  st_transform(4326) # Match WGS84 lat/lon coordinates

# 2. Compute 2025 monthly mean bottom temperature per grid cell
monthly_cells <- nj_bottom_2025 %>%
  mutate(
    month_num  = as.integer(format(date, "%m")),
    month_name = factor(month.abb[month_num], levels = month.abb)
  ) %>%
  group_by(month_name, lat, lon) %>%
  summarise(mean_temp_c = mean(bottom_temp_c, na.rm = TRUE), .groups = "drop")

# 3. Smooth each month separately onto a fine 150 x 150 grid
smooth_monthly <- monthly_cells %>%
  group_by(month_name) %>%
  group_modify(~ {
    surf <- mba.surf(.x[, c("lon", "lat", "mean_temp_c")], no.X = 150, no.Y = 150, extend = FALSE)$xyz.est
    expand.grid(lon = surf$x, lat = surf$y) %>%
      mutate(mean_temp_c = as.vector(surf$z)) %>%
      filter(!is.na(mean_temp_c))
  }) %>%
  ungroup()

# 4. Plot 12-month heatmap with high-res TIGER/Line shoreline
ggplot() +
  geom_raster(
    data = smooth_monthly,
    aes(x = lon, y = lat, fill = mean_temp_c),
    interpolate = TRUE
  ) +
  geom_contour(
    data = smooth_monthly,
    aes(x = lon, y = lat, z = mean_temp_c),
    color = "white", alpha = 0.35, linewidth = 0.2, bins = 5
  ) +
  geom_sf(
    data = coast_sf,
    fill = "gray88", color = "gray25", linewidth = 0.25
  ) +
  facet_wrap(~ month_name, ncol = 4) +
  scale_fill_viridis_c(option = "plasma", name = "Bottom\nTemp (°C)") +
  coord_sf(
    xlim = c(-75.1, -73.7),
    ylim = c(38.75, 40.55),
    expand = FALSE
  ) +
  labs(
    title = "2025 Monthly Mean Bottom Temperature — NJ Shelf (< 40 m)",
    subtitle = "B-Spline Smoothed from ROMS Doppio Daily Best Estimate",
    x = "Longitude (°W)",
    y = "Latitude (°N)"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(face = "bold", size = 10),
    axis.text = element_text(size = 7),
    panel.spacing = unit(0.6, "lines")
  )


#-------------------------------------------------------------------------------
#Calcualting daily temperature values at the 20m contour line outside of each inlet
library(dplyr)
library(MBA)
library(geosphere)

#wd
setwd("T:/! ! ! MANUSCRIPT FOLDER ! ! !/Active/summer flounder estuary to ocean (wunder)/revised_analysis/glmms/raw_data")

# 1. Load your inlet coordinates CSV
inlets <- read.csv("inlets.csv")

# 2. Extract the 20m bathymetry contour from your Doppio grid cells
grid_cells <- nj_bottom_2025 %>%
  distinct(lat, lon, depth_m)

# Interpolate bathymetry onto a fine grid and extract the exact 20m contour line
bathy_surf <- mba.surf(grid_cells[, c("lon", "lat", "depth_m")], no.X = 300, no.Y = 300, extend = FALSE)$xyz.est
c20_list   <- contourLines(x = bathy_surf$x, y = bathy_surf$y, z = bathy_surf$z, levels = 20)

# Combine contour segments into a single data frame of 20m isobath coordinates
contour_20m <- bind_rows(lapply(c20_list, function(seg) {
  data.frame(contour_lon = seg$x, contour_lat = seg$y)
}))

# 3. For each inlet, find the closest 20m contour point directly offshore
inlet_20m_targets <- bind_rows(lapply(seq_len(nrow(inlets)), function(i) {
  inlet_lat <- inlets$lat[i]
  inlet_lon <- inlets$lon[i]
  
  # Restrict to 20m contour points seaward (east) of the inlet
  offshore <- contour_20m[contour_20m$contour_lon > inlet_lon, ]
  
  # Calculate great-circle distance (meters) and pick the nearest cross-shelf point
  dists <- distHaversine(c(inlet_lon, inlet_lat), cbind(offshore$contour_lon, offshore$contour_lat))
  best_idx <- which.min(dists)
  
  data.frame(
    inlet_name       = inlets$inlet_name[i],
    inlet_lat        = inlet_lat,
    inlet_lon        = inlet_lon,
    target_lat       = offshore$contour_lat[best_idx],
    target_lon       = offshore$contour_lon[best_idx],
    dist_offshore_km = round(dists[best_idx] / 1000, 2)
  )
}))

# Verify target coordinates
print(head(inlet_20m_targets, 10))


# Print target coordinates so you can verify each inlet's 20m offshore point
print(inlet_20m_targets)

# 4. Filter nj_bottom_2025 to Jan 1 – Jul 01, 2025 and interpolate daily bottom temp onto the 20m targets
jan_jun_data <- nj_bottom_2025 %>%
  filter(date >= as.Date("2025-01-01") & date <= as.Date("2025-07-01"))

target_coords <- as.matrix(inlet_20m_targets[, c("target_lon", "target_lat")])

daily_inlet_20m <- jan_jun_data %>%
  group_by(date) %>%
  group_modify(~ {
    pts <- mba.points(
      xyz = as.matrix(.x[, c("lon", "lat", "bottom_temp_c")]),
      xy.est = target_coords
    )$xyz.est
    
    inlet_20m_targets %>%
      mutate(bottom_temp_20m_c = pts[, 3])
  }) %>%
  ungroup()

# 5. Export final dataset to CSV
write.csv(daily_inlet_20m, "20m_bottom_temp_2025.csv", row.names = FALSE)
print(paste("Saved", nrow(daily_inlet_20m), "rows to nj_inlets_20m_bottom_temp_2025_jan_jun_2025.csv"))
head(daily_inlet_20m)


#---
#spatial plot check
library(ggplot2)
library(dplyr)
library(maps)

# 1. Load NJ coastline outline
nj_map <- map_data("state", region = "new jersey")

# 2. Plot inlets, 20m contour line, and cross-shelf connection segments
ggplot() +
  # NJ landmass
  geom_polygon(
    data = nj_map,
    aes(x = long, y = lat, group = group),
    fill = "gray88", color = "gray30", linewidth = 0.4
  ) +
  # 20m isobath contour line from Doppio
  geom_path(
    data = contour_20m,
    aes(x = contour_lon, y = contour_lat),
    color = "steelblue", linewidth = 0.8
  ) +
  # Dashed line connecting each inlet to its matched 20m contour point
  geom_segment(
    data = inlet_20m_targets,
    aes(x = inlet_lon, y = inlet_lat, xend = target_lon, yend = target_lat),
    linetype = "dashed", color = "gray40", linewidth = 0.4
  ) +
  # Inlet locations (black dots)
  geom_point(
    data = inlet_20m_targets,
    aes(x = inlet_lon, y = inlet_lat, shape = "Inlet"),
    color = "black", size = 2.5
  ) +
  # Matched 20m contour target points (red triangles)
  geom_point(
    data = inlet_20m_targets,
    aes(x = target_lon, y = target_lat, shape = "20m Target"),
    color = "red", size = 2.8
  ) +
  scale_shape_manual(
    name = "Location",
    values = c("Inlet" = 16, "20m Target" = 17)
  ) +
  coord_fixed(ratio = 1.3, xlim = c(-75.1, -73.7), ylim = c(38.75, 40.55)) +
  labs(
    title = "Verification of NJ Inlets & Offshore 20 m Contour Targets",
    subtitle = "Blue line = Doppio 20 m isobath | Dashed lines = cross-shelf projection",
    x = "Longitude (°W)",
    y = "Latitude (°N)"
  ) +
  theme_minimal()


#---
#temperature check by point / inlet

library(ggplot2)
library(dplyr)

# 1. Order inlets North to South
plot_data <- daily_inlet_20m %>%
  mutate(inlet_name = reorder(inlet_name, -inlet_lat))

# 2. Create a duplicate background dataset without the faceting variable
# so all inlets appear as a faint gray envelope in every panel
bg_data <- plot_data %>%
  select(date, bottom_temp_20m_c, inlet_group = inlet_name)

# 3. Plot faceted small multiples
ggplot() +
  # Faint gray background lines for all other inlets
  geom_line(
    data = bg_data,
    aes(x = date, y = bottom_temp_20m_c, group = inlet_group),
    color = "gray80", linewidth = 0.4, alpha = 0.7
  ) +
  # Bold colored line for the focal inlet in each panel
  geom_line(
    data = plot_data,
    aes(x = date, y = bottom_temp_20m_c, color = inlet_lat),
    linewidth = 1
  ) +
  facet_wrap(~ inlet_name, ncol = 3) +
  scale_color_viridis_c(
    option = "plasma",
    name = "Latitude (°N)",
    breaks = c(39.0, 39.5, 40.0),
    guide = guide_colorbar(barwidth = 12, barheight = 0.5)
  ) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b") +
  labs(
    title = "Daily 20 m Bottom Temperature by NJ Inlet",
    subtitle = "Colored line = focal inlet | Gray lines = all other NJ inlets for comparison",
    x = "Date (2025)",
    y = "Bottom Temperature (°C)"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(face = "bold", size = 9),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

