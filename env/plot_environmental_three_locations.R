# Summer flounder | Daily environmental conditions (three-panel manuscript figure)
# REQUIRED FILES in the working directory:
#   det_env.rds 
#   master_receiver_environment_daily.csv
#   roms_ocean_grid.csv
# OPTIONAL existing ROMS caches (reduce downloads):
#   salinity_cell_day_cache_summary.csv
#   new_roms_values.csv
#   environmental_station_salinity_cache.csv (created by this script)
# Internet access is needed for uncached ROMS salinity.
# Output: figure_environment.pdf, environmental_daily.csv,
#         environmental_coverage.csv, environmental_station_salinity_cache.csv
# Set the working directory to the input folder before running.
# install.packages(c("dplyr", "lubridate", "sf", "ncdf4", "ggplot2", "patchwork"))

#--
# Create a local temporary directory
dir.create("C:/R_temp", recursive = TRUE, showWarnings = FALSE)

# Reset temporary directory environment variables
Sys.setenv(
  TMPDIR = "C:/R_temp",
  TMP = "C:/R_temp",
  TEMP = "C:/R_temp"
)

# Reset the NetCDF cookie file location
Sys.setenv(
  HTTP.COOKIEJAR = "C:/R_temp/cookies.txt"
)

options(timeout = 600)
#---

library(dplyr)
library(lubridate)
library(sf)
library(ncdf4)
library(ggplot2)
library(patchwork)

#wd
setwd("T:/! ! ! MANUSCRIPT FOLDER ! ! !/Active/summer flounder estuary to ocean (wunder)/revised_analysis/env")


# 1. Settings ---------------------------------------------------------------
study_start <- as.Date("2024-06-01")
study_end <- as.Date("2025-07-01")
photo_lat <- 39.5  # fixed latitude, representative of the southern NJ study area
roms_url <- "https://tds.marine.rutgers.edu/thredds/dodsC/roms/doppio/2017_da/avg/Averages_Best_Excluding_Day1"
station_cache <- "environmental_station_salinity_cache.csv"
labels <- c("Estuary", "Ocean (20 m)", "Ocean (45 m)")
stations <- tibble(
  station_meta = c("OCEAN WIND 1 LEASE 01", "ATLANTIC SHORES OFFSHORE WIND BIGHT 01"),
  location = labels[2:3]
)
calendar <- tibble(env_date = seq(study_start, study_end, by = "day"))
Sys.setenv(TZ = "UTC")
options(timeout = 600)
sf::sf_use_s2(TRUE)

# 2. Supporting functions ---------------------------------------------------
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
mean_valid <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
parse_utc <- function(x) {
  if (inherits(x, "POSIXt")) return(as.POSIXct(x, tz = "UTC"))
  if (is.numeric(x)) return(as.POSIXct(x, origin = "1970-01-01", tz = "UTC"))
  lubridate::ymd_hms(as.character(x), tz = "UTC", quiet = TRUE, truncated = 3)
}
ctmatch <- function(x) grepl("(^|[^A-Z0-9])CT008([^0-9]|$)", toupper(coalesce(as.character(x), "")), perl = TRUE)
read_input <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path, call. = FALSE)
  as_tibble(read.csv(path, stringsAsFactors = FALSE))
}
# Equal-weight available hours, after deduplicating timestamp/value pairs.
# Same estuarine reference procedure as the cross-shore analysis.
reference_daily <- function(d, column, habitat_only = FALSE, lower, upper) {
  if (habitat_only) d <- filter(d, habitat == "estuary")
  d %>%
    transmute(env_date, timestamp, value = num(.data[[column]])) %>%
    filter(is.finite(value), between(value, lower, upper)) %>%
    distinct() %>%
    group_by(env_date, timestamp) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    mutate(hour = hour(timestamp)) %>%
    group_by(env_date, hour) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    group_by(env_date) %>%
    summarise(value = mean(value), hours = n(), .groups = "drop")
}
photoperiod_hours <- function(date, latitude) {
  gamma <- 2*pi/365*(yday(date)-1)
  dec <- 0.006918-0.399912*cos(gamma)+0.070257*sin(gamma)-
    0.006758*cos(2*gamma)+0.000907*sin(2*gamma)-
    0.002697*cos(3*gamma)+0.00148*sin(3*gamma)
  phi <- latitude*pi/180
  24/pi*acos(pmax(-1,pmin(1,(cos(90.833*pi/180)-sin(phi)*sin(dec))/(cos(phi)*cos(dec)))))
}

# Fetch a continuous series at ONE fixed wet ROMS grid cell (deepest s_rho).
# Time samples are averaged by UTC date. The time dimension and coordinates are
# verified before extraction; no spatial or temporal interpolation is used.
fetch_station_roms <- function(cell, dates, variable = "salt") {
  if (!length(dates)) return(tibble(env_date = as.Date(character()), value = numeric()))
  nc <- ncdf4::nc_open(roms_url, readunlim = FALSE)
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  dn <- vapply(nc$var[[variable]]$dim, function(x) x$name, character(1))
  time_axis <- intersect(c("time", "ocean_time"), dn)
  stopifnot(length(time_axis) == 1L, length(dn) == 4L,
            all(c("xi_rho", "eta_rho", "s_rho") %in% dn))
  x <- as.integer(cell$xi); y <- as.integer(cell$eta)
  lon <- ncdf4::ncvar_get(nc, "lon_rho", start = c(x,y), count = c(1L,1L))
  lat <- ncdf4::ncvar_get(nc, "lat_rho", start = c(x,y), count = c(1L,1L))
  wet <- ncdf4::ncvar_get(nc, "mask_rho", start = c(x,y), count = c(1L,1L))
  stopifnot(wet == 1, abs(lon-cell$glon) < 1e-6, abs(lat-cell$glat) < 1e-6)
  bottom <- which.min(ncdf4::ncvar_get(nc, "s_rho"))
  u <- ncdf4::ncatt_get(nc, time_axis, "units")$value
  unit <- sub(" since .*", "", u)
  origin <- sub("^.* since ", "", u)
  origin <- gsub("T", " ", sub(" UTC$", "", sub("Z$", "", origin)), fixed = TRUE)
  mult <- c(seconds=1, minutes=60, hours=3600, days=86400)[unit]
  stopifnot(length(mult) == 1L, is.finite(mult))
  times <- as.POSIXct(origin, tz="UTC") + ncdf4::ncvar_get(nc, time_axis)*mult
  utc_dates <- as.Date(times, tz="UTC")
  ti <- which(utc_dates %in% dates)
  if (!length(ti)) return(tibble(env_date=as.Date(character()),value=numeric()))
  # One contiguous time slab, rather than a separate web request for each day.
  lo <- min(ti); hi <- max(ti)
  st <- setNames(rep(1L,4L),dn); ct <- st
  st[c("xi_rho","eta_rho","s_rho",time_axis)] <- c(x,y,bottom,lo)
  ct[time_axis] <- hi-lo+1L
  vals <- NULL
  for (attempt in 1:3) {
    vals <- tryCatch(as.numeric(ncdf4::ncvar_get(nc,variable,start=unname(st),count=unname(ct))),
                     error=function(e) {message(conditionMessage(e)); NULL})
    if (!is.null(vals) && length(vals)==hi-lo+1L) break
    Sys.sleep(2*attempt)
  }
  if (is.null(vals) || length(vals)!=hi-lo+1L) stop("Incomplete ROMS extraction.")
  bounds <- if (variable == "salt") c(0,45) else c(-2,35)
  vals[!is.finite(vals) | vals < bounds[1] | vals > bounds[2]] <- NA_real_
  tibble(env_date = utc_dates[lo:hi], value = vals) %>%
    filter(env_date %in% dates) %>%
    group_by(env_date) %>% summarise(value=mean_valid(value), .groups="drop")
}

# 3. Daily estuary temperature and salinity from det_env ---------------------
raw_file <- if (file.exists("det_env.rds")) "det_env.rds" else "det_env(1).rds"
if (!file.exists(raw_file)) stop("Missing det_env.rds (or det_env(1).rds).")
raw <- as_tibble(readRDS(raw_file))
stopifnot(all(c("datetimestamp", "temp.x", "sal.x", "spatial") %in% names(raw)))
ct_fields <- intersect(c("detectedBy","station","collectionCode","unqDetecID","localArea"),names(raw))
if (length(ct_fields)) raw <- raw %>% filter(!if_any(all_of(ct_fields),ctmatch))
env <- raw %>% transmute(timestamp=parse_utc(datetimestamp),
                         env_date=as.Date(timestamp,tz="UTC"),
                         habitat=tolower(trimws(as.character(spatial))),
                         temp.x, sal.x) %>%
  filter(!is.na(timestamp),between(env_date,.env$study_start,.env$study_end))
rm(raw)
# temp.x is the common estuarine reference attached to the telemetry records;
# sal.x uses estuary-classified records, as in the final cross-shore analysis.
estuary_temp <- reference_daily(env,"temp.x",FALSE,-2,40) %>%
  rename(estuary_temperature=value,estuary_temperature_hours=hours)
estuary_sal <- reference_daily(env,"sal.x",TRUE,0,45) %>%
  rename(estuary_salinity=value,estuary_salinity_hours=hours)
rm(env)

# 4. Measured ocean temperature, combining successive receiver deployments ---
receiver <- read_input("master_receiver_environment_daily.csv") %>%
  mutate(station_meta = toupper(trimws(as.character(station_meta))),
         env_date = as.Date(env_date),
         receiver_bottom_temperature = num(receiver_bottom_temperature),
         n_TEMP = num(n_TEMP)) %>%
  inner_join(stations, by = "station_meta") %>%
  filter(between(env_date, .env$study_start, .env$study_end))
stopifnot(all(stations$station_meta %in% receiver$station_meta))

# Each deployment contributes one coordinate pair, rather than weighting by
# the number of days it was deployed. These fixed coordinates locate ROMS cells.
station_coordinates <- receiver %>%
  distinct(station_meta, location, deployment_id, lat_meta, lon_meta) %>%
  filter(is.finite(lat_meta), is.finite(lon_meta)) %>%
  group_by(station_meta, location) %>%
  summarise(latitude = mean(lat_meta), longitude = mean(lon_meta),
            .groups = "drop")
stopifnot(nrow(station_coordinates) == nrow(stations))

receiver_valid <- receiver %>%
  filter(is.finite(receiver_bottom_temperature),
         between(receiver_bottom_temperature, -2, 35)) %>%
  distinct(station_meta, location, deployment_id, env_date,
           receiver_bottom_temperature, n_TEMP)
stopifnot(!anyDuplicated(receiver_valid[c("deployment_id", "env_date")]),
          all(stations$station_meta %in% receiver_valid$station_meta))

# If two deployments overlap on one UTC day, weight their means by sample count.
ocean_temp <- receiver_valid %>%
  group_by(location, env_date) %>%
  summarise(temperature = if (all(is.finite(n_TEMP) & n_TEMP > 0))
    weighted.mean(receiver_bottom_temperature, n_TEMP) else mean(receiver_bottom_temperature),
    .groups = "drop")

print(receiver %>% group_by(station_meta, receiver_key, deployment_id) %>%
  summarise(first_date = min(env_date), last_date = max(env_date),
            valid_days = n_distinct(env_date[is.finite(receiver_bottom_temperature)]),
            .groups = "drop"), n = Inf)

# 5. Daily bottom salinity at the nearest eligible ROMS grid cell ------------
grid <- read_input("roms_ocean_grid.csv") %>%
  filter(is.finite(glon), is.finite(glat), roms_bottom_depth > 0)
grid_sf <- st_as_sf(grid, coords = c("glon", "glat"), crs = 4326, remove = FALSE)
station_sf <- st_as_sf(station_coordinates, coords = c("longitude", "latitude"),
                       crs = 4326, remove = FALSE)
nearest <- st_nearest_feature(station_sf, grid_sf)
station_cells <- bind_cols(station_coordinates, grid[nearest, ]) %>%
  mutate(distance_km = as.numeric(st_distance(station_sf, grid_sf[nearest, ],
                                               by_element = TRUE))/1000)
stopifnot(all(station_cells$distance_km <= 15))
print(station_cells, width = Inf)

# Reuse original cell-day caches where available; save a separate station cache
# so later figure edits do not require new ROMS downloads.
empty_cache <- tibble(roms_xi = integer(), roms_eta = integer(),
                      env_date = as.Date(character()), roms_bottom_salinity = numeric())
read_salt_cache <- function(path) {
  if (!file.exists(path)) return(empty_cache)
  x <- read_input(path)
  if ("var" %in% names(x)) {
    x <- x %>% filter(var == "salt") %>% rename(roms_bottom_salinity = value)
  }
  if (identical(path, station_cache)) {
    stopifnot(all(x$roms_url == roms_url))
    check <- x %>% inner_join(station_cells %>% distinct(xi, eta, glon, glat),
                             by = c("roms_xi" = "xi", "roms_eta" = "eta"))
    stopifnot(all(abs(check$roms_longitude - check$glon) < 1e-6),
              all(abs(check$roms_latitude - check$glat) < 1e-6))
  }
  x %>% transmute(roms_xi = as.integer(roms_xi), roms_eta = as.integer(roms_eta),
                  env_date = as.Date(env_date),
                  roms_bottom_salinity = num(roms_bottom_salinity)) %>%
    filter(is.finite(roms_bottom_salinity), between(roms_bottom_salinity, 0, 45),
           between(env_date, .env$study_start, .env$study_end))
}
keys <- c("roms_xi", "roms_eta", "env_date")
salt_cache <- bind_rows(read_salt_cache("salinity_cell_day_cache_summary.csv"),
                        read_salt_cache("new_roms_values.csv"),
                        read_salt_cache(station_cache)) %>%
  semi_join(station_cells, by = c("roms_xi" = "xi", "roms_eta" = "eta")) %>%
  group_by(across(all_of(keys))) %>%
  summarise(spread = max(roms_bottom_salinity) - min(roms_bottom_salinity),
            roms_bottom_salinity = mean(roms_bottom_salinity), .groups = "drop")
stopifnot(all(salt_cache$spread <= 1e-6))
salt_cache <- select(salt_cache, -spread)

for (i in seq_len(nrow(station_cells))) {
  cell <- station_cells[i, ]
  cached <- salt_cache %>% filter(roms_xi == cell$xi, roms_eta == cell$eta)
  missing_dates <- anti_join(calendar, cached, by = "env_date")$env_date
  if (length(missing_dates)) {
    message("Downloading ", length(missing_dates), " salinity days for ", cell$station_meta)
    downloaded <- fetch_station_roms(cell, missing_dates, "salt") %>%
      filter(is.finite(value)) %>%
      transmute(roms_xi = as.integer(cell$xi), roms_eta = as.integer(cell$eta),
                env_date, roms_bottom_salinity = value)
    salt_cache <- bind_rows(salt_cache, downloaded)
  }
  # Save after each station; original caches are never modified.
  write.csv(salt_cache %>%
    left_join(station_cells %>% distinct(xi, eta, glon, glat),
              by = c("roms_xi" = "xi", "roms_eta" = "eta")) %>%
    rename(roms_longitude = glon, roms_latitude = glat) %>%
    mutate(roms_url = .env$roms_url), station_cache, row.names = FALSE)
}
stopifnot(!anyDuplicated(salt_cache[keys]))
ocean_sal <- station_cells %>% select(location, xi, eta) %>%
  inner_join(salt_cache, by = c("xi" = "roms_xi", "eta" = "roms_eta")) %>%
  transmute(location, env_date, salinity = roms_bottom_salinity)

# 6. Assemble all daily series (one row per date and location) ---------------
temperature <- bind_rows(
  estuary_temp %>% transmute(location = "Estuary", env_date, temperature = estuary_temperature),
  ocean_temp)
salinity <- bind_rows(
  estuary_sal %>% transmute(location = "Estuary", env_date, salinity = estuary_salinity),
  ocean_sal)
environment_daily <- bind_rows(lapply(labels, function(x) mutate(calendar, location = x))) %>%
  left_join(temperature, by = c("env_date", "location")) %>%
  left_join(salinity, by = c("env_date", "location")) %>%
  mutate(location = factor(location, levels = labels),
         photoperiod = photoperiod_hours(env_date, photo_lat)) %>%
  arrange(location, env_date)
stopifnot(nrow(environment_daily) == nrow(calendar)*length(labels))
environment_coverage <- environment_daily %>% group_by(location) %>%
  summarise(temperature_days = sum(is.finite(temperature)),
            temperature_missing = sum(!is.finite(temperature)),
            salinity_days = sum(is.finite(salinity)),
            salinity_missing = sum(!is.finite(salinity)), .groups = "drop")
print(environment_coverage, width = Inf)
write.csv(environment_daily, "environmental_daily.csv", row.names = FALSE)
write.csv(environment_coverage, "environmental_coverage.csv", row.names = FALSE)
if (any(environment_coverage$salinity_days[environment_coverage$location != "Estuary"] == 0))
  stop("No ROMS salinity at one or more offshore stations. Inspect the cache and archive.")
if (any(environment_coverage$salinity_missing[environment_coverage$location != "Estuary"] > 0))
  warning("Incomplete ocean salinity coverage; missing dates are not interpolated.")

# 7. Three-panel manuscript figure ------------------------------------------
# Split line segments at missing days. Plot isolated valid days as small points.
series_rows <- function(variable) {
  environment_daily %>% group_by(location) %>% arrange(env_date, .by_group = TRUE) %>%
    mutate(value = .data[[variable]], segment = cumsum(!is.finite(value))) %>%
    filter(is.finite(value)) %>% group_by(location, segment) %>%
    mutate(segment_days = n()) %>% ungroup()
}
temperature_lines <- series_rows("temperature")
salinity_lines <- series_rows("salinity")
photo_lines <- calendar %>% mutate(photoperiod = photoperiod_hours(env_date, photo_lat))

sal_col <- setNames(c("#FFD580", "orange", "#993300"), labels)
temp_col <- setNames(c("#42CFF5", "#287EB5", "#080D29"), labels)
date_ticks <- seq(study_start, study_end, by = "3 months")
xscale <- function() scale_x_date(limits = c(study_start, study_end),
  breaks = date_ticks, date_labels = "%b\n%Y", expand = expansion(mult = c(.015,.025)))
fig_theme <- theme_classic(base_size = 12, base_family = "sans") +
  theme(axis.title = element_text(size = 12, colour = "black"),
        axis.text = element_text(size = 12, colour = "black"),
        axis.line = element_line(linewidth = .35),
        axis.ticks = element_line(linewidth = .35),
        legend.position = "top", legend.title = element_blank(),
        legend.text = element_text(size = 12),
        legend.key.width = grid::unit(10, "pt"),
        legend.spacing.x = grid::unit(2, "pt"),
        legend.margin = margin(0,0,0,0),
        legend.box.margin = margin(0,0,0,0),
        plot.tag = element_text(size = 12, face = "bold"),
        plot.margin = margin(3,8,2,4))
no_x <- theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
              axis.ticks.x = element_blank())

plot_environment <- function(d, colours, ylab) {
  ggplot(d, aes(env_date, value, colour = location,
                group = interaction(location, segment))) +
    geom_line(linewidth = .65) +
    geom_point(data = filter(d, segment_days == 1), size = .9, show.legend = FALSE) +
    scale_colour_manual(values = colours, breaks = labels, drop = FALSE) +
    guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
    xscale() + labs(x = NULL, y = ylab) + fig_theme + no_x
}
plot_temp <- plot_environment(temperature_lines, temp_col, "Temperature (°C)")
plot_sal <- plot_environment(salinity_lines, sal_col, "Salinity (ppt)")
plot_photo <- ggplot(photo_lines, aes(env_date, photoperiod)) +
  geom_line(colour = "black", linewidth = .75) + xscale() +
  scale_y_continuous(breaks = c(10,12,15)) +
  labs(x = "Date", y = "Day length (h)") + fig_theme

figure_environment <- wrap_plots(plot_temp, plot_sal, plot_photo,
  ncol = 1, heights = c(1.15,1.15,.85), guides = "keep") +
  plot_annotation(tag_levels = "A")

# 8. Export vector PDF -------------------------------------------------------
ggsave("figure_environment.pdf", plot = figure_environment,
       device = if (capabilities("cairo")) grDevices::cairo_pdf else "pdf",
       width = 4.25, height = 6, units = "in", bg = "white")
