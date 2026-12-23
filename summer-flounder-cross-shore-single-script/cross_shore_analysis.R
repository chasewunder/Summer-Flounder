# Summer flounder | cross_shore_analysis.R
# Set the working directory to the folder containing the input files, then run:
# source("cross_shore_analysis.R")
# Results remain in memory; run export_manuscript_pdfs() explicitly to save PDFs.
# See README.md for inputs
# Install packages once if needed:
# install.packages(c("dplyr", "lubridate", "sf", "ncdf4", "data.table",
#                    "mgcv", "nlme", "ggplot2", "patchwork"))

# ===========================================================================
# PART A — DATA PREPARATION AND QUALITY CONTROL
# ===========================================================================
# Estuarine fish-days use measured salinity from det_env$sal.x (daily reference).
# Ocean fish-days use Doppio bottom salinity.
# Exclude all fish classified 3 (overwinters) for either migration event.

# Required flat inputs: det_env.rds, shoreline_2.shp
# and .shx/.dbf/.prj, ocean_mask_used.gpkg, roms_ocean_grid.csv,
# master_receiver_environment_daily.csv, doppio_forecast_daily.csv,
# salinity_cell_day_cache_summary.csv, thermal_connectivity_model_ready.csv.
# Set the R working directory to the folder containing these inputs.
# Preparation for thermal and expanded additive GAMs.

#-------------------------------------------------------------------------------
#working directory (change to download data folder)
setwd("T:/! ! ! MANUSCRIPT FOLDER ! ! !/Active/summer flounder estuary to ocean (wunder)/revised_analysis/gamms/data_output/summer-flounder-cross-shore-single-script/summer-flounder-cross-shore-single-script/data_input")


# 0. Packages and settings -------------------------------------------------
# Install once if needed:
# install.packages(c("dplyr", "lubridate", "sf", "ncdf4"))
library(lubridate)
library(sf)
library(ncdf4)
library(dplyr)

final_preparation_complete <- FALSE
data_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
allow_roms_download <- TRUE  # Only request missing required cell-days.
cache_roms <- FALSE          # Read existing caches; do not write new ones.
Sys.setenv(TZ = "UTC")
options(timeout = 600)
sf::sf_use_s2(TRUE)

# Supporting functions ----------------------------------------------------
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
clean <- function(x) coalesce(trimws(as.character(x)), '')
ctmatch <- function(x) grepl('(^|[^A-Z0-9])CT008([^0-9]|$)', toupper(clean(x)), perl=TRUE)
time_utc <- function(x) {
  if (inherits(x,'POSIXt')) return(x)
  if (is.numeric(x) || (isTRUE(epoch) && is.character(x))) return(as.POSIXct(as.numeric(x), origin='1970-01-01', tz='UTC'))
  lubridate::ymd_hms(as.character(x), tz='UTC', quiet=TRUE, truncated=3)
}

spatial_qc <- function(d) {
  d %>% filter(!shoreline_outside_extent, !habitat_side_conflict, grid_accepted,
               is.finite(signed_distance_from_shore_km))
}

# Shared environmental functions. Input cache values are never overwritten.
# Retain the original geographic rules and Doppio archive/bottom layer.

# Read common environmental inputs once, rather than separately for each model.
# All input files are directly in the working directory.
input_file <- function(filename) {
  path <- file.path(data_dir, filename)
  if (!file.exists(path)) stop("Missing input: ", path, call. = FALSE)
  path
}

# Read the common environmental inputs once.
read_environment <- function() {
  shp <- input_file("shoreline_2.shp")
  sidecars <- paste0(tools::file_path_sans_ext(shp), c(".shx", ".dbf", ".prj"))
  if (!all(file.exists(sidecars))) stop("Keep all shoreline shapefile components together: ", dirname(shp))

  shore <- st_read(shp, quiet = TRUE) %>% st_transform(4326)
  mask <- st_read(input_file("ocean_mask_used.gpkg"), quiet = TRUE) %>% st_transform(4326)
  grid <- read.csv(input_file("roms_ocean_grid.csv")) %>% as_tibble()
  observations <- read.csv(input_file("master_receiver_environment_daily.csv")) %>%
    as_tibble() %>% mutate(env_date = as.Date(env_date)) %>%
    filter(is.finite(receiver_bottom_temperature), is.finite(lon_meta), is.finite(lat_meta))
  temperature <- read.csv(input_file("doppio_forecast_daily.csv")) %>%
    as_tibble() %>% select(xi, eta, env_date, roms_bottom_temperature) %>%
    rename(roms_xi = xi, roms_eta = eta) %>%
    mutate(env_date = as.Date(env_date)) %>% distinct()
  salinity <- read.csv(input_file("salinity_cell_day_cache_summary.csv")) %>%
    as_tibble() %>% mutate(env_date = as.Date(env_date)) %>%
    distinct(roms_xi, roms_eta, env_date, roms_bottom_salinity)
  keys <- c("roms_xi", "roms_eta", "env_date")
  stopifnot(!anyDuplicated(temperature[keys]), !anyDuplicated(salinity[keys]))
  list(shore = shore, mask = mask, grid = grid, observations = observations,
       temperature = temperature, salinity = salinity)
}

# The original ocean mask used planar intersections, but distances remain geodesic.
inside_ocean <- function(points,mask) {
  previous <- sf_use_s2()
  suppressMessages(sf_use_s2(FALSE))
  on.exit(suppressMessages(sf_use_s2(previous)))
  suppressWarnings(lengths(st_intersects(points,mask))>0L)
}

# Day length at daily mean latitude (same solar-declination equation as V2).
photoperiod_hours <- function(date,latitude) {
  gamma <- 2*pi/365*(yday(date)-1)
  dec <- 0.006918-0.399912*cos(gamma)+0.070257*sin(gamma)-
    0.006758*cos(2*gamma)+0.000907*sin(2*gamma)-
    0.002697*cos(3*gamma)+0.00148*sin(3*gamma)
  phi <- latitude*pi/180
  24/pi*acos(pmax(-1,pmin(1,(cos(90.833*pi/180)-sin(phi)*sin(dec))/(cos(phi)*cos(dec)))))
}

# Missing cell-day retrieval. The cached source uses UTC daily means of the
# deepest sigma layer; validates exact grid coordinates and wet cells.
fetch_doppio <- function(requests,cache_dir,allow_download=TRUE,cache_roms=FALSE) {
  if (!nrow(requests)) return(tibble())
  if (!allow_download) stop('Missing ROMS cell-days. Enable downloads or supply the required cached values.')
  url <- 'https://tds.marine.rutgers.edu/thredds/dodsC/roms/doppio/2017_da/avg/Averages_Best_Excluding_Day1'
  if (cache_roms) stop("This preparation script does not write caches.")
  nc <- NULL
  for (attempt in 1:4) {
    nc <- tryCatch(ncdf4::nc_open(url,readunlim=FALSE),error=function(e) {
      message(conditionMessage(e)); NULL
    })
    if (!is.null(nc)) break
    Sys.sleep(attempt*3)
  }
  if (is.null(nc)) stop('Cannot open Doppio. Check network and NetCDF temporary directory.')
  on.exit(ncdf4::nc_close(nc))
  bottom <- which.min(ncdf4::ncvar_get(nc,'s_rho'))
  xx <- ncdf4::ncvar_get(nc,'lon_rho')
  yy <- ncdf4::ncvar_get(nc,'lat_rho')
  mask <- ncdf4::ncvar_get(nc,'mask_rho')
  results <- list()

  for (v in c('temp','salt')) {
    q <- requests %>% filter(var==v)
    if (!nrow(q)) next
    dn <- vapply(nc$var[[v]]$dim,function(x) x$name,character(1))
    axis <- intersect(c('time','ocean_time'),dn)
    stopifnot(length(axis)==1,length(dn)==4,all(c('xi_rho','eta_rho','s_rho') %in% dn))
    u <- ncdf4::ncatt_get(nc,axis,'units')$value
    unit <- sub(' since .*','',u)
    origin <- gsub('T',' ',sub(' UTC$','',sub('Z$','',sub('^.* since ','',u))),fixed=TRUE)
    mult <- c(seconds=1,minutes=60,hours=3600,days=86400)[unit]
    stopifnot(is.finite(mult))
    tt <- as.POSIXct(origin,tz='UTC')+ncdf4::ncvar_get(nc,axis)*mult
    dates <- as.Date(tt,tz='UTC')
    ij <- as.matrix(select(q,roms_xi,roms_eta))
    stopifnot(all(mask[ij]==1),all(abs(xx[ij]-q$roms_longitude)<1e-6),
              all(abs(yy[ij]-q$roms_latitude)<1e-6))

    for (j in seq_len(nrow(q))) {
      row <- q[j,]
      ti <- which(dates==row$env_date)
      if (!length(ti)) next
      path <- file.path(cache_dir,sprintf('%s_x%d_y%d_b%d_%s.rds',v,
        row$roms_xi,row$roms_eta,bottom,row$env_date))
      stamp <- as.numeric(tt[ti])
      saved <- if(file.exists(path)) tryCatch(readRDS(path),error=function(e) NULL) else NULL
      if (is.list(saved) && identical(saved$url,url) && identical(saved$times,stamp)) {
        val <- saved$value
      } else {
        st <- setNames(rep(1L,4),dn); ct <- st
        st[c('xi_rho','eta_rho','s_rho',axis)] <- c(row$roms_xi,row$roms_eta,bottom,min(ti))
        ct[axis] <- max(ti)-min(ti)+1L
        val <- NULL
        for (attempt in 1:3) {
          val <- tryCatch(as.numeric(ncdf4::ncvar_get(nc,v,start=unname(st),count=unname(ct)))[ti-min(ti)+1L],
                          error=function(e) NULL)
          if (!is.null(val)) break
          Sys.sleep(attempt*2)
        }
        if (is.null(val)) stop('Doppio download failed. Existing input caches are unchanged.')
      }
      val[!is.finite(val)|val < (if(v=='temp') -2 else 0)|val > (if(v=='temp') 35 else 45)] <- NA_real_
      row$value <- if(all(!is.finite(val))) NA_real_ else mean(val[is.finite(val)])
      results[[length(results)+1L]] <- row
    }
  }
  bind_rows(results)
}

# Attach environmental variables to the candidate fish-days for one model family.
match_environment <- function(d,inputs,root,kind,allow_roms_download=TRUE,cache_roms=FALSE) {
  d <- as_tibble(d)
  stopifnot(nrow(d)>0,kind %in% c('thermal','additive'))
  keys <- c('roms_xi','roms_eta','env_date')
  line <- st_union(st_geometry(inputs$shore))
  xy <- st_coordinates(inputs$shore)
  fp <- st_as_sf(d,coords=c('mean_longitude','mean_latitude'),crs=4326,remove=FALSE)

  # 1. Signed distance to the original coastline and habitat-side checks.
  d <- d %>% mutate(
    distance_from_shore_km=as.numeric(st_distance(fp,line))/1000,
    signed_distance_from_shore_km=if_else(habitat=='ocean',distance_from_shore_km,-distance_from_shore_km),
    ocean_side=inside_ocean(fp,inputs$mask),
    shoreline_outside_extent=mean_latitude<min(xy[,'Y']) | mean_latitude>max(xy[,'Y']),
    habitat_side_conflict=(habitat=='ocean')!=ocean_side,
    photoperiod=photoperiod_hours(env_date,mean_latitude))

  # 2. Nearest ocean grid cell; estuarine observations use a shoreline proxy.
  # The 15 km rule is unchanged: ocean fish position or estuarine shoreline point.
  seg <- st_nearest_points(st_transform(fp,26918),st_transform(line,26918))
  ends <- do.call(rbind,lapply(seg,function(g) tail(st_coordinates(g)[,1:2,drop=FALSE],1)))
  sp <- st_transform(st_as_sf(data.frame(x=ends[,1],y=ends[,2]),coords=c('x','y'),crs=26918),4326)
  sc <- st_coordinates(sp)
  grid <- inputs$grid
  gp <- st_as_sf(grid,coords=c('glon','glat'),crs=4326,remove=FALSE)
  ii <- st_nearest_feature(fp,gp)
  d <- d %>% mutate(shore_lon=sc[,1],shore_lat=sc[,2],
    roms_xi=grid$xi[ii],roms_eta=grid$eta[ii],roms_longitude=grid$glon[ii],
    roms_latitude=grid$glat[ii],roms_bottom_depth=grid$roms_bottom_depth[ii],
    roms_grid_distance_km=as.numeric(st_distance(fp,gp[ii,],by_element=TRUE))/1000,
    roms_shore_distance_km=as.numeric(st_distance(sp,gp[ii,],by_element=TRUE))/1000,
    grid_accepted=if_else(habitat=='estuary',roms_shore_distance_km<=15,roms_grid_distance_km<=15))

  # 3. Validated daily ocean receiver temperature within 7 m, same UTC date.
  d <- d %>% mutate(receiver_bottom_temperature=NA_real_,receiver_temp_distance_m=NA_real_,
                    temperature_deployment_id=NA_character_)
  obs <- inputs$observations %>% filter(env_date %in% d$env_date)
  if (nrow(obs)) obs <- obs[inside_ocean(st_as_sf(obs,coords=c('lon_meta','lat_meta'),crs=4326),inputs$mask),]
  for (day in unique(as.character(d$env_date))) {
    date <- as.Date(day)
    ix <- which(d$env_date==date & d$habitat=='ocean')
    av <- obs %>% filter(env_date==date)
    if (!length(ix) || !nrow(av)) next
    ap <- st_as_sf(av,coords=c('lon_meta','lat_meta'),crs=4326)
    jj <- st_nearest_feature(fp[ix,],ap)
    ds <- as.numeric(st_distance(fp[ix,],ap[jj,],by_element=TRUE))
    d$receiver_temp_distance_m[ix] <- ds
    ok <- which(ds<=7)
    d$receiver_bottom_temperature[ix[ok]] <- av$receiver_bottom_temperature[jj[ok]]
    d$temperature_deployment_id[ix[ok]] <- as.character(av$deployment_id[jj[ok]])
  }

  # 4. Join cached cell-day values and optional supplemental CSV in the working directory.
  d <- d %>% left_join(inputs$temperature,by=keys) %>% left_join(inputs$salinity,by=keys)
  path <- file.path(root, 'new_roms_values.csv')
  if (file.exists(path) && file.info(path)$size > 0) {
    extra <- read.csv(path) %>% as_tibble()
    stopifnot(all(c('var','value',keys) %in% names(extra)))
    extra <- extra %>% mutate(env_date=as.Date(env_date)) %>%
      filter(is.finite(value)) %>% distinct(var,value,roms_xi,roms_eta,env_date)
    stopifnot(!anyDuplicated(extra[c('var',keys)]))
    d <- d %>% left_join(extra %>% filter(var=='temp') %>% select(all_of(keys),value),by=keys) %>%
      mutate(roms_bottom_temperature=coalesce(roms_bottom_temperature,value)) %>% select(-value)
    if (kind=='additive') {
      d <- d %>% left_join(extra %>% filter(var=='salt') %>% select(all_of(keys),value),by=keys) %>%
        mutate(roms_bottom_salinity=coalesce(roms_bottom_salinity,value)) %>% select(-value)
    }
  }

  # 5. Fetch only missing values required by the respective model family.
  variable <- if(kind=='thermal') 'temp' else 'salt'
  predictor <- if(kind=='thermal') 'roms_bottom_temperature' else 'roms_bottom_salinity'
  requests <- d %>% filter(grid_accepted,!is.finite(.data[[predictor]]),
    kind != 'thermal' | !is.finite(receiver_bottom_temperature),
    kind != 'additive' | habitat == 'ocean') %>%
    distinct(roms_xi,roms_eta,env_date,roms_longitude,roms_latitude) %>% mutate(var=variable)
  new <- fetch_doppio(requests,root,allow_roms_download,cache_roms)
  if (nrow(new)) {
    d <- d %>% left_join(select(new,all_of(keys),value),by=keys) %>%
      mutate(!!predictor := if_else(is.finite(value),value,.data[[predictor]])) %>% select(-value)
  }

  # 6. Compute the common estuary-ocean temperature difference (ocean minus estuary).
  matched <- d %>% mutate(
    ocean_bottom_temperature=coalesce(receiver_bottom_temperature,roms_bottom_temperature),
    temperature_source=case_when(is.finite(receiver_bottom_temperature) ~ 'receiver_7m',
      is.finite(roms_bottom_temperature) ~ 'Doppio_forecast',TRUE ~ 'missing'),
    delta_temperature=ocean_bottom_temperature-estuary_temperature,
    delta_roms_temperature=roms_bottom_temperature-estuary_temperature)
  list(data=matched,new_roms_values=new)
}


# Verify required input paths before processing the receiver-level data.
required_inputs <- c(
  input_file("ocean_mask_used.gpkg"),
  input_file("roms_ocean_grid.csv"),
  input_file("master_receiver_environment_daily.csv"),
  input_file("doppio_forecast_daily.csv"),
  input_file("salinity_cell_day_cache_summary.csv"),
  input_file("thermal_connectivity_model_ready.csv")
)
# Import spatial/environmental inputs once, before the larger telemetry processing.
env_inputs <- read_environment()

# Main data preparation ---------------------------------------------------
# 1. Read the original detections and preserve the existing habitat classification.
bays <- c('Great Bay', 'Barnegat Bay', 'Avalon Bays')
start <- as.Date('2024-06-01')
end <- as.Date('2025-07-01')
raw_file <- file.path(data_dir, 'det_env.rds')

raw <- as_tibble(readRDS(raw_file))

# Exclusion is at tag level, based on the original classification fields.
# Scan the complete source before filtering dates, habitats or receiver records.
stopifnot(all(c('Fish_id','emmigration','immigration') %in% names(raw)))
excluded_overwintering <- raw %>%
  transmute(Fish_id=as.character(Fish_id), em=num(emmigration), im=num(immigration)) %>%
  filter(!is.na(Fish_id), nzchar(Fish_id)) %>%
  group_by(Fish_id) %>%
  summarise(emmigration_3=any(em==3,na.rm=TRUE),
            immigration_3=any(im==3,na.rm=TRUE), raw_rows=n(), .groups='drop') %>%
  filter(emmigration_3 | immigration_3)
print(excluded_overwintering, n=Inf)

# Environmental reference records are kept for daily averages.
if (!'sal.x' %in% names(raw)) stop('Expected estuarine salinity column sal.x in det_env.')
ct_fields <- intersect(c('detectedBy','station','collectionCode','unqDetecID','localArea'), names(raw))
stopifnot(length(ct_fields)>0)

# Keep the original UTC timestamp conventions used in the verified workflow.
epoch <- is.numeric(raw$datetimestamp) && !inherits(raw$datetimestamp, 'POSIXt')
a <- raw %>%
  mutate(ct008=if_any(all_of(ct_fields), ctmatch)) %>%
  select(Fish_id, datetimestamp, decimalLongitude, decimalLatitude, spatial,
         release_location, length_mm, station, detectedBy, localArea, receiver_sn,
         temp.x, sal.x, ct008) %>%
  mutate(Fish_id=as.character(Fish_id),
         release_location=bays[match(tolower(trimws(as.character(release_location))), tolower(bays))],
         lon=num(decimalLongitude), lat=num(decimalLatitude),
         habitat=tolower(trimws(as.character(spatial))),
         env_date=as.Date(time_utc(datetimestamp), tz='UTC'))
rm(raw)

# 2. Daily estuarine reference from det_env$temp.x only.
# Use unique timestamp/value records, then equally weight available hours.
# Use the whole source before filtering fish cohorts; this is a common reference,
# not a verified bay-specific temperature measurement.
estuary_hourly <- a %>%
  filter(!ct008, between(env_date,start,end)) %>%
  transmute(env_date, timestamp=as.character(datetimestamp), temperature=num(temp.x)) %>%
  filter(is.finite(temperature), between(temperature,-2,40)) %>%
  distinct() %>%
  group_by(env_date,timestamp) %>%
  summarise(temperature=mean(temperature), .groups='drop') %>%
  mutate(hour=as.integer(format(time_utc(timestamp),'%H',tz='UTC'))) %>%
  filter(!is.na(hour)) %>%
  group_by(env_date,hour) %>%
  summarise(hour_temperature=mean(temperature), .groups='drop')

estuary_daily <- estuary_hourly %>%
  group_by(env_date) %>%
  summarise(estuary_temperature=mean(hour_temperature),
            estuary_temperature_hours=n(), .groups='drop') %>%
  mutate(estuary_temperature_source='det_env_temp.x_daily_equal_available_hour_reference')
stopifnot(nrow(estuary_daily)>0)

# 2b. Daily measured estuarine salinity from det_env$sal.x only.
# Average distinct values per timestamp, then timestamps within UTC hour,
# then available hourly means equally. This avoids weighting by detection count.
# sal.x is an attached environmental measurement; Treat it as a common estuarine reference,
# not a verified measurement at each receiver or in every individual estuary.

estuary_salinity_records <- a %>%
  filter(!ct008, habitat == 'estuary', between(env_date, start, end)) %>%
  transmute(env_date, timestamp = as.character(datetimestamp), salinity = num(sal.x)) %>%
  distinct()
estuary_salinity_invalid_records <- estuary_salinity_records %>%
  filter(!is.finite(salinity) | salinity < 0 | salinity > 45)
estuary_salinity_zero_records <- estuary_salinity_records %>%
  filter(is.finite(salinity), salinity == 0)
estuary_salinity_timestamps <- estuary_salinity_records %>%
  filter(is.finite(salinity), between(salinity, 0, 45)) %>%
  group_by(env_date, timestamp) %>%
  summarise(salinity = mean(salinity), n_values = n(), .groups = 'drop')
estuary_salinity_timestamp_conflicts <- estuary_salinity_timestamps %>%
  filter(n_values > 1L)
estuary_salinity_hourly <- estuary_salinity_timestamps %>%
  mutate(hour = as.integer(format(time_utc(timestamp), '%H', tz = 'UTC'))) %>%
  filter(!is.na(hour)) %>%
  group_by(env_date, hour) %>%
  summarise(hour_salinity = mean(salinity), n_timestamps = n(), .groups = 'drop')
estuary_salinity_daily <- estuary_salinity_hourly %>%
  group_by(env_date) %>%
  summarise(estuary_salinity = mean(hour_salinity),
            estuary_salinity_hours = n(),
            estuary_salinity_timestamps = sum(n_timestamps), .groups = 'drop')
stopifnot(nrow(estuary_salinity_daily) > 0L,
          !anyDuplicated(estuary_salinity_daily$env_date))

# 3. Restrict to the NJ tagging cohorts; remove CT008 (outside "estuary" of the study area) before aggregation.
# Other station classifications are taken from preclassified data (det_env), not inferred from tagging bay.
detections <- a %>%
  filter(!is.na(release_location), !is.na(Fish_id), nzchar(Fish_id),
         between(env_date,start,end), habitat %in% c('ocean','estuary'))
overwintering_removed <- detections %>%
  semi_join(excluded_overwintering,by='Fish_id') %>%
  group_by(Fish_id,period=format(env_date,'%Y'),habitat) %>%
  summarise(detection_rows=n(),detected_days=n_distinct(env_date),.groups='drop')
detections <- detections %>% anti_join(excluded_overwintering,by='Fish_id')
print(overwintering_removed,n=Inf)
ct008_removed <- detections %>% filter(ct008) %>% distinct(Fish_id,env_date)
detections <- detections %>%
  filter(!ct008, is.finite(lon), is.finite(lat), abs(lon)<=180, abs(lat)<=90)
rm(a)
stopifnot(nrow(detections)>0)

# Check that each fish has a single tagging bay and a valid, consistent length.
biology <- detections %>%
  mutate(length_mm=num(length_mm)) %>%
  group_by(Fish_id) %>%
  summarise(n_bay=n_distinct(release_location), release_location=first(release_location),
            n_len=n_distinct(length_mm[is.finite(length_mm) & length_mm>0]),
            length_mm=mean(unique(length_mm[is.finite(length_mm) & length_mm>0])),
            .groups='drop')
stopifnot(all(biology$n_bay==1L & biology$n_len==1L))

# 4. One fish-day: average unique receiver coordinates, not individual detections.
# A day with detections in both habitats is mixed and excluded from both analyses.
fish_days <- detections %>%
  group_by(Fish_id,env_date,lon,lat) %>%
  summarise(n_detections=n(), has_ocean=any(habitat=='ocean'),
            has_estuary=any(habitat=='estuary'), .groups='drop') %>%
  group_by(Fish_id,env_date) %>%
  summarise(mean_longitude=mean(lon), mean_latitude=mean(lat),
            n_locations=n(), n_detections=sum(n_detections),
            ocean=any(has_ocean), estuary=any(has_estuary), .groups='drop') %>%
  mutate(habitat=case_when(ocean & estuary ~ 'mixed', ocean ~ 'ocean', TRUE ~ 'estuary'),
         actual_estuary=if_else(estuary,'Estuary (det_env spatial)',NA_character_),
         n_estuaries=as.integer(estuary)) %>%
  select(-ocean,-estuary) %>%
  left_join(select(biology,Fish_id,release_location,length_mm), by='Fish_id') %>%
  arrange(Fish_id,env_date) %>%
  mutate(fish_day_id=row_number(), period=format(env_date,'%Y'))
rm(detections)

unambiguous <- fish_days %>% filter(habitat %in% c('ocean','estuary'))
keys <- c('Fish_id','period')
ocean_cohort <- unambiguous %>% filter(habitat=='ocean') %>%
  distinct(Fish_id,period)

# 5. Thermal cohort: offshore detection is the only migration-history requirement.
# Retain every offshore fish-day, no matter of sequence or direction.
# Fall: retain the last observed estuarine day (if any)
# Spring: retain all observed estuarine days
# Select the fall representative day before environmental matching.

fall_estuary <- unambiguous %>%
  semi_join(ocean_cohort, by=keys) %>%
  filter(period=='2024', habitat=='estuary') %>%
  group_by(Fish_id,period) %>%
  slice_max(env_date, n=1, with_ties=FALSE) %>%
  ungroup()
thermal_candidates <- bind_rows(
  unambiguous %>% semi_join(ocean_cohort, by=keys) %>%
    filter(habitat=='ocean' | period=='2025'),
  fall_estuary
) %>%
  left_join(estuary_daily, by='env_date') %>% arrange(Fish_id,env_date)

# 6. Additive cohort: all detected fish, including estuary-only individuals.
# No offshore detection, transition, or temperature requirement.
additive_candidates <- unambiguous %>%
  left_join(estuary_daily, by='env_date') %>%
  left_join(estuary_salinity_daily, by='env_date') %>%
  arrange(Fish_id,env_date)

# 7. Match the original shoreline, receiver temperatures and Doppio bottom fields.
# Shared helper retains the prior spatial rules (15 km grid; 7 m receiver).
# Only ocean fish-days need a ROMS salinity extraction; estuarine salinity
# comes exclusively from sal.x. Cached estuarine ROMS values remain available for audit.
thermal_env <- match_environment(thermal_candidates, env_inputs, data_dir,
                                 'thermal', allow_roms_download, cache_roms)
additive_env <- match_environment(additive_candidates, env_inputs, data_dir,
                                  'additive', allow_roms_download, cache_roms)

# 8. Apply model-specific complete-case rules; do not require irrelevant predictors.
thermal_spatial <- thermal_env$data %>% spatial_qc()
# Audit missing temperature values explicitly rather than silently dropping fish-days.
# No interpolation or invented estuarine temperatures: det_env is the only source.
thermal_temperature_gaps <- thermal_spatial %>%
  filter(!is.finite(ocean_bottom_temperature) | !is.finite(estuary_temperature)) %>%
  select(Fish_id, period, env_date, habitat, estuary_temperature,
         receiver_bottom_temperature, roms_bottom_temperature, roms_xi, roms_eta)
thermal_missing_estuary_dates <- thermal_temperature_gaps %>%
  filter(!is.finite(estuary_temperature)) %>% distinct(env_date)
# Calendar coverage is informative; only missing dates needed for modeling block fitting.
estuary_calendar_gaps <- tibble(env_date=seq(start,end,by='day')) %>%
  anti_join(estuary_daily, by='env_date')
thermal_spatial_exclusions <- thermal_env$data %>%
  anti_join(thermal_spatial, by='fish_day_id')
if (nrow(thermal_temperature_gaps)) {
  print(thermal_temperature_gaps, n=Inf)
  stop('Required thermal values missing. Inspect thermal_temperature_gaps; do not silently exclude observations.')
}
thermal_data <- thermal_spatial %>%
  group_by(Fish_id,period) %>% filter(any(habitat=='ocean')) %>%
  ungroup() %>% arrange(Fish_id,env_date)

# Historical cohort for the agreed sensitivity analyses, not a primary inclusion rule.
legacy_endpoint <- read.csv(input_file('thermal_connectivity_model_ready.csv'),
                      colClasses = c(Fish_id = 'character')) %>%
  as_tibble() %>% mutate(Fish_id=as.character(Fish_id), period=as.character(period), env_date=as.Date(env_date))
legacy_endpoint <- legacy_endpoint %>% anti_join(excluded_overwintering,by='Fish_id')
legacy_cohort <- legacy_endpoint %>% distinct(Fish_id,period) %>% mutate(old_cohort=TRUE)
# Match salinity by observed habitat, not by whether the date contains any
# estuarine detection. On a given day, offshore fish still use ocean ROMS salinity.
# Keep roms_bottom_salinity unchanged; the model uses habitat_salinity instead.
additive_spatial <- additive_env$data %>% spatial_qc() %>%
  mutate(habitat_salinity = if_else(habitat == 'estuary',
                                   estuary_salinity, roms_bottom_salinity),
         salinity_source = if_else(habitat == 'estuary',
                                   'det_env_sal.x', 'Doppio_bottom_salinity'))

# Do not silently drop observations or substitute ocean salinity for missing
# measured estuarine salinity. Report any remaining required environmental gaps.
additive_salinity_gaps <- additive_spatial %>%
  filter(!is.finite(habitat_salinity)) %>%
  select(Fish_id, period, env_date, habitat, estuary_salinity,
         estuary_salinity_hours, roms_bottom_salinity, roms_xi, roms_eta)
if (nrow(additive_salinity_gaps)) {
  print(additive_salinity_gaps, n = Inf)
  stop('Required salinity missing; inspect additive_salinity_gaps.')
}
additive_data <- additive_spatial %>%
  filter(is.finite(photoperiod)) %>%
  group_by(Fish_id,period) %>% mutate(offshore_detected=any(habitat=='ocean')) %>% ungroup() %>%
  left_join(legacy_cohort,by=keys) %>% mutate(old_cohort=coalesce(old_cohort,FALSE)) %>%
  arrange(Fish_id,env_date)

# The archived endpoints define sensitivity cohorts only. Refit those cohorts
# with the new habitat-specific salinity, not archived ocean proxies in estuaries.
# Coordinates/distances and photoperiod must still match. ROMS salinity must
# still match for offshore observations; changed estuarine salinity is intentional.
endpoint_check <- legacy_endpoint %>%
  select(Fish_id,period,env_date, signed_distance_from_shore_km, photoperiod, roms_bottom_salinity) %>%
  left_join(select(additive_data,Fish_id,period,env_date,signed_distance_from_shore_km,
                   photoperiod,roms_bottom_salinity, habitat, habitat_salinity),
            by=c(keys,'env_date'),suffix=c('.old','.new'))
endpoint_ocean_check <- endpoint_check %>% filter(habitat == 'ocean')
stopifnot(!anyNA(endpoint_check$habitat),
          all(abs(endpoint_check$signed_distance_from_shore_km.old-endpoint_check$signed_distance_from_shore_km.new)<1e-6),
          all(abs(endpoint_check$photoperiod.old-endpoint_check$photoperiod.new)<1e-6),
          all(abs(endpoint_ocean_check$roms_bottom_salinity.old-endpoint_ocean_check$roms_bottom_salinity.new)<1e-6),
          all(additive_data$habitat_salinity[additive_data$habitat == 'estuary'] ==
              additive_data$estuary_salinity[additive_data$habitat == 'estuary']),
          all(additive_data$habitat_salinity[additive_data$habitat == 'ocean'] ==
              additive_data$roms_bottom_salinity[additive_data$habitat == 'ocean']))
stopifnot(all(c('2024','2025') %in% thermal_data$period), all(c('2024','2025') %in% additive_data$period),
          !anyDuplicated(thermal_data$fish_day_id), !anyDuplicated(additive_data$fish_day_id))

# Final exclusion assertion, including legacy sensitivity cohorts.
stopifnot(!any(thermal_data$Fish_id %in% excluded_overwintering$Fish_id),
          !any(additive_data$Fish_id %in% excluded_overwintering$Fish_id),
          !any(legacy_endpoint$Fish_id %in% excluded_overwintering$Fish_id))
final_preparation_complete <- TRUE
# Inspect sample sizes in R, without writing intermediate audit files.
sample_sizes <- bind_rows(thermal=thermal_data,additive=additive_data,.id='analysis') %>%
  group_by(analysis,period) %>%
  summarise(fish=n_distinct(Fish_id),fish_days=n(),ocean_days=sum(habitat=='ocean'),
            estuary_days=sum(habitat=='estuary'),.groups='drop')
print(sample_sizes)

# Compare the all-detected cohort with the former offshore-only rule.
additive_cohort_summary <- additive_data %>%
  group_by(period, offshore_detected) %>%
  summarise(fish=n_distinct(Fish_id), fish_days=n(),
            ocean_days=sum(habitat=='ocean'), estuary_days=sum(habitat=='estuary'),
            .groups='drop')
print(additive_cohort_summary)


# Verify salinity provenance and coverage before fitting models.
salinity_source_summary <- additive_data %>%
  group_by(period, habitat, salinity_source) %>%
  summarise(fish = n_distinct(Fish_id), fish_days = n(), dates = n_distinct(env_date),
            min_salinity = min(habitat_salinity), mean_salinity = mean(habitat_salinity),
            max_salinity = max(habitat_salinity), .groups = 'drop')
print(salinity_source_summary)

# Compare measured daily salinity with the former adjacent-ocean proxy,
# only where the old ROMS value is available in the existing cache.
estuary_salinity_comparison <- additive_data %>%
  filter(habitat == 'estuary', is.finite(roms_bottom_salinity)) %>%
  group_by(period) %>%
  summarise(fish_days = n(),
            measured_mean = mean(estuary_salinity),
            old_ROMs_mean = mean(roms_bottom_salinity),
            mean_difference = mean(estuary_salinity - roms_bottom_salinity),
            RMSE_difference = sqrt(mean((estuary_salinity - roms_bottom_salinity)^2)),
            .groups = 'drop')
print(estuary_salinity_comparison)

# Coverage audit (including days with sparse measured salinity): no imputation.
# estuary_salinity_daily
# estuary_salinity_zero_records
# estuary_salinity_timestamp_conflicts
# estuary_salinity_invalid_records

# ===========================================================================
# PART B — MODELS, DIAGNOSTICS AND MANUSCRIPT FIGURES
# ===========================================================================
# All primary models refitted from corrected cohorts; no reuse of old fits.
# Gaussian identity GLMM implemented by nlme::lme (exact Gaussian likelihood).
# No automatic exports.
library(data.table)
library(mgcv)
library(nlme)
library(ggplot2)
library(patchwork)
library(dplyr)
thermal_run_cv <- TRUE
stopifnot(exists('final_preparation_complete'), isTRUE(final_preparation_complete),
          exists('additive_data'), exists('thermal_data'), exists('excluded_overwintering'))
stopifnot(!any(additive_data$Fish_id %in% excluded_overwintering$Fish_id),
          !any(thermal_data$Fish_id %in% excluded_overwintering$Fish_id))
# Provisional choices from previous comparison; change only after reviewing new diagnostics.
thermal_primary_choice <- c('2024'='GLMM','2025'='GAMM')
weekly_run_cv <- TRUE
weekly_run_basis <- TRUE
yvar <- 'signed_distance_from_shore_km'

# 1. Data preparation and fitting functions
weekly_daily <- function(d,kind) {
  vars <- if(kind=='additive') c('photoperiod','habitat_salinity') else 'delta_temperature'
  d <- as_tibble(d) %>% ungroup() %>% mutate(period=as.character(period),env_date=as.Date(env_date),
    Fish_id=factor(Fish_id),release_location=factor(release_location,levels=c('Great Bay','Barnegat Bay','Avalon Bays')),
    length_100mm=(length_mm-400)/100,day_numeric=as.numeric(env_date-as.Date('2024-06-01')),source_days=1L) %>% arrange(Fish_id,day_numeric)
  stopifnot(!anyDuplicated(d[c('Fish_id','env_date')]),all(complete.cases(d[c(yvar,vars,'Fish_id','release_location','length_100mm','day_numeric','mean_latitude','mean_longitude')])))
  d
}
weekly_aggregate <- function(d,kind) {
  vars <- if(kind=='additive') c('photoperiod','habitat_salinity') else 'delta_temperature'
  d %>% mutate(origin=as.Date(if_else(period=='2024','2024-06-01','2025-01-01')),
    week=as.integer(env_date-origin)%/%7L) %>% group_by(period,Fish_id,week) %>% summarise(
    release_location=first(release_location),length_100mm=first(length_100mm),
    day_numeric=mean(day_numeric),env_date=first(origin)+7L*first(week),
    across(all_of(c(yvar,vars,'mean_latitude','mean_longitude')),mean),
    habitat=if(n_distinct(habitat)==1L) first(habitat) else 'mixed',
    source_days=n(),.groups='drop') %>% mutate(fish_day_id=paste(period,Fish_id,week,sep='_')) %>% arrange(Fish_id,day_numeric)
}
weekly_fit <- function(d,kind,k,engine='CAR1') {
  d <- droplevels(as.data.frame(arrange(d,Fish_id,day_numeric)))
  vars <- if(kind=='additive') c('photoperiod','habitat_salinity') else 'delta_temperature'
  f <- reformulate(c(sprintf('s(%s,k=%d,bs="tp")',vars,k),'length_100mm','release_location'),response=yvar)
  warns <- character(); err <- NA_character_
  g <- tryCatch(withCallingHandlers({
    ctrl <- nlme::lmeControl(niterEM=0,msMaxIter=250,msMaxEval=500,returnObject=FALSE)
    if(engine=='CAR1') mgcv::gamm(f,data=d,random=list(Fish_id=~1),
      correlation=nlme::corCAR1(.3,form=~day_numeric|Fish_id),family=gaussian(),method='REML',control=ctrl)
    else mgcv::gamm(f,data=d,random=list(Fish_id=~1),family=gaussian(),method='REML',control=ctrl)
  },warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),
  error=function(e){err<<-conditionMessage(e);NULL})
  list(fit=g,data=d,warnings=paste(unique(warns),collapse=' | '),error=err)
}
weekly_predict <- function(m,z,standardize=FALSE) {
  z <- as.data.frame(z)
  ref <- distinct(as_tibble(m$data),Fish_id,length_100mm,release_location)
  stopifnot(!anyDuplicated(ref$Fish_id))
  if(standardize) {
    z$length_100mm <- 0; z$release_location <- factor(rep(as.character(ref$release_location[1]),nrow(z)),levels=levels(m$data$release_location))
    a <- z[rep(1L,nrow(ref)),,drop=FALSE]; a$length_100mm <- ref$length_100mm
    a$release_location <- factor(ref$release_location,levels=levels(m$data$release_location))
    X <- predict(m$fit$gam,z,type='lpmatrix')
    X <- sweep(X,2,colMeans(predict(m$fit$gam,a,type='lpmatrix'))-X[1,],'+')
    mu <- as.numeric(X %*% coef(m$fit$gam)); se <- sqrt(pmax(0,rowSums((X%*%vcov(m$fit$gam))*X)))
    return(tibble(predicted=mu,lower=mu-1.96*se,upper=mu+1.96*se))
  }
  ok <- as.character(z$release_location) %in% levels(m$data$release_location)
  out <- rep(NA_real_,nrow(z)); z$release_location <- factor(z$release_location,levels=levels(m$data$release_location))
  if(any(ok)) out[ok] <- as.numeric(predict(m$fit$gam,z[ok,,drop=FALSE],type='response'))
  out
}
weekly_lags <- function(z,unit) {
  z %>% group_by(Fish_id) %>% group_modify(~{
    fish_rows <- arrange(.x,day_numeric)
    if(nrow(fish_rows)<2L) return(tibble(elapsed=numeric(),a=numeric(),b=numeric()))
    ij <- combn(nrow(fish_rows),2L)
    # Compute vectors before tibble construction to avoid sequential column masking.
    lag_days <- fish_rows$day_numeric[ij[2,]]-fish_rows$day_numeric[ij[1,]]
    residual_first <- fish_rows$normalized[ij[1,]]
    residual_second <- fish_rows$normalized[ij[2,]]
    tibble(elapsed=lag_days,a=residual_first,b=residual_second)
  }) %>% ungroup() %>% filter(elapsed>0,elapsed<=90,is.finite(a),is.finite(b)) %>%
    mutate(lag=if(unit=='weekly') pmax(1L,as.integer(floor(elapsed/7+.5)))*7L else as.integer(round(elapsed))) %>%
    group_by(lag) %>% summarise(pairs=n(),fish=n_distinct(Fish_id),min_elapsed=min(elapsed),max_elapsed=max(elapsed),
      r=if(n()>=10 && n_distinct(Fish_id)>=5 && sd(a)>0 && sd(b)>0) cor(a,b) else NA_real_,.groups='drop')
}
weekly_metrics <- function(z) {
  z %>% group_by(kind,period,unit,engine,k,habitat) %>% summarise(n=n(),predicted_days=sum(is.finite(predicted)),
    fish=n_distinct(Fish_id),bias=mean(predicted-observed,na.rm=TRUE),RMSE=sqrt(mean((predicted-observed)^2,na.rm=TRUE)),
    correct_sign=100*mean(if_else(habitat=='estuary',predicted<0,predicted>0),na.rm=TRUE),.groups='drop')
}

weekly_moran <- function(z) {
  sites <- z %>% filter(is.finite(mean_latitude),is.finite(mean_longitude),is.finite(normalized)) %>%
    group_by(lat=round(mean_latitude,5),lon=round(mean_longitude,5)) %>% summarise(v=mean(normalized),.groups='drop')
  n <- nrow(sites); if(n<3) return(tibble(neighbors=c(4,8),sites=n,Moran_I=NA_real_))
  lat <- sites$lat*pi/180; lon <- sites$lon*pi/180
  h <- sin(outer(lat,lat,'-')/2)^2+outer(cos(lat),cos(lat))*sin(outer(lon,lon,'-')/2)^2
  # Preserve matrix dimensions when bounding the haversine argument.
  h[h < 0] <- 0
  h[h > 1] <- 1
  d <- 2*6371*asin(sqrt(h))
  stopifnot(is.matrix(d), all(dim(d)==c(n,n)))
  diag(d) <- Inf
  v <- sites$v-mean(sites$v)
  bind_rows(lapply(c(4L,8L),function(k){
    W<-matrix(0,n,n); for(i in seq_len(n)) W[i,order(d[i,])[seq_len(min(k,n-1L))]]<-1
    W<-1*((W+t(W))>0)
    tibble(neighbors=k,sites=n,Moran_I=if(sum(v^2)>0) n/sum(W)*sum(W*outer(v,v))/sum(v^2) else NA_real_)
  }))
}

# Compact manuscript layout: primary figures 4.25 in wide x 6 in high.
# Maximum allowed size: 5 x 6 in; all axis and legend text remains 12 pt.
manuscript_theme <- function() theme(
  text=element_text(family='sans',size=12,colour='black'),
  axis.title=element_text(size=12),axis.text=element_text(size=12,colour='black'),
  legend.title=element_text(size=12),legend.text=element_text(size=12),
  plot.title=element_text(size=12,face='bold'),plot.tag=element_text(size=12,face='bold'),
  strip.text=element_text(size=12),legend.position='bottom',
  legend.box='vertical',legend.spacing.y=grid::unit(0,'pt'),
  legend.margin=margin(0,0,0,0),legend.box.margin=margin(0,0,0,0),
  legend.key.width=grid::unit(10,'pt'),legend.key.height=grid::unit(12,'pt'),
  plot.margin=margin(3,4,3,4))

# Continuous inshore-to-offshore palette. Zero is not a discrete habitat boundary.
# Cream at the inshore end, progressing to dark brown offshore.
cross_shore_scale <- function(lim, breaks=waiver()) {
  # Continuous cream-to-brown palette; extra colour resolution near shore.
  # Interpolate endpoints to cover the full prediction range without clipping.
  anchors <- c(-20,0,5,10,20,40,80,130)
  colours <- c('#FFFFF5','#F5E9CE','#EBD3A5','#DDB77B',
               '#C99550','#AB7135','#78471F','#492B17')
  knots <- sort(unique(c(lim,anchors[anchors > lim[1] & anchors < lim[2]])))
  rgb <- grDevices::col2rgb(colours)
  channels <- vapply(seq_len(3),function(i)
    approx(anchors,rgb[i,],xout=knots,rule=2)$y,numeric(length(knots)))
  palette <- grDevices::rgb(channels[,1],channels[,2],channels[,3],maxColorValue=255)
  scale_fill_gradientn(colours=palette,
    values=(knots-lim[1])/diff(lim),
    limits=lim,breaks=breaks,na.value='white',
    name='Distance from shore (km)',
    guide=guide_colourbar(barwidth=grid::unit(2.8,'in'),
                          barheight=grid::unit(.13,'in'),title.position='top',order=2))
}
observed_habitat_scales <- function() list(
  scale_colour_manual(name='Observed habitat',limits=c('estuary','ocean','mixed'),values=c(estuary='#003D85',ocean='#8B1426',mixed='#555555'),
                      drop=FALSE,breaks=c('estuary','ocean','mixed'),labels=c('Estuary','Ocean','Mixed week')),
  scale_shape_manual(name='Observed habitat',limits=c('estuary','ocean','mixed'),values=c(estuary=16,ocean=17,mixed=15),
                     drop=FALSE,breaks=c('estuary','ocean','mixed'),labels=c('Estuary','Ocean','Mixed week')))

# Additive surface: supported cells only; contours begin at 10 km.
# Retain unsupported environmental combinations as blank; do not extrapolate to fill holes.
plot_additive <- function(z, d, plot_distance=0.10) {
  z <- copy(as.data.table(z)); d <- copy(as.data.table(d))
  z[,period:=as.character(period)]; d[,period:=as.character(period)]
  stopifnot(all(is.finite(d$photoperiod)), all(is.finite(d$habitat_salinity)),
            all(is.finite(z$predicted)), plot_distance>0)
  years <- c('2024','2025'); audits <- list(); checks <- list(); grids <- list()
  for(yr in years) {
    a <- z[period==yr]; obs <- d[period==yr]
    stopifnot(nrow(obs)>0, nrow(a)>0, uniqueN(a$model_key)==1L,
      !anyDuplicated(a[,.(photoperiod,habitat_salinity)]))
    xx <- sort(unique(a$photoperiod)); yy <- sort(unique(a$habitat_salinity))
    stopifnot(nrow(a)==length(xx)*length(yy), diff(range(xx))>0, diff(range(yy))>0,
      min(obs$photoperiod)>=min(xx), max(obs$photoperiod)<=max(xx),
      min(obs$habitat_salinity)>=min(yy), max(obs$habitat_salinity)<=max(yy))
    a[,display_supported := !mgcv::exclude.too.far(photoperiod,habitat_salinity,
      obs$photoperiod,obs$habitat_salinity,dist=plot_distance)]
    ix <- vapply(obs$photoperiod,function(x) which.min(abs(xx-x)),integer(1))
    iy <- vapply(obs$habitat_salinity,function(x) which.min(abs(yy-x)),integer(1))
    lookup <- matrix(NA_integer_,length(xx),length(yy))
    lookup[cbind(match(a$photoperiod,xx),match(a$habitat_salinity,yy))] <- seq_len(nrow(a))
    j <- lookup[cbind(ix,iy)]
    # Guarantee that the cell containing every plotted observation is visible.
    # These cells are directly adjacent to actual observations, not distant extrapolations.
    added <- sum(!a$display_supported[unique(j)])
    a[unique(j),display_supported:=TRUE]
    check <- obs[,.(period,Fish_id,fish_day_id,photoperiod,habitat_salinity)]
    check[,`:=`(grid_photoperiod=a$photoperiod[j],grid_salinity=a$habitat_salinity[j],
      original_supported=a$supported[j],display_supported=a$display_supported[j])]
    checks[[yr]] <- check
    audits[[yr]] <- data.table(period=yr,threshold=plot_distance,fish_days=nrow(obs),
      grid_cells=nrow(a),original_grid_fraction=mean(a$supported),
      display_grid_fraction=mean(a$display_supported),added_observation_cells=added,
      original_masked_observations=sum(!check$original_supported),
      display_masked_observations=sum(!check$display_supported),
      displayed_min=min(a$predicted[a$display_supported]),
      displayed_max=max(a$predicted[a$display_supported]),
      displayed_outside_observed=sum(a$display_supported & a$outside_observed_range))
    a[,display_prediction:=ifelse(display_supported,predicted,NA_real_)]
    grids[[yr]] <- a
  }
  z <- rbindlist(grids)
  stopifnot(all(rbindlist(checks)$display_supported))
  lim <- range(c(0,z$display_prediction,d$signed_distance_from_shore_km),finite=TRUE)
  lim <- c(min(-10,floor(lim[1]/10)*10),max(10,ceiling(lim[2]/10)*10))
  legend_breaks <- sort(unique(c(0,seq(ceiling(lim[1]/20)*20,floor(lim[2]/20)*20,by=20))))
  th <- theme_bw(base_size=12)+theme(panel.grid=element_blank(),
    panel.border=element_blank(),axis.line=element_line(colour='black',linewidth=.35),
    axis.text=element_text(colour='black'),legend.position='bottom',
    plot.title=element_text(face='bold',size=13),legend.title=element_text(size=12),
    legend.text=element_text(size=12),plot.margin=margin(4,5,4,5))
  plots <- list()
  shared_sy <- c(floor(min(d$habitat_salinity)/2)*2, ceiling(max(d$habitat_salinity)/2)*2)
  for(yr in years) {
    a <- z[period==yr]; obs <- d[period==yr]
    xx <- sort(unique(a$photoperiod)); yy <- sort(unique(a$habitat_salinity))
    dx <- diff(xx)[1]; dy <- diff(yy)[1]
    px <- range(xx)+c(-dx/2,dx/2); sy <- shared_sy
    zz <- matrix(NA_real_,length(xx),length(yy))
    zz[cbind(match(a$photoperiod,xx),match(a$habitat_salinity,yy))] <- a$display_prediction
    # contourLines only uses complete supported grid cells; no lines across masked space.
    lev <- seq(10,max(10,ceiling(max(zz,na.rm=TRUE)/10)*10),by=10)
    lev <- lev[lev>min(zz,na.rm=TRUE) & lev<max(zz,na.rm=TRUE)]
    cl <- if(length(lev)) grDevices::contourLines(xx,yy,zz,levels=lev) else list()
    paths <- rbindlist(lapply(seq_along(cl),function(i) data.table(photoperiod=cl[[i]]$x,
      habitat_salinity=cl[[i]]$y,path=i,level=cl[[i]]$level)))
    p <- ggplot()+geom_tile(data=a[display_supported==TRUE],
      aes(photoperiod,habitat_salinity,fill=display_prediction),width=dx,height=dy,colour=NA)
    if(nrow(paths)) {
      p <- p+geom_path(data=paths,aes(photoperiod,habitat_salinity,group=path),
        colour='#333333',linewidth=.30,lineend='round') +
        geom_path(data=paths[level==10],aes(photoperiod,habitat_salinity,group=path),colour='#222222',linewidth=.55,lineend='round')
      # Label the longest contour away from the endpoints and observed points.
      cand <- paths[, {
        u <- (photoperiod-px[1])/diff(px); v <- (habitat_salinity-sy[1])/diff(sy)*.75
        arc <- c(0,cumsum(sqrt(diff(u)^2+diff(v)^2))); total <- tail(arc,1)
        ii <- which(arc>.04 & arc<total-.04 & u>.06 & u<.94 & v>.045 & v<.705)
        if(length(ii)) rbindlist(lapply(ii,function(i) {
          lo <- which.min(abs(arc-(arc[i]-.025))); hi <- which.min(abs(arc-(arc[i]+.025)))
          angle <- atan2(v[hi]-v[lo],(if(yr=='2024') -1 else 1)*(u[hi]-u[lo]))*180/pi
          clearance <- min(sqrt(((obs$photoperiod-photoperiod[i])/diff(px))^2+
            ((obs$habitat_salinity-habitat_salinity[i])/diff(sy)*.75)^2))
          data.table(photoperiod=photoperiod[i],habitat_salinity=habitat_salinity[i],
            angle=((angle+90)%%180)-90,score=clearance+.1*total)
        })) else NULL
      },by=.(path,level)]
      if(nrow(cand)) {
        lab <- cand[level==10 | level%%20==0, .SD[which.max(score)],by=level]
        lab[,label:=paste(level,"km")]
        halo <- rbindlist(lapply(seq(0,2*pi,length.out=9)[-9],function(theta) {
          h <- copy(lab); h[,photoperiod:=photoperiod+cos(theta)*diff(px)*.0025]
          h[,habitat_salinity:=habitat_salinity+sin(theta)*diff(sy)*.0025/.75]; h
        }))
        p <- p+geom_text(data=halo,aes(photoperiod,habitat_salinity,angle=angle,label=label),colour='white',size=3,show.legend=FALSE)+
          geom_text(data=lab,aes(photoperiod,habitat_salinity,angle=angle,label=label),colour='black',size=3,show.legend=FALSE)
      }
    }
    p <- p+geom_point(data=obs,aes(photoperiod,habitat_salinity,colour=habitat,shape=habitat),
      size=1.35,alpha=.95,show.legend=TRUE)+observed_habitat_scales()+cross_shore_scale(lim,legend_breaks)+th+
      scale_y_continuous(breaks=seq(shared_sy[1],shared_sy[2],2))+
      labs(x='Photoperiod (hours)',y='Bottom salinity',title=if(yr=='2024') 'Emigration (2024)' else 'Immigration (2025)')
    if(yr=='2024') p <- p+scale_x_reverse()+coord_cartesian(xlim=rev(px),ylim=sy,expand=FALSE)
    else p <- p+coord_cartesian(xlim=px,ylim=sy,expand=FALSE)
    # Only one habitat key and one colour bar, from the panel containing all classes.
    p <- p+manuscript_theme()+guides(colour=guide_legend(order=1,nrow=1,title.position='top'),
      shape=guide_legend(order=1,nrow=1,title.position='top'))
    if(yr=='2024') p <- p+guides(colour='none',shape='none',fill='none')+theme(axis.title.x=element_blank())
    plots[[yr]] <- p
  }
  p <- wrap_plots(plots,ncol=1,guides='collect')+plot_annotation(tag_levels='A') & theme(legend.position='bottom')
  list(plot=p,support=bind_rows(audits),observations=bind_rows(checks))
}


# 2. Thermal GLMM / GAMM candidates; null retains biological covariates.
thermal_fit <- function(d, model, method='REML') {
  d <- droplevels(as.data.frame(arrange(d,Fish_id,day_numeric)))
  terms <- c('length_100mm','release_location',switch(model,null=NULL,GLMM='delta_temperature',GAMM='s(delta_temperature,k=5,bs="tp")'))
  f <- reformulate(terms,response=yvar)
  warns <- character(); err <- NA_character_
  g <- tryCatch(withCallingHandlers({
    ctrl <- nlme::lmeControl(niterEM=0,msMaxIter=250,msMaxEval=500,returnObject=FALSE)
    if(model=='GAMM') {
      a <- mgcv::gamm(f,data=d,random=list(Fish_id=~1),correlation=nlme::corCAR1(.3,form=~day_numeric|Fish_id),family=gaussian(),method=method,control=ctrl)
    } else {
      a <- list(lme=nlme::lme(fixed=f,data=d,random=~1|Fish_id,correlation=nlme::corCAR1(.3,form=~day_numeric|Fish_id),method=method,control=ctrl),gam=NULL)
    }
    a
  },warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e){err<<-conditionMessage(e);NULL})
  list(fit=g,data=d,model=model,formula=f,warnings=paste(unique(warns),collapse=' | '),error=err)
}
thermal_predict <- function(m,z,standardize=FALSE) {
  if(m$model=='GAMM') return(weekly_predict(m,z,standardize))
  z <- as.data.frame(z); ref <- distinct(as_tibble(m$data),Fish_id,length_100mm,release_location)
  lev <- levels(m$data$release_location); ok <- as.character(z$release_location) %in% lev
  if(standardize) {
    z$length_100mm <- 0; z$release_location <- factor(rep(lev[1],nrow(z)),levels=lev); ok <- rep(TRUE,nrow(z))
  } else z$release_location <- factor(z$release_location,levels=lev)
  tt <- delete.response(terms(m$formula)); b <- nlme::fixef(m$fit$lme); V <- vcov(m$fit$lme)
  ctr <- m$fit$lme$contrasts
  Xfun <- function(a) model.matrix(tt,a,contrasts.arg=ctr)[,names(b),drop=FALSE]
  out <- rep(NA_real_,nrow(z)); if(!any(ok)) return(out)
  X <- Xfun(z[ok,,drop=FALSE])
  if(standardize) {
    a <- z[rep(1L,nrow(ref)),,drop=FALSE]; a$length_100mm <- ref$length_100mm; a$release_location <- factor(ref$release_location,levels=lev)
    X <- sweep(X,2,colMeans(Xfun(a))-X[1,],'+')
    mu <- as.numeric(X%*%b); se <- sqrt(pmax(0,rowSums((X%*%V)*X)))
    return(tibble(predicted=mu,lower=mu-1.96*se,upper=mu+1.96*se))
  }
  out[ok] <- as.numeric(X%*%b); out
}
thermal_daily <- weekly_daily(thermal_data,'thermal')
thermal_weekly <- weekly_aggregate(thermal_daily,'thermal')
thermal_fixed_list <- list(); thermal_basis_list <- list()
thermal_models <- list(); fitlog <- list(); aics <- list(); lags <- list(); spatial <- list(); coeff <- list(); curves <- list(); cvs <- list(); cvlog <- list(); insample <- list(); samples <- list()
set.seed(20261205)
for(yr in c('2024','2025')) {
  daily <- filter(thermal_daily,period==yr); wk <- filter(thermal_weekly,period==yr)
  stopifnot(sum(wk$source_days)==nrow(daily),n_distinct(wk$Fish_id)==n_distinct(daily$Fish_id))
  tags <- distinct(daily,Fish_id,release_location) %>% group_by(release_location) %>% mutate(fold=sample(rep(1:5,length.out=n()),size=n())) %>% ungroup()
  for(unit in c('daily','weekly')) {
    d <- if(unit=='weekly') wk else daily
    samples[[paste(yr,unit)]] <- d %>% group_by(habitat) %>% summarise(rows=n(),fish=n_distinct(Fish_id),source_days=sum(source_days),.groups='drop') %>% mutate(period=yr,unit=unit)
    for(model in c('null','GLMM','GAMM')) {
      key <- paste(yr,unit,model,sep='_'); message('Thermal: ',key)
      meta <- list(period=yr,unit=unit,model=model)
      m <- thermal_fit(d,model); ml <- thermal_fit(d,model,'ML'); g <- m$fit
      fitlog[[key]] <- tibble(!!!meta,success=!is.null(g),warnings=m$warnings,error=m$error,rows=nrow(d),fish=n_distinct(d$Fish_id),rho=if(!is.null(g)) as.numeric(coef(g$lme$modelStruct$corStruct,unconstrained=FALSE)) else NA_real_,residual_scale=if(!is.null(g)) g$lme$sigma else NA_real_)
      aics[[key]] <- tibble(!!!meta,AIC=if(!is.null(ml$fit)) AIC(ml$fit$lme) else NA_real_,ML_warnings=ml$warnings,ML_error=ml$error)
      if(!is.null(g)) {
        thermal_models[[key]] <- m
        a <- as_tibble(m$data); a$normalized <- as.numeric(residuals(g$lme,type='normalized'))
        stopifnot(isTRUE(all.equal(as.numeric(fitted(g$lme))+as.numeric(residuals(g$lme,type='response')),a[[yvar]],tolerance=1e-6,check.attributes=FALSE)))
        lags[[key]] <- mutate(weekly_lags(a,unit),!!!meta); spatial[[key]] <- mutate(weekly_moran(a),!!!meta)
        tt <- if(model=='GAMM') summary(g$gam)$s.table else summary(g$lme)$tTable
        coeff[[key]] <- mutate(as_tibble(as.data.frame(tt),rownames='term'),!!!meta)
        ft <- if(model=='GAMM') summary(g$gam)$p.table else summary(g$lme)$tTable
        thermal_fixed_list[[key]] <- mutate(as_tibble(as.data.frame(ft),rownames='term'),!!!meta)
        if(model=='GAMM') {
          kc <- tryCatch(mgcv::k.check(g$gam),error=function(e) NULL)
          if(!is.null(kc)) thermal_basis_list[[key]] <- mutate(as_tibble(as.data.frame(kc),rownames='term'),!!!meta)
        }
        z <- tibble(delta_temperature=seq(min(d$delta_temperature),max(d$delta_temperature),length.out=300))
        curves[[key]] <- bind_cols(z,thermal_predict(m,z,TRUE)) %>% mutate(!!!meta)
        insample[[key]] <- mutate(daily,observed=.data[[yvar]],predicted=thermal_predict(m,daily,TRUE)$predicted,!!!meta)
      }
      if(thermal_run_cv) for(j in 1:5) {
        test <- filter(daily,Fish_id %in% tags$Fish_id[tags$fold==j]); train <- filter(d,!Fish_id %in% tags$Fish_id[tags$fold==j]); if(!nrow(test)) next
        cm <- thermal_fit(train,model); pe <- NA_character_; pr <- rep(NA_real_,nrow(test))
        if(!is.null(cm$fit)) pr <- tryCatch(thermal_predict(cm,test),error=function(e){pe<<-conditionMessage(e);rep(NA_real_,nrow(test))})
        # Flag extrapolation beyond training temperature range, including weekly fits evaluated on daily rows.
        supported <- test$delta_temperature>=min(train$delta_temperature) & test$delta_temperature<=max(train$delta_temperature)
        cvlog[[paste(key,j)]] <- tibble(!!!meta,fold=j,success=!is.null(cm$fit)&&is.na(pe),warnings=cm$warnings,error=if(is.na(pe)) cm$error else pe)
        cvs[[paste(key,j)]] <- mutate(test,observed=.data[[yvar]],predicted=pr,!!!meta,fold=j,supported=supported)
      }
    }
  }
}
thermal_fit_status <- bind_rows(fitlog); thermal_sample_summary <- bind_rows(samples)
thermal_AIC <- bind_rows(aics) %>% group_by(period,unit) %>% mutate(delta_AIC=if(any(is.finite(AIC))) AIC-min(AIC,na.rm=TRUE) else NA_real_) %>% ungroup()
thermal_fixed <- bind_rows(thermal_fixed_list); thermal_basis <- bind_rows(thermal_basis_list)
thermal_lags <- bind_rows(lags); thermal_spatial <- bind_rows(spatial); thermal_terms <- bind_rows(coeff); thermal_curves <- bind_rows(curves)
thermal_metrics <- function(z,by_habitat=TRUE) {
  groups <- c('period','unit','model',if(by_habitat) 'habitat')
  z %>% group_by(across(all_of(groups))) %>% summarise(n=n(),fish=n_distinct(Fish_id),predicted_days=sum(is.finite(predicted)),bias=mean(predicted-observed,na.rm=TRUE),RMSE=sqrt(mean((predicted-observed)^2,na.rm=TRUE)),correct_sign=100*mean((predicted<0)==(observed<0),na.rm=TRUE),.groups='drop')
}
thermal_habitat_fit <- thermal_metrics(bind_rows(insample)); thermal_cv_status <- bind_rows(cvlog); thermal_cv_predictions <- bind_rows(cvs)
thermal_cv_common <- thermal_cv_overall <- thermal_cv_supported <- thermal_cv_coverage <- thermal_cv_weekly <- tibble()
if(nrow(thermal_cv_predictions)) {
  thermal_cv_coverage <- thermal_cv_predictions %>% group_by(period,unit,model) %>% summarise(n=n(),predicted=sum(is.finite(predicted)),supported=sum(is.finite(predicted)&supported),.groups='drop')
  common <- thermal_cv_predictions %>% group_by(period,Fish_id,env_date) %>% filter(n()==6,n_distinct(paste(unit,model))==6,all(is.finite(predicted))) %>% ungroup()
  thermal_cv_common <- thermal_metrics(common); thermal_cv_overall <- thermal_metrics(common,FALSE)
  # Common weekly-scale assessment: average held-out daily predictions within observed fish-weeks.
  # This is an additional calibration diagnostic, not predictions at mean weekly covariates.
  thermal_cv_weekly <- common %>% mutate(origin=as.Date(if_else(period=='2024','2024-06-01','2025-01-01')),
      week=as.integer(env_date-origin)%/%7L) %>% group_by(period,unit,model,Fish_id,week) %>%
    summarise(observed=mean(observed),predicted=mean(predicted),.groups='drop') %>% thermal_metrics(FALSE)
  thermal_cv_supported <- thermal_metrics(common %>% group_by(period,Fish_id,env_date) %>% filter(all(supported)) %>% ungroup())
}
# Common axes; comparison curves are standardized over equal fish covariates.
xl <- range(c(0,thermal_daily$delta_temperature),finite=TRUE)
yl <- range(c(0,thermal_daily[[yvar]],thermal_curves$lower,thermal_curves$upper),finite=TRUE)
thermal_panel <- function(yr,unit) {
  obs <- filter(if(unit=='weekly') thermal_weekly else thermal_daily,period==yr)
  z <- filter(thermal_curves,period==yr,.data$unit==.env$unit)
  p <- ggplot()+geom_vline(xintercept=0,linetype=2,colour='grey55')+geom_hline(yintercept=10,linetype=3,colour='grey65')+
    geom_point(data=obs,aes(delta_temperature,.data[[yvar]],shape=habitat),colour='grey40',alpha=.5,size=1.5,show.legend=TRUE)+
    geom_ribbon(data=z,aes(delta_temperature,ymin=lower,ymax=upper,fill=model),alpha=.12)+geom_line(data=z,aes(delta_temperature,predicted,colour=model),linewidth=.8)+
    scale_shape_manual(values=c(estuary=16,ocean=17,mixed=15),limits=c('estuary','ocean','mixed'),breaks=c('estuary','ocean','mixed'),labels=c('Estuary','Ocean','Mixed week'),drop=FALSE)+coord_cartesian(ylim=yl)+
    labs(x=expression(Delta*T~(degree*C)),y='Distance from shore (km)',title=paste(yr,unit),colour='Thermal model',fill='Thermal model',shape='Observed habitat')+theme_classic(base_size=12)+manuscript_theme()+
    guides(colour=guide_legend(order=1,nrow=1,title.position='top'),fill=guide_legend(order=1,nrow=1,title.position='top'),shape=guide_legend(order=2,nrow=1,title.position='top'))
  if(!(yr=='2025' && unit=='weekly')) p <- p+guides(colour='none',fill='none',shape='none')
  p+if(yr=='2025') scale_x_reverse(limits=rev(xl)) else scale_x_continuous(limits=xl)
}
figure_thermal_comparison <- wrap_plots(thermal_panel('2024','daily'),thermal_panel('2025','daily'),thermal_panel('2024','weekly'),thermal_panel('2025','weekly'),ncol=2,guides='collect') & theme(legend.position='bottom')

# 3. Additive models: weekly primaries, daily and basis/independence sensitivity.
final_daily <- list(additive=weekly_daily(additive_data,'additive'))
final_weekly <- lapply(names(final_daily),function(x) weekly_aggregate(final_daily[[x]],x)); names(final_weekly)<-names(final_daily)
final_models <- list(); statuses<-list(); lags<-list(); spatial<-list(); smooths<-list(); basis<-list(); cv<-list(); cvstatus<-list(); samples<-list(); predrows<-list(); fixed<-list()
set.seed(20261205)
for(kind in names(final_daily)) for(yr in c('2024','2025')) {
  daily <- filter(final_daily[[kind]],period==yr); wk<-filter(final_weekly[[kind]],period==yr)
  stopifnot(sum(wk$source_days)==nrow(daily),n_distinct(wk$Fish_id)==n_distinct(daily$Fish_id))
  tags <- distinct(daily,Fish_id,release_location) %>% group_by(release_location) %>% mutate(fold=sample(rep(1:5,length.out=n()),size=n())) %>% ungroup()
  kk<-if(kind=='additive' && yr=='2025') 7L else 5L
  for(unit in c('daily','weekly')) {
    d<-if(unit=='weekly') wk else daily
    samples[[paste(kind,yr,unit)]]<-d %>% group_by(habitat) %>% summarise(rows=n(),fish=n_distinct(Fish_id),source_days=sum(source_days),.groups='drop') %>% mutate(kind=kind,period=yr,unit=unit)
    ks<-if(unit=='weekly' && weekly_run_basis) sort(unique(c(kk,5L,7L,10L))) else kk
    for(k in ks) for(engine in if(k==kk) c('CAR1','independent') else 'CAR1') {
      key<-paste(kind,yr,unit,k,engine,sep='_'); message('Fitting ',key)
      m<-weekly_fit(d,kind,k,engine); g<-m$fit
      statuses[[key]]<-tibble(kind=kind,period=yr,unit=unit,k=k,engine=engine,success=!is.null(g),warnings=m$warnings,error=m$error,fish=n_distinct(d$Fish_id),rows=nrow(d),source_days=sum(d$source_days))
      if(is.null(g)) next
      final_models[[key]]<-m
      a<-as_tibble(m$data); a$conditional<-as.numeric(fitted(g$lme)); a$normalized<-as.numeric(residuals(g$lme,type='normalized'))
      stopifnot(isTRUE(all.equal(a$conditional+as.numeric(residuals(g$lme,type='response')),a[[yvar]],tolerance=1e-6,check.attributes=FALSE)))
      meta<-list(kind=kind,period=yr,unit=unit,k=k,engine=engine)
      lg<-weekly_lags(a,unit); lags[[key]]<-mutate(lg,!!!meta)
      spatial[[key]]<-mutate(weekly_moran(a),!!!meta)
      statuses[[key]]<-mutate(statuses[[key]],rho=if(engine=='CAR1') as.numeric(coef(g$lme$modelStruct$corStruct,unconstrained=FALSE)) else NA_real_,adjusted_R2=summary(g$gam)$r.sq,residual_scale=g$lme$sigma)
      ss<-as.data.frame(summary(g$gam)$s.table); ss$term<-rownames(ss); smooths[[key]]<-mutate(as_tibble(ss),!!!meta)
      ff<-as.data.frame(summary(g$gam)$p.table); ff$term<-rownames(ff); fixed[[key]]<-mutate(as_tibble(ff),!!!meta)
      # k.check on the GAM component is exploratory; it does not whiten CAR1 residuals.
      kc<-tryCatch(mgcv::k.check(g$gam),error=function(e) NULL)
      if(!is.null(kc)){kc<-as.data.frame(kc);kc$term<-rownames(kc);basis[[key]]<-mutate(as_tibble(kc),!!!meta)}
      predrows[[key]]<-mutate(daily,observed=.data[[yvar]],predicted=weekly_predict(m,daily,TRUE)$predicted,!!!meta)
      if(weekly_run_cv && k==kk) for(j in 1:5) {
        test<-filter(daily,Fish_id %in% tags$Fish_id[tags$fold==j]); train<-filter(d,!Fish_id %in% tags$Fish_id[tags$fold==j]); if(!nrow(test)) next
        cm<-weekly_fit(train,kind,k,engine); pr<-rep(NA_real_,nrow(test)); pe<-NA_character_
        if(!is.null(cm$fit)) pr<-tryCatch(weekly_predict(cm,test),error=function(e){pe<<-conditionMessage(e);rep(NA_real_,nrow(test))})
        cvstatus[[paste(key,j)]]<-tibble(!!!meta,fold=j,success=!is.null(cm$fit)&&is.na(pe),warnings=cm$warnings,error=if(is.na(pe)) cm$error else pe)
        cv[[paste(key,j)]]<-mutate(test,observed=.data[[yvar]],predicted=pr,!!!meta,fold=j)
      }
    }
  }
}
final_fit_status<-bind_rows(statuses); final_sample_summary<-bind_rows(samples); final_lags<-bind_rows(lags); final_spatial<-bind_rows(spatial); final_smooths<-bind_rows(smooths); final_fixed<-bind_rows(fixed); final_basis<-bind_rows(basis)
final_daily_predictions<-bind_rows(predrows); final_habitat_fit<-weekly_metrics(final_daily_predictions)
final_cv_status<-bind_rows(cvstatus); final_cv_predictions<-bind_rows(cv); final_cv_coverage<-tibble(); final_cv_common<-tibble()
if(nrow(final_cv_predictions)) {
  final_cv_coverage<-final_cv_predictions %>% group_by(kind,period,unit,engine,k) %>% summarise(n=n(),predicted=sum(is.finite(predicted)),.groups='drop')
  # Compare daily and weekly CAR1 on exactly the same held-out daily rows.
  common<-final_cv_predictions %>% filter(engine=='CAR1') %>% group_by(kind,period,Fish_id,env_date) %>% filter(n()==2,n_distinct(unit)==2,all(is.finite(predicted))) %>% ungroup()
  final_cv_common<-weekly_metrics(common)
}

# 4. Primary candidates and final figures. No old prediction objects are reused.
additive_primary <- final_fit_status %>% filter(kind=='additive',unit=='weekly',engine=='CAR1',
    (period=='2024' & k==5L) | (period=='2025' & k==7L)) %>%
  mutate(key=paste(kind,period,unit,k,engine,sep='_'))
thermal_primary <- thermal_fit_status %>% filter(unit=='weekly',model==unname(thermal_primary_choice[period])) %>%
  mutate(kind='thermal',engine='CAR1',k=if_else(model=='GAMM',5L,NA_integer_),key=paste(period,unit,model,sep='_'))
final_primary <- bind_rows(thermal_primary,mutate(additive_primary,model='GAMM'))
print(final_primary,n=Inf,width=Inf)
if(nrow(final_primary)!=4L || !all(final_primary$success)) stop('Primary candidate failed. Inspect thermal_fit_status and final_fit_status.')
final_primary_models <- c(thermal_models[thermal_primary$key],final_models[additive_primary$key])
final_primary_smooths <- bind_rows(
  thermal_terms %>% semi_join(filter(thermal_primary,model=='GAMM'),by=c('period','unit','model')) %>% mutate(kind='thermal'),
  semi_join(final_smooths,additive_primary,by=c('kind','period','unit','k','engine')))
final_primary_fixed <- bind_rows(
  thermal_fixed %>% semi_join(thermal_primary,by=c('period','unit','model')) %>% mutate(kind='thermal'),
  semi_join(final_fixed,additive_primary,by=c('kind','period','unit','k','engine')))
final_primary_lags <- bind_rows(
  thermal_lags %>% semi_join(thermal_primary,by=c('period','unit','model')) %>% mutate(kind='thermal'),
  semi_join(final_lags,additive_primary,by=c('kind','period','unit','k','engine')))
final_primary_spatial <- bind_rows(
  thermal_spatial %>% semi_join(thermal_primary,by=c('period','unit','model')) %>% mutate(kind='thermal'),
  semi_join(final_spatial,additive_primary,by=c('kind','period','unit','k','engine')))
final_primary_samples <- bind_rows(
  thermal_sample_summary %>% filter(unit=='weekly') %>% mutate(kind='thermal'),
  final_sample_summary %>% filter(unit=='weekly'))

# 4a. Weekly thermal primary curves; show the alternative in the comparison figure.
final_thermal_predictions <- thermal_curves %>% semi_join(thermal_primary,by=c('period','unit','model'))
figure_thermal_weekly_comparison <- wrap_plots(thermal_panel('2024','weekly'),thermal_panel('2025','weekly'),ncol=1,guides='collect') & theme(legend.position='bottom')
# Shared axes include all plotted observations and both primary confidence bands.
fx <- range(c(0,thermal_weekly$delta_temperature),finite=TRUE)
fy <- range(c(0,thermal_weekly[[yvar]],final_thermal_predictions$lower,final_thermal_predictions$upper),finite=TRUE)
primary_thermal_panel <- function(yr) {
  obs <- filter(thermal_weekly,period==yr)
  z <- filter(final_thermal_predictions,period==yr)
  p <- ggplot()+geom_vline(xintercept=0,linetype=2,colour='grey55')+
    geom_hline(yintercept=10,linetype=3,colour='grey65')+
    geom_ribbon(data=z,aes(delta_temperature,ymin=lower,ymax=upper),fill='#377EB8',alpha=.20)+
    geom_point(data=obs,aes(delta_temperature,.data[[yvar]],shape=habitat,colour=habitat),size=1.6,alpha=.8,show.legend=TRUE)+
    geom_line(data=z,aes(delta_temperature,predicted),colour='#145A86',linewidth=.9)+
    observed_habitat_scales()+coord_cartesian(ylim=fy)+
    labs(x=expression(Delta*T~(ocean-estuary)~(degree*C)),y='Distance from shore (km)',
         title=if(yr=='2024') 'Emigration (2024)' else 'Immigration (2025)')+
    theme_classic(base_size=12)+manuscript_theme()+
    guides(colour=guide_legend(nrow=1,title.position='top'),shape=guide_legend(nrow=1,title.position='top'))
  if(yr=='2024') p <- p+guides(colour='none',shape='none')+theme(axis.title.x=element_blank())
  p+if(yr=='2025') scale_x_reverse(limits=rev(fx)) else scale_x_continuous(limits=fx)
}
figure_1 <- wrap_plots(primary_thermal_panel('2024'),primary_thermal_panel('2025'),ncol=1,guides='collect')+plot_annotation(tag_levels='A') & theme(legend.position='bottom')

# 4b. Additive surfaces use the refitted weekly models and observed weekly support.
additive_grids <- list(); additive_obs <- list(); partials <- list()
for(i in seq_len(nrow(additive_primary))) {
  r <- additive_primary[i,]; m <- final_models[[r$key]]; d <- as_tibble(m$data)
  z <- expand.grid(photoperiod=seq(min(d$photoperiod),max(d$photoperiod),length.out=200),
                   habitat_salinity=seq(min(d$habitat_salinity),max(d$habitat_salinity),length.out=200))
  additive_grids[[r$key]] <- bind_cols(as_tibble(z),weekly_predict(m,z,TRUE)) %>%
    mutate(period=r$period,model_key=r$key,
      supported=!mgcv::exclude.too.far(photoperiod,habitat_salinity,d$photoperiod,d$habitat_salinity,dist=.10),
      outside_observed_range=predicted<min(d[[yvar]])|predicted>max(d[[yvar]]))
  additive_obs[[r$key]] <- d
  for(v in c('photoperiod','habitat_salinity')) {
    z <- d[rep(1L,200),,drop=FALSE]
    for(w in c('photoperiod','habitat_salinity')) z[[w]] <- median(d[[w]])
    z[[v]] <- seq(min(d[[v]]),max(d[[v]]),length.out=200)
    q <- predict(m$fit$gam,newdata=z,type='terms',se.fit=TRUE,terms=paste0('s(',v,')'))
    partials[[paste(r$key,v)]] <- tibble(period=r$period,term=v,x=z[[v]],effect=as.numeric(q$fit),
      lower=as.numeric(q$fit)-1.96*as.numeric(q$se.fit),upper=as.numeric(q$fit)+1.96*as.numeric(q$se.fit))
  }
}
final_additive_predictions <- bind_rows(additive_grids)
additive_display <- plot_additive(final_additive_predictions,bind_rows(additive_obs))
figure_2 <- additive_display$plot; final_support <- additive_display$support
final_partial_effects <- bind_rows(partials)
figure_partial_effects <- ggplot(final_partial_effects,aes(x,effect))+geom_hline(yintercept=0,linetype=2,colour='grey60')+
  geom_ribbon(aes(ymin=lower,ymax=upper),fill='#377EB8',alpha=.2)+geom_line(colour='#145A86')+
  facet_wrap(vars(period,term),scales='free',ncol=2,labeller=labeller(term=c(photoperiod='Photoperiod',habitat_salinity='Bottom salinity')))+theme_classic()+manuscript_theme()+labs(x='Predictor value',y='Centered effect (km)')
figure_weekly_residual_lags <- ggplot(filter(final_primary_lags,is.finite(r)),aes(lag,r,size=pairs))+
  geom_hline(yintercept=0,linetype=2)+geom_point()+facet_grid(kind~period)+theme_classic()+manuscript_theme()+
  labs(x='Elapsed-day lag (days)',y='Residual correlation',size='Pairs')

# 5. Inspect all selection evidence before reporting final inference.
print(excluded_overwintering,n=Inf); print(final_primary_samples,n=Inf)
print(thermal_AIC,n=Inf,width=Inf); print(thermal_cv_overall,n=Inf,width=Inf)
print(thermal_cv_common,n=Inf,width=Inf); print(thermal_cv_status,n=Inf)
print(final_primary_smooths,n=Inf,width=Inf); print(final_primary_fixed,n=Inf,width=Inf)
print(final_primary_lags,n=Inf); print(final_primary_spatial,n=Inf)
print(final_basis,n=Inf); print(thermal_basis,n=Inf); print(final_support)
print(figure_1); print(figure_2); print(figure_thermal_weekly_comparison)

# Explicit export function: vector PDF, no automatic file writes on source().
export_manuscript_pdfs <- function(directory='manuscript_figures',width=4.25,height=6,
                                   diagnostic_width=5) {
  stopifnot(width>0,height>0,width<=5,height<=6,
            diagnostic_width>0,diagnostic_width<=5)
  dir.create(directory,showWarnings=FALSE,recursive=TRUE)
  figs <- list(figure_1=figure_1,figure_2=figure_2,
    figure_thermal_comparison=figure_thermal_comparison,
    figure_thermal_weekly_comparison=figure_thermal_weekly_comparison,
    figure_partial_effects=figure_partial_effects,
    figure_weekly_residual_lags=figure_weekly_residual_lags)
  for(nm in names(figs)) {
    # Keep multi-column diagnostics wider so 12-point labels remain legible.
    w <- if(nm %in% c('figure_thermal_comparison','figure_partial_effects',
                      'figure_weekly_residual_lags')) diagnostic_width else width
    ggplot2::ggsave(file.path(directory,paste0(nm,'.pdf')),plot=figs[[nm]],
      device=grDevices::cairo_pdf,width=w,height=height,units='in',bg='white',scale=1)
  }
  invisible(file.path(directory,paste0(names(figs),'.pdf')))
}
# Preview at the intended physical aspect ratio rather than the RStudio plot pane.
preview_manuscript_figure <- function(plot=figure_2,width=4.25,height=6) {
  grDevices::dev.new(width=width,height=height,noRStudioGD=TRUE)
  print(plot)
  invisible(plot)
}
# Run explicitly after inspecting figures:
# preview_manuscript_figure(figure_2)
# export_manuscript_pdfs()
