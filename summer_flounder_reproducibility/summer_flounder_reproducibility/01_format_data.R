# 01 | Format telemetry and environmental data
# Set the working directory to the downloaded repository before running.

#required raw_data files:
#20m_bottom_temp_2025.csv
#det_env.rds
#env_output.rds",
#sf_tagging_metadata.csv
#station_lookup.xlsx

#working directory set to /summer_flounder_reproducibility
setwd("T:/Personal Folders/Chase Wunder/summer_flounder_reproducibility_condensed/summer_flounder_reproducibility")

#packages
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(suncalc)
})

root <- "raw_data"
data_dir <- "data"
dir.create(data_dir, showWarnings = FALSE)
required <- c("det_env.rds", "env_output.rds", "sf_tagging_metadata.csv",
              "station_lookup.xlsx", "20m_bottom_temp_2025.csv")
stopifnot(all(file.exists(file.path(root, required))))

excluded_ids <- c('GB_07','B_02','GB_11')
norm <- function(x) str_squish(str_to_lower(as.character(x)))
unique_key <- function(x, keys) {
  stopifnot(!anyNA(x[keys]), !anyDuplicated(x[keys]))
}
# Length at tagging (mm)
length_meta <- read_csv(file.path(root, 'sf_tagging_metadata.csv'), show_col_types=FALSE) %>%
  transmute(animal_id=str_trim(as.character(Fish_id)), length_mm=as.numeric(length_mm),
            metadata_release_date=as.Date(substr(UTC_release_date_time,1,10)))
unique_key(length_meta,'animal_id')

# sunrise-to-sunset day length
LAT <- 39.66; LON <- -74.25; TZ <- 'America/New_York'
photo_times <- suncalc::getSunlightTimes(date=seq(as.Date('2024-01-01'),as.Date('2025-12-31'),by='day'),lat=LAT,lon=LON,keep=c('sunrise','sunset'),tz=TZ) %>%
  mutate(photoperiod=as.numeric(difftime(sunset,sunrise,units='hours')))
photo <- select(photo_times,date,photoperiod)
unique_key(photo,'date')
stopifnot(nrow(photo)==731L,all(is.finite(photo$photoperiod)),all(between(photo$photoperiod,8,16)),all(as.Date(photo_times$sunrise,tz=TZ)==photo$date),all(as.Date(photo_times$sunset,tz=TZ)==photo$date))

# receiver station lookup 
lookup_file <- 'station_lookup.xlsx'
lookup <- read_excel(file.path(root, lookup_file)) %>%
  transmute(station = norm(station), lookup_area = norm(inlet_name),
            immigration_inlet = lookup_area) %>% distinct()
unique_key(lookup, 'station')
bottom <- read_csv(file.path(root, '20m_bottom_temp_2025.csv'), show_col_types = FALSE) %>%
  mutate(date = as.Date(date), immigration_inlet = norm(inlet_name)) %>%
  select(-inlet_name)
unique_key(bottom, c('date', 'immigration_inlet'))
stopifnot(all(lookup$immigration_inlet %in% bottom$immigration_inlet))

# mean environmental
env <- readRDS(file.path(root, 'env_output.rds')) %>%
  as_tibble() %>% mutate(date = as.Date(datetimestamp, tz='UTC')) %>%
  group_by(date) %>% summarise(bay_temp_mean = mean(temp.x), .groups = 'drop')

# Exclude release records
det_raw <- readRDS(file.path(root, 'det_env.rds')) %>% as_tibble()
# check UTC consistency where timestamps are available.
if(inherits(det_raw$datetimestamp,'POSIXt')) {
  checked <- det_raw %>% filter(norm(receiver_sn)!='release', !is.na(datetimestamp), !is.na(date))
  if(any(as.Date(checked$date)!=as.Date(checked$datetimestamp,tz='UTC'))) stop('Stored detection dates disagree with UTC timestamps; inspect before final run.')
}

release_dates <- det_raw %>% filter(norm(receiver_sn)=='release', !is.na(date)) %>%
  transmute(animal_id=as.character(Fish_id), release_date=as.Date(date)) %>%
  group_by(animal_id) %>% summarise(release_date=min(release_date),.groups='drop')
det <- det_raw %>%
  transmute(animal_id = as.character(Fish_id), date = as.Date(date),
            timestamp = datetimestamp, station = norm(station),
            receiver_sn = as.character(receiver_sn), spatial,
            release_location = norm(release_location), emmigration, immigration) %>%
  filter(!is.na(animal_id), !animal_id %in% excluded_ids,
         !is.na(timestamp), !is.na(date), spatial == 'estuary',
         is.na(receiver_sn) | norm(receiver_sn) != 'release')
# verify conistent tagging location per fish
release <- det %>% filter(!is.na(release_location), release_location != '') %>%
  distinct(animal_id, release_location)
unique_key(release, 'animal_id')

build_phase <- function(phase, start, end, classification) {
  start <- as.Date(start); end <- as.Date(end)
  candidates <- det %>% filter(between(date, start, end), .data[[classification]] %in% c(1,2))
  # check first/last timestamps before assigning an inlet.
  ties <- candidates %>% group_by(animal_id) %>%
    filter(timestamp == if (phase == 'imm') min(timestamp) else max(timestamp)) %>%
    ungroup() %>% left_join(lookup, by = 'station') %>%
    transmute(animal_id, event_date = date, timestamp, station, lookup_area,
              immigration_inlet, classification = .data[[classification]]) %>% distinct()
  if (!nrow(ties)) stop('No events: ', phase)
  if (phase == 'imm') {
    bad <- ties %>% group_by(animal_id) %>%
      filter(any(is.na(immigration_inlet)) | n_distinct(immigration_inlet) != 1L) %>% ungroup()
    if (nrow(bad)) stop('Ambiguous or missing first-detection inlet assignment')
  }
  events <- ties %>% arrange(animal_id, station) %>% distinct(animal_id, .keep_all = TRUE) %>%
    left_join(release, by = 'animal_id') %>% left_join(release_dates,by='animal_id') %>%
    left_join(length_meta,by='animal_id') %>%
    mutate(release_date=coalesce(metadata_release_date,release_date)) %>%
    mutate(entry_date=if(phase=='em') pmax(start,coalesce(release_date,start)) else start)
  if(any(!is.finite(events$length_mm) | events$length_mm<=0)) stop('Missing or invalid tagging length: ',phase,'')
  if(phase=='em' && anyNA(events$release_date)) warning('Missing release pseudo-record for some fish; assumed study start.')
  if(any(events$entry_date>events$event_date)) stop('Risk entry follows event')
  if (anyNA(events$release_location)) stop('Missing tagging location: ', phase)
  # check stop
  if (phase == 'imm' && any(events$event_date > max(bottom$date)))
    stop('Immigration event after bottom temperature coverage; extend temperature record.')
  if (phase == 'imm') end <- min(end, max(bottom$date))
  days <- crossing(animal_id = events$animal_id, date = seq(start, end, by = 'day')) %>%
    left_join(events, by = 'animal_id') %>%
    mutate(presence = as.integer(date >= event_date),
           animal_id = factor(animal_id), release_location = factor(release_location)) %>%
    left_join(photo, by = 'date') %>% left_join(env, by = 'date')
  if (phase == 'imm') days <- days %>% left_join(bottom, by = c('date','immigration_inlet'))
  unique_key(days, c('animal_id','date'))
  # Full year for prediction; fitting stops at the migration event.
  keep <- c("animal_id", "date", "entry_date", "event_date", "presence",
            "release_location", "length_mm", "immigration_inlet", "classification",
            "photoperiod", "bay_temp_mean", if (phase == "imm") "bottom_temp_20m_c")
  full <- select(days, all_of(keep))
  risk <- full %>% filter(date >= entry_date, date <= event_date)
  stopifnot(sum(risk$presence) == nrow(events),
            all(risk$presence == as.integer(risk$date == risk$event_date)))
  list(risk = risk, full = full)
}

# modeleling windows and final checks
em <- build_phase("em", "2024-06-01", "2024-12-31", "emmigration")
imm <- build_phase("imm", "2025-01-01", "2025-07-01", "immigration")
stopifnot(n_distinct(em$risk$animal_id) == 61L, nrow(em$risk) == 5226L,
          max(em$risk$event_date) == as.Date("2024-12-04"), nrow(em$full) == 13054L,
          n_distinct(imm$risk$animal_id) == 41L, nrow(imm$risk) == 5342L,
          max(imm$risk$event_date) == as.Date("2025-06-24"), nrow(imm$full) == 7462L)

# keep saved CSVs if identical 
# preserves the archived bootstrap's input checksums .
save_data <- function(x, path) {
  if (file.exists(path)) {
    tmp <- tempfile(fileext = ".csv")
    write_csv(x, tmp)
    old <- read_csv(path, show_col_types = FALSE)
    new <- read_csv(tmp, show_col_types = FALSE)
    unlink(tmp)
    if (!isTRUE(all.equal(as.data.frame(old), as.data.frame(new),
                          check.attributes = FALSE, tolerance = 1e-12))) {
      write_csv(x, sub("[.]csv$", "_rebuilt.csv", path))
      stop("Rebuilt data differ from the published inputs: ", path,
           ". Compare the _rebuilt.csv before replacing any archived data.")
    }
  } else write_csv(x, path)
}

validation <- imap_dfr(list(em = em, imm = imm), function(x, phase) {
  save_data(x$risk, file.path(data_dir, paste0(phase, "_fish_days.csv")))
  save_data(x$full, file.path(data_dir, paste0(phase, "_prediction_calendar.csv")))
  tibble(phase = phase, fish = n_distinct(x$risk$animal_id), risk_rows = nrow(x$risk),
         prediction_rows = nrow(x$full), first_calendar_date = min(x$full$date),
         last_calendar_date = max(x$full$date), last_event = max(x$risk$event_date),
         events = sum(x$risk$presence), risk_calendar_agreement = TRUE)
})
write_csv(validation, file.path(data_dir, "validation_summary.csv"))
