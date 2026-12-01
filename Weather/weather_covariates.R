library(dplyr)
library(data.table)

setwd('~/Desktop/Perhosten_kesa/Weather/')

source('indices.R')

siteyear <- function(dt,
                     siteid = NULL,
                     year = NULL,
                     interval = NULL) {

  out <- dt[.(siteid), on = 'SiteID', nomatch = 0L]

  if (nrow(out) == 0L) {
    warning('No weather data found for SiteID: ', paste(siteid, collapse = ', '))
    return(data.table())
  }

  if (is.null(interval)) {
    out <- dt[.(siteid, year), on = c('SiteID', 'Year'), nomatch = 0L]

    return(out)
  }

  if (any(is.na(interval))) {

    return(data.table())
  }

  if (interval[1] <= interval[2]) {

    out <- dt[.(siteid, year), on = c('SiteID', 'Year'), nomatch = 0L][
      between(doy, interval[1], interval[2])
    ]

    return(out)
  }

  out <- rbind(
      dt[.(siteid, year), on = c('SiteID', 'Year'), nomatch = 0L][doy >= interval[1]],
      dt[.(siteid, year + 1), on = c('SiteID', 'Year'), nomatch = 0L][doy <= interval[2]]
    )

  if (nrow(out) == 0L) {
    warning('Returning an empty table for siteyear: ',
            sprintf('SiteID %d Year %d (Interval %d–%d)',
                    siteid, year, interval[1], interval[2]))
  }

  return(out)
}

compute_variables <- function(
    dt,
    Feb29th=FALSE) {

  if (nrow(dt) == 0L) {
    return(setNames(as.list(rep(NA, length(indices))),
                    names(indices)))
  }

  required_cols = c('Date', 'meanTemp', 'minTemp', 'maxTemp', 'precipitation',
                    'snow')

  missing <- setdiff(required_cols, names(dt))

  if (length(missing) > 0) {
    stop(
      'Missing required columns: ',
      paste(missing, collapse = ', ')
    )
  }

  nacounts <- colSums(is.na(dt))

  if (any(nacounts > 0)) {
    nacols <- names(nacounts)[nacounts > 0]
    nacounts <- nacounts[nacounts > 0]
    warning(
      'NA values detected.\n',
      'Rows containing missing values will be removed before computing the indices.\n',
      paste(sprintf("%s (%d)", nacols, nacounts), collapse = ", ")
    )
    dt <- na.omit(dt, cols=nacols)
  }

  as.list(purrr::map_dbl(indices, \(f) f$fun(dt)))
}

generate_weather_covariates <- function(wide,
                                        weather_dt,
                                        start_col  = 'start',
                                        end_col = 'end') {

  n <- nrow(wide)
  covariates <- vector('list', n)
  left  <- wide[[start_col]]
  right <- wide[[end_col]]

  pb <- progress::progress_bar$new(
    total = n,
    format = '[:bar] :current/:total (:percent) :species'
  )

  for (i in seq_len(n)) {

    pb$tick(tokens = list(species = wide$Species[i]))

    subset <- siteyear(
      weather_dt,
      wide$SiteID[i],
      wide$Year[i],
      c(left[i], right[i])
    )

    if (nrow(subset) == 0L) {
      warning('Generating NAs for covariates to: ',
              sprintf('%s %d %d',
                      wide$Species[i],
                      wide$SiteID[i],
                      wide$Year[i])
      )
    }

    covariates[[i]] <- compute_variables(subset)
  }

  covariates <- rbindlist(covariates, fill = TRUE)
  cbind(wide, covariates)
}

# within-year: Position_0 -> Position_1, same Year
prepare_summer <- function(peaks_dt) {

  bivoltine <- peaks_dt[Vol_maxFIN == 2]
  trivoltine <- peaks_dt[Vol_maxFIN == 3]

  trivoltine_pseudo <- rbind(
    trivoltine[Gen %in% c(0, 1)][
      , `:=`(
        Species = paste0(Species, ' 1'),
        Gen = Gen
      )
    ],
    trivoltine[Gen %in% c(1, 2)][
      , `:=`(
        Species = paste0(Species, ' 2'),
        Gen = Gen - 1
      )
    ]
  )

  multivoltine <- rbind(bivoltine, trivoltine_pseudo)

  wide <- dcast(multivoltine,
                Species + SiteID + Year + Vol_maxFIN ~ Gen,
                value.var = setdiff(colnames(peaks_dt),
                                    c('Species', 'SiteID', 'Year', 'Gen', 'Vol_maxFIN')))
  wide[, `:=`(start = Position_0, end = Position_1)]
  wide
}

# winter/between-year: Position_1 (or Position_0 if univoltine) -> next
# year's Position_0
prepare_winter <- function(peaks_dt) {
  peaks_dt <- peaks_dt[, c('Year1', 'Year2') := tstrsplit(gsub('[()]', '', YearPair), ', ',
                                                             fixed = TRUE,
                                                             type.convert = TRUE)]

  na_keys <- unique(peaks_dt[is.na(Position), .(Species, SiteID, Year1, Year2)])
  peaks_dt <- peaks_dt[!na_keys, on = .(Species, SiteID, Year1, Year2)]

  univoltine <- peaks_dt[Vol_maxFIN == 1]
  bivoltine <- peaks_dt[Vol_maxFIN == 2]
  trivoltine <- peaks_dt[Vol_maxFIN == 3]

  trivoltine_pseudo <- rbind(
    trivoltine[Gen %in% c(0, 1)][
      , `:=`(
        Species = paste0(Species, ' 1'),
        Gen = Gen
      )
    ],
    trivoltine[Gen %in% c(1, 2)][
      , `:=`(
        Species = paste0(Species, ' 2'),
        Gen = Gen - 1
      )
    ]
  )

  all <- rbind(univoltine, bivoltine, trivoltine_pseudo)

  all[, Endpoint := fifelse(Year == Year1, 'Year1', 'Year2')]

  wide <- dcast(all,
                Species + SiteID + Year1 + Year2 + Vol_maxFIN ~ Gen + Endpoint,
                value.var = setdiff(colnames(peaks_dt),
                                    c('Species', 'SiteID', 'Year', 'Year1', 'Year2', 'YearPair', 'Vol_maxFIN', 'Gen')))

  wide[, `:=`(
    start  = 305, # Hydrological year starts from November 1st (doy 305) but here is October 1st (doy 274) used.
    end = 120 # April 30th
  )]

  # generate_weather_covariates() expects a "Year" column, which in the winter case is Year1.
  # (This is in tune with siteyear()'s logic in the case interval[1] > interval[2])
  setnames(wide, 'Year1', 'Year')

  wide
}

# within-year for boloria celestre: Left_0 -> Right_0, same Year
prepare_summer_bc <- function(peaks_dt) {
  
  bivoltine <- peaks_dt[Vol_maxFIN == 2]
  trivoltine <- peaks_dt[Vol_maxFIN == 3]
  
  trivoltine_pseudo <- rbind(
    trivoltine[Gen %in% c(0, 1)][
      , `:=`(
        Species = paste0(Species, ' 1'),
        Gen = Gen
      )
    ],
    trivoltine[Gen %in% c(1, 2)][
      , `:=`(
        Species = paste0(Species, ' 2'),
        Gen = Gen - 1
      )
    ]
  )
  
  multivoltine <- rbind(bivoltine, trivoltine_pseudo)
  
  wide <- dcast(multivoltine,
                Species + SiteID + Year + Vol_maxFIN ~ Gen,
                value.var = setdiff(colnames(peaks_dt),
                                    c('Species', 'SiteID', 'Year', 'Gen', 'Vol_maxFIN')))
  wide[, `:=`(start = Left_0, end = Right_1)]
  wide
}

pipeline <- function() {
  suffixes = c('_combined_fO.csv',
               '_combined_fS.csv',
               '_O.csv',
               '_S.csv')
  weather_dt <- data.table::fread('../Data/weather-covariates-1998-2023.csv')

  weather_dt$Date <- as.IDate(weather_dt$Date)
  weather_dt <- weather_dt[, doy:=yday(Date)]

  weather_dt <- weather_dt[!(month(Date) == 2L & mday(Date) == 29L)]
  weather_dt <- weather_dt[lubridate::leap_year(Date) & month(Date) > 2L, doy := doy -1L]

  setkey(weather_dt, SiteID, Year, doy)

  for (suffix in suffixes) {
    path <- paste0('../Data/peaks_summer_postprocessed', suffix)
    peaks_dt <- data.table::fread(path)

    wide_summer <- prepare_summer(peaks_dt)

    cat(paste0('Generating weather covariates for ', path, '\n'))
    result <- generate_weather_covariates(wide_summer, weather_dt)
    data.table::fwrite(result, paste0('../Data/peaks_and_covariates_summer_bc', suffix))

    #########################

    # path <- paste0('../Data/peaks_winter_postprocessed', suffix)
    # peaks_dt <- data.table::fread(path)
    # 
    # wide_winter <- prepare_winter(peaks_dt)
    # 
    # cat(paste0('Generating weather covariates for ', path, '\n'))
    # result <- generate_weather_covariates(wide_winter, weather_dt)
    # data.table::fwrite(result, paste0('../Data/peaks_and_covariates_winter', suffix))
  }
}

pipeline()
