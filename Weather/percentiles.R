# The calculation of the interannual day-of-year -quartiles is done here.
PATH <- '~/Desktop/Perhosten_kesa/Data/weather-covariates-1998-2023.csv'

dt <- fread(PATH)
dt$Date <- as.IDate(dt$Date)

calculate_percentiles <- function(dt, window) {
  required_cols = c('Date', 'meanTemp', 'minTemp', 'maxTemp', 'precipitation', 'snow')
  missing <- setdiff(required_cols, names(dt))

  if (length(missing) > 0L) {
    stop( 'Missing required columns: ', paste(missing, collapse = ', ') )
  }

  nacounts <- colSums(is.na.data.frame(dt))
  if (any(nacounts > 0L)) {
    nacols <- names(nacounts)[nacounts > 0L]
    nacounts <- nacounts[nacounts > 0L]
    warning(
      'NA values detected. They will be ignored in the index calculations: ',
      paste(sprintf("%s (%d)", nacols, nacounts), collapse = ", ")
    )
  }

  dt <- dt[, doy:=yday(Date)]
  days_in_year <- 365L

  percentiles <- vector('list', 365L)

  subs <- vector('list', 365L)

  for (d in 1L:365L) {
    lower <- d - window
    upper <- d + window

    sub <- dt[
      (doy >= lower & doy <= upper) |
        (lower < 1L & doy >= days_in_year + lower) |
        (upper > days_in_year & doy <= upper - days_in_year)
    ]

    percentiles[[d]] <- list(
      doy = d,
      TN10th = quantile(sub$minTemp, 0.1, na.rm = TRUE, names=FALSE),
      TN90th = quantile(sub$minTemp, 0.9, na.rm = TRUE, names=FALSE),
      TX10th = quantile(sub$maxTemp, 0.1, na.rm = TRUE, names=FALSE),
      TX90th = quantile(sub$maxTemp, 0.9, na.rm = TRUE, names=FALSE),
      TX50th = quantile(sub$maxTemp, 0.5, na.rm = TRUE, names=FALSE),
      RR95th = quantile(sub$precipitation, 0.95, na.rm=TRUE, names=FALSE),
      RR99th = quantile(sub$precipitation, 0.99, na.rm=TRUE, names=FALSE),
      SNOW10th = quantile(sub$snow, 0.1, na.rm = TRUE, names=FALSE),
      SNOW50th = quantile(sub$snow, 0.5, na.rm = TRUE, names=FALSE),
      SNOW90th = quantile(sub$snow, 0.9, na.rm = TRUE, names=FALSE)
    )
  }

  return(data.table::rbindlist(percentiles))
}

split_dt <- split(dt, by = 'SiteID')

results <- purrr::map(split_dt, calculate_percentiles, window = 5)

saveRDS(results, 'percentiles365.rds')
