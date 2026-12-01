# https://www.climdex.org/learn/indices/
# Excluded: CDDcoldn, HDDheatn, SPI, SPEI, TXbdTNbd
# For R95p, R99p, R95pTOT and R99pTOT the calculation of the percentiles are
# done with the day-of-year approach, which is not the ETCCDI definition for
# these. However ETCCDI uses similar logic for temperature-related percentiles
# and this paper
# https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2025EA004845
# demonstrates the use of the same logic for precipitation-related percentiles.
#
# HWN calculation:
# https://journals.ametsoc.org/view/journals/clim/26/13/jcli-d-12-00383.1.xml
# "Consecutive days of exceedances are measured by HWDI and WSDI; however, the
# HWDI uses an absolute threshold, and both indices measure events of at least
# six days' length. It was found that events of this length were rarely
# identified in the observations, and that events of half this length can have
# impacts on many different sectors."
# HWDI is almost the same as CTX90pct described in the paper!
#
# The additional winter-related indices x, y, z are calculated using similar
# logic as the Climdex indices.
library(dplyr)
library(data.table)
library(purrr)

PATH <- '../Data/weather-covariates-1998-2023.csv'

if(!file.exists('../Weather/percentiles365.rds')) source('../Weather/percentiles.R')

config <- list(
  highTX = 25,
  highTN = 20,
  n = 5, #base temp for GDDgrown calculation
  minRR = 1,
  nn = 5,
  percentiles = readRDS('percentiles365.rds'),
  T95 = data.table::fread(PATH)[, .(T95 = quantile((minTemp + maxTemp) / 2, 0.95, names=FALSE)), by=SiteID]
)

calculate_ehf <- function(dt, T95) {

  Tmean <- (dt$maxTemp + dt$minTemp) / 2

  T3 <- frollmean(
    Tmean,
    3,
    align = 'right',
    fill = NA
  )

  T30 <- shift(
    frollmean(
      Tmean,
      30,
      align = 'right',
      fill = NA
    ),
    3
  )

  EHI_sig <- T3 - T95
  EHI_accl <- T3 - T30
  EHF <- EHI_sig * pmax(1, EHI_accl)

  runs <- rle(EHF > 0)

  heatwave <- inverse.rle(list(
    lengths = runs$lengths,
    values = runs$values & runs$lengths >= 3L
  ))

  dt$EHF <- EHF
  dt$heatwave <- heatwave

  dt

}

indices <- list(
  FD = list(
    description = 'Number of frost days (TN < 0)',
    category = c('summer'),
    fun = \(dt, params=NULL) sum(dt$minTemp < 0)
    ),

  SU = list(
    description = 'Number of summer days (TX > highTX)',
    category = c('summer'),
    fun = \(dt, params=config) sum(dt$maxTemp > params$highTX)
  ),

  ID = list(
    description = 'Number of icing days (TX < 0)',
    category = c('winter'),
    fun = \(dt, params=NULL) sum(dt$maxTemp < 0)
  ),

  TR = list(
    description = 'Number of tropical nights (TN > highTN)',
    category = c('summer'),
    fun = \(dt, params=config) sum(dt$minTemp > params$highTN)
  ),

  TXx = list(
    description = 'Maximum of daily maximum temperature',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) max(dt$maxTemp)
  ),

  TNx = list(
    description = 'Maximum of daily minimum temperature',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) max(dt$minTemp)
  ),

  TXn = list(
    description = 'Minimum of daily maximum temperature',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) min(dt$maxTemp)
  ),

  TNn = list(
    description = 'Minimum of daily minimum temperature',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) min(dt$minTemp)
  ),

  TN10p = list(
    description = 'Percentage of days when TN < 10th percentile',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$TN10th[match(dt$doy, site_percentiles$doy)]
      mean(dt$minTemp < threshold)
    }
  ),

  TN90p = list(
    description = 'Percentage of days when TN > 90th percentile',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$TN90th[match(dt$doy, site_percentiles$doy)]

      mean(dt$minTemp > threshold)
    }
  ),

  TX10p = list(
    description = 'Percentage of days when TX < 10th percentile',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$TX10th[match(dt$doy, site_percentiles$doy)]

      mean(dt$maxTemp < threshold)
    }
  ),

  TX90p = list(
    description = 'Percentage of days when TX > 90th percentile',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$TX90th[match(dt$doy, site_percentiles$doy)]

      mean(dt$maxTemp > threshold)
    }
  ),

  WSDI = list(
    description = 'Number of consecutive days (>= 6) when TX > 90th percentile',
    category = c('summer'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$TX90th[match(dt$doy, site_percentiles$doy)]

      runs <- rle(dt$maxTemp > threshold)
      sum(runs$lengths[runs$values & runs$lengths >= 6L])
      }
  ),

  CSDI = list(
    description = 'Number of consecutive days (>= 6) when TN < 10th percentile',
    category = c('winter'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$TN10th[match(dt$doy, site_percentiles$doy)]

      runs <- rle(dt$minTemp < threshold)
      sum(runs$lengths[runs$values & runs$lengths >= 6L])
    }
  ),

  DTR = list(
    description = 'Average daily temperature range',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) sum(dt$maxTemp - dt$minTemp) / nrow(dt)
  ),

  ETR = list(
    description = 'Extreme temperature range (= TXx - TNn)',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) max(dt$maxTemp) - min(dt$minTemp)
  ),

  GDDgrown = list(
    description = 'Growing degree days sum (=integral of max(TM-n,0))',
    category = c('summer'),
    fun = \(dt, params=config) sum(pmax(dt$meanTemp - params$n, 0))
  ),

  TMge5 = list(
    description = 'Number of days when TM >= 5',
    category = c('summer'),
    fun = \(dt, params=NULL) sum(dt$meanTemp >= 5)
  ),

  TMlt5 = list(
    description = 'Number of days when TM < 5',
    category = c('summer'),
    fun = \(dt, params=NULL) sum(dt$meanTemp < 5)
  ),

  TMge10 = list(
    description = 'Number of days when TM >= 10',
    category = c('summer'),
    fun = \(dt, params=NULL) sum(dt$meanTemp >= 10)
  ),

  TMlt10 = list(
    description = 'Number of days when TM < 10',
    category = c('summer'),
    fun = \(dt, params=NULL) sum(dt$meanTemp < 10)
  ),

  TMm = list(
    description = 'Mean daily mean temperature',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) mean(dt$meanTemp)
  ),

  TXm = list(
    description = 'Mean daily maximum temperature',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) mean(dt$maxTemp)
  ),

  TNm = list(
    description = 'Mean daily minimum temperature',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) mean(dt$minTemp)
  ),

  TXge30 = list(
    description = 'Number of days when TX >= 30',
    category = c('summer'),
    fun = \(dt, params=NULL) sum(dt$maxTemp >= 30)
  ),

  TXge35 = list(
    description = 'Number of days when TX >= 35',
    category = c('summer'),
    fun = \(dt, params=NULL) sum(dt$maxTemp >= 35)
  ),

  TXgt50p = list(
    description = 'Percentage of days when TX > 50th percentile',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$TX50th[match(dt$doy, site_percentiles$doy)]

      mean(dt$maxTemp > threshold)
    }
  ),

  TNlt2 = list(
    description = 'Number of days when TN < 2',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) sum(dt$minTemp < 2)
  ),

  TNltm2 = list(
    description = 'Number of days when TN < -2',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) sum(dt$minTemp < -2)
  ),

  TNltm20 = list(
    description = 'Number of days when TN < -20',
    category = c('winter'),
    fun = \(dt, params=NULL) sum(dt$minTemp < -20)
  ),

  Rx1day = list(
    description = 'Maximum 1-day precipitation',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) max(dt$precipitation)
  ),

  SDII = list(
    description = 'Average wet day (precipitation >= 1) precipitation',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      mean(dt$precipitation[dt$precipitation >= params$minRR])
    }
  ),

  R10mm = list(
    description = 'Number of days when precipitation >= 10',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) sum(dt$precipitation >= 10)
  ),

  R20mm = list(
    description = 'Number of days when precipitation >= 20',
    category = c('summer', 'winter'),
    fun = \(dt, params=NULL) sum(dt$precipitation >= 20)
  ),

  Rnnmm = list(
    description = 'Number of days when precipitation >= nn',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) sum(dt$precipitation >= params$nn)
  ),

  CDD = list(
    description = 'Maximum number of consecutive dry days (precipitation < 1)',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      runs <- rle(dt$precipitation < params$minRR)
      if (length(runs$lengths[runs$values]) == 0L) return(0L)
      max(runs$lengths[runs$values])
    }
  ),

  CWD = list(
    description = 'Maximum number of consecutive wet days (precipitation >= 1)',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      runs <- rle(dt$precipitation >= params$minRR)
      if (length(runs$lengths[runs$values]) == 0L) return(0L)
      max(runs$lengths[runs$values])
    }
  ),

  R95p = list(
    description = 'Total precipitation from wet days when precipitation > 95th
    percentile',
    category = c('summer', 'winter'),
    fun = \(dt, params = config) {
      wetdays <- dt[dt$precipitation >= params$minRR, ]

      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$RR95th[match(wetdays$doy, site_percentiles$doy)]

      sum(wetdays$precipitation[wetdays$precipitation > threshold])
    }
  ),

  R99p = list(
    description = 'Total precipitation from days when precipitation > 99th
    percentile',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      wetdays <- dt[dt$precipitation >= params$minRR, ]

      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$RR99th[match(wetdays$doy, site_percentiles$doy)]

      sum(wetdays$precipitation[wetdays$precipitation > threshold])
    }
  ),

  PRCPTOT = list(
    description = 'Total precipitation from wet days (precipitation >= 1)',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      sum(dt$precipitation[dt$precipitation >= params$minRR])
    }
  ),

  R95pTOT = list(
    description = 'Contribution to the total precipitation from very wet days',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      PRCPTOT <- sum(dt$precipitation[dt$precipitation >= params$minRR])
      wetdays <- dt[dt$precipitation >= params$minRR, ]

      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$RR95th[match(wetdays$doy, site_percentiles$doy)]

      R95p <- sum(wetdays$precipitation[wetdays$precipitation > threshold])

      R95p / PRCPTOT
    }
  ),

  R99pTOT = list(
    description = 'Contribution to the total precipitation from extremely wet
    days',
    category = c('summer', 'winter'),
    fun = \(dt, params=config) {
      PRCPTOT <- sum(dt$precipitation[dt$precipitation >= params$minRR])
      wetdays <- dt[dt$precipitation >= params$minRR, ]

      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$RR99th[match(wetdays$doy, site_percentiles$doy)]
      R99p <- sum(wetdays$precipitation[wetdays$precipitation > threshold])

      R99p / PRCPTOT
    }
  ),

  HWN = list(
    description = 'Number of heatwave events defined as 3 or more days when
    EHF > 0',
    category = c('summer'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])

      dt <- calculate_ehf(dt, params$T95[SiteID==siteid, T95])
      runs <- rle(dt$heatwave)

      sum(runs$values)
    }
  ),

  HWF = list(
    description = 'Number of days (frequency) of heatwave events',
    category = c('summer'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])

      dt <- calculate_ehf(dt, params$T95[SiteID==siteid, T95])

      sum(dt$heatwave)
    }
  ),

  HWM = list(
    description = 'Average magnitude of the heatwaves',
    category = c('summer'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])

      dt <- calculate_ehf(dt, params$T95[SiteID==siteid, T95])

      if (!any(dt$heatwave))
        return(0)

      mean(dt$EHF[dt$heatwave])
    }
  ),

  HWA = list(
    description = 'Amplitude of the hottest heatwave',
    category = c('summer'),
    fun = \(dt, params=config) {
      siteid <- as.character(dt$SiteID[1])

      dt <- calculate_ehf(dt, params$T95[SiteID==siteid, T95])

      if (!any(dt$heatwave))
        return(0)

      max(dt$EHF[dt$heatwave])
    }
  ),

  SNOWTOT = list(
    description = 'Total accumulated snow cover',
    category = c('winter'),
    fun = \(dt, params=NULL) sum(dt$snow)
  ),

  SNOWm = list(
    description = 'Mean snow cover',
    category = c('winter'),
    fun = \(dt, params=NULL) mean(dt$snow)
  ),

  SNOWx = list(
    description = 'Maximum snow cover',
    category = c('winter'),
    fun = \(dt, params=NULL) max(dt$snow)
  ),

  SNOW10pTOT = list(
    description = 'Contribution to the total snow cover from days with extremely
    little snow cover',
    category = c('winter'),
    fun = \(dt, params=config) {
      SNOWTOT <- sum(dt$snow)

      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$SNOW10th[match(dt$doy, site_percentiles$doy)]
      SNOW10p <- sum(dt$snow[dt$snow < threshold])

      SNOW10p / SNOWTOT
    }
  ),

  SNOW90pTOT = list(
    description = 'Contribution to the total snow cover from extremely snowy
    days',
    category = c('winter'),
    fun = \(dt, params=config) {
      SNOWTOT <- sum(dt$snow)

      siteid <- as.character(dt$SiteID[1])
      site_percentiles <- params$percentiles[[siteid]]
      threshold <- site_percentiles$SNOW90th[match(dt$doy, site_percentiles$doy)]

      SNOW90p <- sum(dt$snow[dt$snow > threshold])

      SNOW90p / SNOWTOT
    }
  )
)

# Rprof("profile.out")
#
# calculate_percentiles(dt, 5)
#
# Rprof(NULL)
#
# summaryRprof("profile.out")
#
# percentiles |>
#   pivot_longer(
#     cols = -doy,
#     names_to = "percentile",
#     values_to = "value"
#     ) |>
#   ggplot(aes(x = doy, y = value, colour = percentile)) +
#   geom_line()
#
# percentiles |> ggplot(aes(x = doy)) +
#   geom_ribbon(aes(ymin = TN10th, ymax = TN90th, fill='TN10th'), alpha=0.5) +
#   geom_ribbon(aes(ymin = TX10th, ymax = TX90th, fill='TX10th'), alpha=0.5) +
#   geom_ribbon(aes(ymin = RR95th, ymax = RR99th, fill = 'RR95th'), alpha=0.5) +
#   geom_ribbon(aes(ymin = SNOW10th, ymax = SNOW90th, fill = 'SNOW10th'), alpha=0.5)
