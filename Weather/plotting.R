library(data.table)
library(ggplot2)

pc_dt <- data.table::fread('../Data/peaks_and_covariates_winter_O.csv')

summary(pc_dt[Year >= 2022])

