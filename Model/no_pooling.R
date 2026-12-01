library(cmdstanr)
library(data.table)
library(posterior)
library(bayesplot)
library(ggplot2)

setwd('~/Desktop/Perhosten_kesa/Model/')

data_path <- '../Data/peaks_and_covariates_O.csv'
model_path <- './no_pooling.stan'

dt <- data.table::fread(data_path)
dt <- dt[Year <= 2023]
dt <- dt[!is.na(Abundance_0) & !is.na(Abundance_1)]

dt <- dt[, SpeciesID := .GRP, by = Species]

indices <- source('../Weather/indices.R')
covariates <- c('TN10p', 'TN90p', 'TX10p', 'TX90p', 'TXgt50p',
                'R95p', 'PRCPTOT', 'CDD',
                'HWN', 'ETR')

X <- dt[, ..covariates]
X_scaled <- scale(X)

stan_data <- list(
  N = nrow(dt),
  S = uniqueN(dt$Species),
  K = length(covariates),
  Pt = dt$Abundance_1,
  Pt1 = dt$Abundance_0,
  sp = dt$SpeciesID,
  X = X_scaled
  )

model <- cmdstan_model(model_path)

if(!file.exists('fit_no_pooling.RDS')) {
  fit <- model$sample(stan_data)
  fit$save_object('fit_no_pooling.RDS')
} else {
  fit <- readRDS('fit_no_pooling.RDS')
}

species <- unique(dt[, .(Species, SpeciesID)])
setorder(species, SpeciesID)

rename_map <- c()

for (i in seq_len(nrow(species))) {
  # alpha
  rename_map[paste0("Intercept — ", species$Species[i])] <-
    paste0("alpha_sp[", species$SpeciesID[i], "]")
  
  # lambda0
  rename_map[paste0("Immigration rate — ", species$Species[i])] <-
    paste0("lambda0[", species$SpeciesID[i], "]")
  
  for (k in seq_along(covariates)) {
    # beta
    rename_map[paste0(covariates[k], " — ", species$Species[i])] <-
      paste0("beta_sp[", species$SpeciesID[i], ",", k, "]")
  }
}

draws <- posterior::rename_variables(fit$draws(), !!!as.list(rename_map))

for (var in covariates) {
  description <- indices$value[[var]]$description
  p <- bayesplot::mcmc_areas(draws, regex_pars=var) +
    ggtitle(description)
  print(p)
}

bayesplot::mcmc_areas(draws, regex_pars="Immigration rate")
