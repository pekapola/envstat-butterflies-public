library(cmdstanr)
library(data.table)
library(posterior)
library(bayesplot)
library(ggplot2)

setwd('~/Desktop/Perhosten_kesa/Model/')

data_path <- '../Data/peaks_and_covariates_O.csv'
model_path <- './aglais_urticae.stan'

dt <- data.table::fread(data_path)
dt <- dt[Year <= 2023]
dt <- dt[Species %in% c('Aglais urticae_1', 'Aglais urticae_2')]

valid_pairs <- dt[
  !is.na(Abundance_0) & !is.na(Abundance_1),
  .(n_species = uniqueN(Species)),
  by = .(SiteID, Year)
][n_species == 2, .(SiteID, Year)]

result <- dt[valid_pairs, on = .(SiteID, Year)]

dt1 <- result[Species == 'Aglais urticae_1']
dt2 <- result[Species == 'Aglais urticae_2']

indices <- source('../Weather/indices.R')
covariates <- c('TN10p', 'TN90p', 'TX10p', 'TX90p', 'TXgt50p',
                'R95p', 'PRCPTOT', 'CDD',
                'HWN', 'ETR')

X01 <- dt1[, ..covariates]
X01_scaled <- scale(X01)
X12 <- dt2[, ..covariates]
X12_scaled <- scale(X12)

stan_data <- list(
  N = nrow(dt2),
  K = length(covariates),
  P_t = dt2$Abundance_1,
  P_t1 = dt2$Abundance_0,
  P_t2 = dt1$Abundance_0,
  X01 = X01_scaled,
  X12 = X12_scaled
)

model <- cmdstan_model(model_path)

if(!file.exists('fit_aglais_urticae.RDS')) {
  fit <- model$sample(stan_data)
  fit$save_object('fit_aglais_urticae.RDS')
} else {
  fit <- readRDS('fit_aglais_urticae.RDS')
}

species <- unique(dt[, .(Species, SpeciesID)])
setorder(species, SpeciesID)

rename_map <- c()

  # alpha
  rename_map["Intercept"] <- "alpha"
  
  # lambda0
  rename_map["Immigration rate"] <- "lambda0"
  
  for (k in seq_along(covariates)) {
    # beta
    rename_map[covariates[k]] <- paste0("beta[", k, "]")
  }

draws <- posterior::rename_variables(fit$draws(), !!!as.list(rename_map))

bayesplot::mcmc_trace(draws, pars=c("Intercept", "Immigration rate", covariates))

bayesplot::mcmc_areas(draws, pars=covariates)

bayesplot::mcmc_areas(draws, pars="Immigration rate")

subset_draws(draws, variable=c('P_t_rep', 'P_t1_rep'))

P_t <- stan_data$P_t
P_t_rep <- fit$draws('P_t_rep', format = "matrix")

bayesplot::ppc_dens_overlay(P_t, P_t_rep)

# bayesplot::ppc_intervals(y, eight_schools_post_pred)
# 
# bayesplot::ppc_pit_ecdf(y, eight_schools_post_pred)
