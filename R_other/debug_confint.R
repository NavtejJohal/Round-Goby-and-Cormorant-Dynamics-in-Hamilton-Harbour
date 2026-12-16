## run from Round-Goby-and-Cormorant-Dynamics-in-Hamilton-Harbour/ repo

## need to re-install glmmTMB
## install.packages('glmmTMB',
##     repos = c('https://glmmtmb.r-universe.dev', 'https://cloud.r-project.org'))

                        
library(targets)
tar_source()
tar_load(designs)
library(tidyverse)
library(broom.mixed)
library(glmmTMB)

full_form <- Fish_Abundance_z ~ Active_Nests_z + Year_z + (1 | Year_f) + (1 + Year_z + Active_Nests_z | Site)
set.seed(200)
fn <- "sim1.rds"
if (file.exists(fn)) {
  sim1 <- readRDS(fn)
} else {
  tt <- system.time({
    sim1 <- run_power_analysis( # power analysis for sim 1 with non 0 correlations
      designs, 
      nsim=100,
      sim_formula =  full_form[-2],
      model_formula = full_form,
      theta = c(
        log(c(0.2, 0.3, 0.5)), #site: site-int, site-year, site-nest
        glmmTMB::put_cor(
                   matrix(
                     c(
                       1.00, -0.70,  0.20, # int-int correlation, int-year(trend), int-nest(trend)
                       -0.70,  1.00, -0.50, #..., year-year, year-nest
                       0.20, -0.50,  1.00 #..., ..., nest-nest
                     ),
                     nrow = 3,
                     byrow = TRUE
                   )
                 ), # 3 by 3 correlation matrix (intercept, year, nest - across and down)), #correlation matrix
        log(0.50) # year sd
      ),
      residual_sd = 0.6,
      beta_cormorant = -0.2, # one value to save computing time,
      .progress = TRUE
    )
  })
  saveRDS(sim1, file = fn)
}

## check replicates for NaN values
sim1$replicates |> filter(is.na(std.error))
## figure out counter number for replicate 41, 21 years

theta_val <- c(
        log(c(0.2, 0.3, 0.5)), #site: site-int, site-year, site-nest
        glmmTMB::put_cor(
                   matrix(
                     c(
                       1.00, -0.70,  0.20, # int-int correlation, int-year(trend), int-nest(trend)
                       -0.70,  1.00, -0.50, #..., year-year, year-nest
                       0.20, -0.50,  1.00 #..., ..., nest-nest
                     ),
                     nrow = 3,
                     byrow = TRUE
                   )
                 ), # 3 by 3 correlation matrix (intercept, year, nest - across and down)), #correlation matrix
        log(0.50) # year sd
)

params <- list(beta = c(0, -0.2, -0.4),   ## intercept, Active_Nests_z (beta_cormorant), Year_z (beta_year default)
               betadisp = log(0.6),       ## residual_sd
               theta = theta_val)
sims <- simulate_new(full_form[-2], newdata = designs[["21 years"]],
                     family = gaussian, newparams = params,
                     nsim = 100, seed = 1001)  ## 1000 + counter; "21 years" is counter 1
d41 <- designs[["21 years"]]
d41$Fish_Abundance_z <- sims[[41]]
fit41 <- glmmTMB(full_form, data = d41, family = gaussian)

tidy(fit41)
vcov(fit41)

sdr <- TMB::sdreport(fit41$obj,  getJointPrecision = TRUE)
jp <- sdr$jointPrecision
fixed_dims <- grep("^beta", rownames(jp))
## invert just fixed dims
vcov_fallback <- solve(jp[fixed_dims, fixed_dims])
sqrt(diag(vcov_fallback))
