# Created by use_targets().

# Then follow the manual to check and run the pipeline:
#   https://books.ropensci.org/targets/walkthrough.html#inspect-the-pipeline

# Load packages required to define the pipeline:
library(targets)

# Set target options:
tar_option_set(
  packages = c("tibble", "broom.mixed", "purrr", "patchwork", "performance", "tidyverse", "fixr", "glmmTMB", "ggplot2") # Packages that your targets need for their tasks.
)

# Run the R scripts in the R/ folder with your custom functions:
tar_source()

# Power analysis for the model goby~cormorant + year + (1|year) + (1|site):
list(
  tar_target(goby_data, get_goby_data("Data/CPUE_BaitedOnly.csv")), #get data
  tar_target(cormorant_data, get_cormorant_data("Data/CormorantHWRaw.csv")),#get data
  tar_target(comb_data, combine_data(goby_data, cormorant_data)),#put in one dataset
  tar_target(sites, get_sites(comb_data)),#extract sites as levels
  tar_target(nest_data, fix_nest_data(comb_data)),#separate cormorant data set 2002-2022 for easier simulation
  tar_target(cormorant_residual_sd, model_cormorant_trend(nest_data)), #modelling cormorant data to simulate future years
  tar_target(designs, create_four_designs(4000, cormorant_residual_sd, sites, nest_data)), #simulate future cormorant years with a estimated average of 4000 and normally distributed deviations
  tar_target(power_analysis, run_power_analysis(designs, nsim=1000, theta = log(c(0.4, 0.5)), residual_sd = 0.7)),#Run power analysis, can change nsim (should be 1000)
  tar_target(power_plots, plot_power_analysis(power_analysis[[2]])),#power analysis plots [[2]] refers to grabbing the summary
  ## Testing GLMM simulations 1 and 2
  tar_target(comb_data_z, get_z_data(comb_data = comb_data, nest_data = nest_data)), # z transform data
  tar_target(sim1, get_sim1(comb_data = comb_data_z)), # simulate using the following model ~cormorant+year+(1+year+cormorant|site)+(1|year)
  tar_target(sim2, get_sim2(comb_data = comb_data_z)), # simulate using ~cormorant+year+(1+year*cormorant|site)+(1|year)
  tar_target(sim1_plot, plot_simulation(sim = sim1, comb_data = comb_data_z)),
  tar_target(sim2_plot, plot_simulation(sim = sim2, comb_data = comb_data_z)),
  ## Power analysis for models 1 and 2 then plots:
  tar_target(sim1_corr_power_analysis, run_power_analysis( # power analysis for sim 1 with non 0 correlations
    designs, 
    nsim=1000, 
    sim_formula = ~ Active_Nests_z + Year_z + (1 | Year_f) + (1 + Year_z + Active_Nests_z | Site),
    model_formula = Fish_Abundance_z ~ Active_Nests_z + Year_z + (1 | Year_f) + (1 + Year_z + Active_Nests_z | Site),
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
    beta_cormorant = -0.2 # one value to save computing time
    )
  ),
  tar_target(sim1_no_corr_power_analysis, run_power_analysis( # power analysis for sim 1 with correlations equal to 0
    designs, 
    nsim=1000, 
    sim_formula = ~ Active_Nests_z + Year_z + (1 | Year_f) + (1 + Year_z + Active_Nests_z | Site),
    model_formula = Fish_Abundance_z ~ Active_Nests_z + Year_z + (1 | Year_f) + (1 + Year_z + Active_Nests_z | Site),
    theta = c(
      log(c(0.2, 0.3, 0.5)), #site: site-int, site-year, site-nest
      glmmTMB::put_cor(
        matrix(
          c(
            1.00, 0,  0, # int-int correlation, int-year(trend), int-nest(trend)
            0,  1.00, 0, #..., year-year, year-nest
            0, 0,  1.00 #..., ..., nest-nest
            ),
          nrow = 3,
          byrow = TRUE
          )
        ), # 3 by 3 correlation matrix (intercept, year, nest - across and down)), #correlation matrix
      log(0.50) # year sd
      ),
    residual_sd = 0.6,
    beta_cormorant = -0.2 # one value to save computing time
    )
  ),
  tar_target(sim2_corr_power_analysis, run_power_analysis( # power analysis for sim 2 with correlations not equal to 0
    designs, 
    nsim=1000, 
    sim_formula = ~ Active_Nests_z + Year_z + (1 | Year_f) + (1 + Year_z*Active_Nests_z | Site),
    model_formula = Fish_Abundance_z ~ Active_Nests_z + Year_z + (1 | Year_f) + (1 + Year_z*Active_Nests_z | Site),
    theta = c(
      log(c(0.2, 0.3, 0.5, 0.1)), #site: site-int, site-year, site-nest, interaction
      glmmTMB::put_cor(
        matrix(
          c(
            1.00, -0.70,  0.20, 0.10, # int-int correlation, int-year(trend), int-nest(trend), int-interaction
            -0.70,  1.00, -0.50, 0.30, # ...,year-year,...,year-interaction
            0.20, -0.50,  1.00, 0.30,
            0.10,  0.30,  0.30, 1.00
            ),
          nrow = 4,
          byrow = TRUE
          )
        ), # 4 by 4 correlation matrix (intercept, year, nest, interaction - across and down))
      log(0.50) # year sd
      ),
    residual_sd = 0.6,
    beta_cormorant = -0.2 # one value to save computing time
    )
  ),
  tar_target(sim2_no_corr_power_analysis, run_power_analysis( # power analysis for sim 2 with correlations equal to 0
    designs, 
    nsim=1000, 
    sim_formula = ~ Active_Nests_z + Year_z + (1 | Year_f) + (1 + Year_z*Active_Nests_z | Site),
    model_formula = Fish_Abundance_z ~ Active_Nests_z + Year_z + (1 | Year_f) + (1 + Year_z*Active_Nests_z | Site),
    theta = c(
      log(c(0.2, 0.3, 0.5, 0.1)), #site: site-int, site-year, site-nest, interaction
      glmmTMB::put_cor(
        matrix(
          c(
            1.00, 0,  0, 0, # int-int correlation, int-year(trend), int-nest(trend), int-interaction
            0,  1.00, 0, 0, # ...,year-year,...,year-interaction
            0, 0,  1.00, 0,
            0,  0,  0, 1.00
            ),
          nrow = 4,
          byrow = TRUE
          )
        ), # 3 by 3 correlation matrix (intercept, year, nest - across and down)), #correlation matrix
      log(0.50) # year sd
      ),
    residual_sd = 0.6,
    beta_cormorant = c(0,-0.1,-0.2,-0.3)
    )
  ),
  # plots
  tar_target(sim1_corr_power_analysis_plots, plot_power_analysis(sim1_corr_power_analysis[[2]])),
  tar_target(sim1_no_corr_power_analysis_plots, plot_power_analysis(sim1_no_corr_power_analysis[[2]])),
  tar_target(sim2_corr_power_analysis_plots, plot_power_analysis(sim2_corr_power_analysis[[2]])),
  tar_target(sim2_no_corr_power_analysis_plots, plot_power_analysis(sim2_no_corr_power_analysis[[2]]))
)
    



