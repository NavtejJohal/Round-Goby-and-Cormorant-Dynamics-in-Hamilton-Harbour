################################
### Simulating alternate lms ###
################################

#--------------------------------------------------------------
# Z-transform data
#--------------------------------------------------------------

get_z_data <- function(comb_data, nest_data){
  nest_stats <- nest_data |>
    summarise(
      nest_mean = mean(Active_Nests, na.rm = TRUE),
      nest_sd = sd(Active_Nests, na.rm = TRUE)
    )
  
  comb_data <- comb_data |>
    mutate(
      Active_Nests_z = (Active_Nests - nest_stats$nest_mean) /
        nest_stats$nest_sd
    )
  
  
  comb_data$cpue_z <- as.numeric(scale(comb_data$cpue_Total_mean))
  comb_data$Year_z <- as.numeric(scale(comb_data$Year))
  comb_data$Year <- as.factor(comb_data$Year) #making sure year is a factor
  comb_data$Site <- as.factor(comb_data$Site)
  return(comb_data)
}

#--------------------------------------------------------------
# Model 1: goby~cormorant+year+(1+year+cormorant|site)+(1|year)
#--------------------------------------------------------------

get_sim1 <- function(
  comb_data = comb_data,
  site_cor = matrix(
    c(
       1.00, -0.70,  0.20, # int-int correlation, int-year(trend), int-nest(trend)
      -0.70,  1.00, -0.50, #..., year-year, year-nest
       0.20, -0.50,  1.00 #..., ..., nest-nest
    ),
    nrow = 3,
    byrow = TRUE
  ), # 3 by 3 correlation matrix (intercept, year, nest - across and down)
  params = list(
    beta = c(0,-0.2,-0.4), # intercept, active nests, year
    betadisp = log(0.6), # 0.3 is residual sd
    theta = c(
      log(c(0.2, 0.3, 0.5)), #site: site-int, site-year, site-nest
      glmmTMB::put_cor(site_cor), #correlation matrix
      log(0.50) # year sd
    )
  )
){
  sim1 <- glmmTMB::simulate_new(
    ~Active_Nests_z + Year_z + 
    (1 + Year_z + Active_Nests_z | Site) + 
    (1 | Year),
    nsim = 1,
    family = gaussian,
    newdata = comb_data,
    newparams = params
  )
  return(sim1)
}
#--------------------------------------------------------------
# Model 2: goby~cormorant+year+(1+year*cormorant|site)+(1|year)
#--------------------------------------------------------------
get_sim2 <- function(
    comb_data = comb_data,
    site_cor = matrix(
      c(
         1.00, -0.70,  0.20, 0.10, # int-int correlation, int-year(trend), int-nest(trend), int-interaction
        -0.70,  1.00, -0.50, 0.30, # ...,year-year,...,year-interaction
         0.20, -0.50,  1.00, 0.30,
         0.10,  0.30,  0.30, 1.00
      ),
      nrow = 4,
      byrow = TRUE
    ), # 4 by 4 correlation matrix (intercept, year, nest, interaction - across and down)
    params = list(
      beta = c(0,-0.2,-0.4), # intercept, active nests, year
      betadisp = log(0.6), # 0.3 is residual sd
      theta = c(
        log(c(0.2, 0.3, 0.5, 0.1)), #site: site-int, site-year, site-nest, interaction
        glmmTMB::put_cor(site_cor), #correlation matrix
        log(0.50) # year sd
      )
    )
){
  sim2 <- glmmTMB::simulate_new(
    ~Active_Nests_z + Year_z + 
      (1 + Year_z*Active_Nests_z | Site) + 
      (1 | Year),
    nsim = 1,
    family = gaussian,
    newdata = comb_data,
    newparams = params
  )
  return(sim2)
}
#------------------------------------------------
# Plot simulations
#------------------------------------------------
# outputs abundance vs time by site + density graph
plot_simulation <- function(sim, comb_data = comb_data){
  
  comb_data <- comb_data |>  #combining the sim data with comb data for plotting convenience
    mutate(
      cpue_zsim = as.numeric(sim[[1]])
    )
  
  time_site_plot <- ggplot(comb_data, aes(x=Year_z)) +
    
    geom_point(
      aes(y=cpue_z),
      colour = "red",
      alpha = 0.5) +
    
    geom_point(
      aes(y=cpue_zsim),
      colour = "blue",
      alpha = 0.5) +
    
    theme_classic() +
    
    geom_smooth(
      aes(y=cpue_z),
      colour = "red",
      method = lm,
      alpha = 0.5) +
    
    geom_smooth(
      aes(y=cpue_zsim),
      colour = "blue",
      method = lm,
      alpha = 0.5) +
    
    facet_wrap(~ Site) +
    
    labs(
      subtitle = "Red = observed; Blue = simulated",
      x = "z transformed year",
      y = "abundance (z transformed cpue)"
    )
  
  time_plot <- ggplot(comb_data, aes(x=Year_z)) +
    
    geom_point(
      aes(y=cpue_z),
      colour = "red",
      alpha = 0.5) +
    
    geom_point(
      aes(y=cpue_zsim),
      colour = "blue",
      alpha = 0.5) +
    
    geom_smooth(
      aes(y=cpue_z),
      colour = "red",
      method = lm,
      alpha = 0.5) +
    
    geom_smooth(
      aes(y=cpue_zsim),
      colour = "blue",
      method = lm,
      alpha = 0.5) +

    theme_classic() +
    
    labs(
      subtitle = "Red = observed; Blue = simulated",
      x = "z transformed year",
      y = "abundance (z transformed cpue)"
    )

  density_plot <- ggplot() +
    geom_density(
      data = comb_data,
      aes(x = cpue_z),
      colour = "red",
      linewidth = 1
    ) +
    geom_density(
      data = comb_data,
      aes(x = cpue_zsim),
      colour = "blue",
      linewidth = 1
    ) +
    labs(
      title = "Original vs Simulated Fish Abundance",
      x = "Standardized Fish Abundance",
      y = "Density"
    ) +
    theme_classic()
  
  return((time_site_plot + time_plot) / density_plot)
}