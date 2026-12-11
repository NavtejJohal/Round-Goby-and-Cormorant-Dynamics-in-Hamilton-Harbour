library(rjags)
library(coda)
library(dplyr)
library(ggplot2)
library(tidyr)

set.seed(123)

T <- 21  # Number of years to simulate

###############################
## STARTING POPULATION SIZES ##
###############################

# Starting cormorant abundance:
# SD is on the log scale.

mu_logC_start <- log(1700)
sd_logC_start <- 0.5

# Starting goby abundance:

mu_logN_start <- log(7.16)
sd_logN_start <- 0.09

# Convert SDs to JAGS precision
tau_logC_start <- 1 / sd_logC_start^2
tau_logN_start <- 1 / sd_logN_start^2


######################
## PARAMETER PRIORS ##
######################

# Cormorant population growth
mu_rC <- 0.10
sd_rC <- 0.005

# Cormorant carrying capacity
mu_KC <- 4500
sd_KC <- 50

# Goby population growth
mu_rG <- -0.06
sd_rG <- 0.01

# Negative predator effect on goby growth should be positive
mu_beta <- 0.002
sd_beta <- 0.001

# Convert prior SDs to precision
tau_rC_prior <- 1 / sd_rC^2
tau_KC_prior <- 1 / sd_KC^2
tau_rG_prior <- 1 / sd_rG^2
tau_beta_prior <- 1 / sd_beta^2


###################################
## PROCESS AND OBSERVATION ERROR ##
###################################

# SDs

sigma_corm_proc <- 0.05
sigma_corm_obs  <- 0.04

sigma_goby_proc <- 0.1
sigma_goby_obs  <- 0.15

# Precision for JAGS
tau_corm_proc <- 1 / sigma_corm_proc^2
tau_corm_obs  <- 1 / sigma_corm_obs^2

tau_goby_proc <- 1 / sigma_goby_proc^2
tau_goby_obs  <- 1 / sigma_goby_obs^2


################
## JAGS MODEL ##
################

model_string <- "

model {

  # Process priors

  rC ~ dnorm(mu_rC, tau_rC_prior) T(0,)
  KC ~ dnorm(mu_KC, tau_KC_prior) T(0,)

  rG ~ dnorm(mu_rG, tau_rG_prior)

  beta ~ dnorm(mu_beta, tau_beta_prior) T(0,)


  # Random starting pop sizes

  logC[1] ~ dnorm(mu_logC_start, tau_logC_start)
  logN[1] ~ dnorm(mu_logN_start, tau_logN_start)

  C[1] <- exp(logC[1])
  N[1] <- exp(logN[1])


  # Cormorant population process

  for(t in 2:T) {

    logC[t] ~ dnorm(
      logC[t-1] +
      rC * (1 - exp(logC[t-1] - log(KC))),
      tau_corm_proc
    )

    C[t] <- exp(logC[t])
  }



  # Cormorant observation process

  for(t in 1:T) {

    logC_obs[t] ~ dnorm(logC[t], tau_corm_obs)

    C_obs[t] <- exp(logC_obs[t])
  }


  # Goby pop process

  for(t in 2:T) {

    logN[t] ~ dnorm(
      logN[t-1] +
      rG -
      beta * logC[t-1],
      tau_goby_proc
    )

    N[t] <- exp(logN[t])
  }


  # goby observation process

  for(t in 1:T) {

    logY[t] ~ dnorm(logN[t], tau_goby_obs)

    Y[t] <- exp(logY[t])
  }

}
"


##########################
## Passing data to JAGS ##
##########################

jags_data <- list(
  
  T = T,
  
  mu_logC_start = mu_logC_start,
  tau_logC_start = tau_logC_start,
  
  mu_logN_start = mu_logN_start,
  tau_logN_start = tau_logN_start,
  
  mu_rC = mu_rC,
  tau_rC_prior = tau_rC_prior,
  
  mu_KC = mu_KC,
  tau_KC_prior = tau_KC_prior,
  
  mu_rG = mu_rG,
  tau_rG_prior = tau_rG_prior,
  
  mu_beta = mu_beta,
  tau_beta_prior = tau_beta_prior,
  
  tau_corm_proc = tau_corm_proc,
  tau_corm_obs = tau_corm_obs,
  
  tau_goby_proc = tau_goby_proc,
  tau_goby_obs = tau_goby_obs
)


########################
## Running Simulation ##
########################

jm <- jags.model(
  textConnection(model_string),
  data = jags_data,
  n.chains = 1,
  n.adapt = 100
)

sim <- coda.samples(
  jm,
  variable.names = c(
    "rC", "KC", "rG", "beta",
    "C", "C_obs", "N", "Y"
  ),
  n.iter = 1,
  progress.bar = "none"
)

sim_values <- as.matrix(sim)


# Extracting simulated values

get_values <- function(variable, T, sim_values) {
  
  sim_values[
    1,
    paste0(variable, "[", 1:T, "]")
  ]
  
}

simulated_data <- data.frame(
  
  Year = 1:T,
  
  Cormorant_True =
    get_values("C", T, sim_values),
  
  Cormorant_Observed =
    get_values("C_obs", T, sim_values),
  
  Goby_True =
    get_values("N", T, sim_values),
  
  Goby_Observed =
    get_values("Y", T, sim_values)
  
)

# Round observed nest counts to whole numbers
simulated_data$Cormorant_Observed <-
  pmax(0, round(simulated_data$Cormorant_Observed))


# Extract the parameter values used in this simulation
simulated_parameters <- sim_values[
  1,
  c("rC", "KC", "rG", "beta")
]

print(simulated_data)
print(simulated_parameters)

###########
## Plots ##
###########

ggplot(simulated_data, aes(Year)) +
  
  geom_line(
    aes(y = Cormorant_True,
        colour = "Underlying population"),
  ) +
  
  geom_point(
    aes(y = Cormorant_Observed,
        colour = "Observed nests")
  ) +
  
  ylim(0,NA) +
  
  labs(
    title = "Simulated Cormorant Population",
    x = "Year",
    y = "Active nests",
    colour = "Population"
  ) +
  
  theme_minimal()


ggplot(simulated_data, aes(Year)) +
  
  geom_line(
    aes(y = Goby_True,
        colour = "Underlying population")
  ) +
  
  geom_point(
    aes(y = Goby_Observed,
        colour = "Observed abundance")
  ) +
  
  ylim(0,NA) +
  
  labs(
    title = "Simulated Goby Population",
    x = "Year",
    y = "Goby abundance",
    colour = "Population"
  ) +
  
  theme_minimal()

# True pop (not to be run like this)
ggplot(comb_data, aes(Year)) +
  
  geom_line(
    aes(y = Active_Nests),
  ) +
  
  ylim(0,NA) +
  
  labs(
    title = "True Cormorant Population",
    x = "Year",
    y = "Active nests"
  ) +
  
  theme_minimal()

goby<- comb_data |> 
  group_by(Year) |> 
  summarise(
    across((cpue_Total_mean),
           list(
             mean = ~ mean(.x, na.rm = TRUE)
           ),
           .names = "{.col}_{.fn}"
    ),
    .groups = "drop")

ggplot(goby, aes(Year)) +

  geom_line(
    aes(y = cpue_Total_mean_mean)
  ) +
  
  ylim(0,NA) +
  
  labs(
    title = "True Goby Population",
    x = "Year",
    y = "Goby abundance"
  ) +
  
  theme_minimal()


