################################################################################
# 
#   PROJECT: Identifiability analysis paper
#
#      DATE: April 2026
#  CODED BY: Kayoko Shioda and Anne Shapiro
# 
################################################################################

# Project folder. By default this is the folder you run the script from.
# To use another folder, set the environment variable SIRWF_DIR.
project_dir <- Sys.getenv("SIRWF_DIR", unset = getwd())
setwd(project_dir)

#------------------------------------------------------------------------------#
# Set up
#------------------------------------------------------------------------------#

library(tictoc)
library(beepr)
library(dplyr)
library(SobolSequence)
library(tidyr)
library(deSolve)

# Load c script with model function
dyn.load("sirwf.so") 

iTask <- as.numeric(Sys.getenv("SGE_TASK_ID"))
args <- commandArgs(trailingOnly = TRUE)

#Setting scenario for betas
if(as.numeric(args[1]) == 1){
  beta_scenario = "A"
  true_beta_I = 0.05
  true_beta_W = 0.075
  true_beta_F = 0.075
}else if(as.numeric(args[1]) == 2){
  beta_scenario = "B"
  true_beta_I = 0.05
  true_beta_W = 0.06
  true_beta_F = 0.09
}else if(as.numeric(args[1]) == 3){
  beta_scenario = "C"
  true_beta_I = 0.05
  true_beta_W = 0.05
  true_beta_F = 0.1
}else if(as.numeric(args[1]) == 4){
  beta_scenario = "D"
  true_beta_I = 0.05
  true_beta_W = 0.03
  true_beta_F = 0.12
}

#Setting scenario for seasonality (phi_W and phi_F)
if(as.numeric(args[2]) == 1){
  phi_scenario = "i"
  phi_W = phi_F = 365/4
}else if(as.numeric(args[2]) == 2){
  phi_scenario = "ii"
  phi_W = 365/4
  phi_F = 365/6
}else if(as.numeric(args[2]) == 3){
  phi_scenario = "iii"
  phi_W = 365/4
  phi_F = 0
}else if(as.numeric(args[2]) == 4){
  phi_scenario = "iv"
  phi_W = 365/4
  phi_F = -365/4
}

#Setting noise
if(as.numeric(args[3]) == 1){
  noise = "none"
}else if(as.numeric(args[3]) == 2){
  noise = "noise"
}

n_daily_samples <- as.numeric(args[4])

n_days <- as.numeric(args[5])

study_duration_yrs <- 3

#------------------------------------------------------------------------------#
# Function to calculate negative log likelihood
#------------------------------------------------------------------------------#

func.nLL <- function (par) {
  
  par=abs(par) # Make sure all parameters are positive
  
  # Parameters
  beta_I   <- par[1] # Transmission rate from person to person
  beta_W   <- par[2] # Transmission rate from water to person
  beta_F   <- par[3] # Transmission rate from food to person
  set.parms <- c(beta_I, beta_W, beta_F, gamma, omega, b, mu, M, Wt_fit, Ft_fit)

  # ODE
  out <- ode(y = set.x0, times = set.ODEtime, 
             func = "sirwf_derivs",
             parms   = set.parms,
             dllname = "sirwf",
             initfunc = "initmod",
             method  = "vode")
  
  out <- as.data.frame(out)
  
  # Calculate the proportion of infected children (regardless of transmission routes)
  out$I <- out$Ihh + out$Ihw + out$Ihf 
  
  # Prevalence at aggregation midpoints
  prev = out[times_agg_mid,"I"]
  n_samp = num.samples.day * samp_freq
  
  # Calculate the negative log likelihood, comparing the modeled vs. observed
  # number of infected children (regardless of transmission routes)
  # **without the first year of data**
  NLL = -sum(agg_cases * log(prev) + (n_samp - agg_cases) * log(1-prev), na.rm=TRUE)
  
  
  return(NLL)
}

#------------------------------------------------------------------------------#
# Simulate data
#------------------------------------------------------------------------------#

seed <- iTask
set.seed(seed)


# Set the number of human stool samples we test per day and sampling frequency
num.samples.day <- as.numeric(n_daily_samples)
samp_freq <- as.numeric(n_days)

source("2_SimulateTrueData.R")

# Create observed prevalence data
daily_cases <- rbinom(length(out_ODE$I), 
                      size = num.samples.day,
                      prob = out_ODE$I)
# Time steps for ODE
set.ODEtime <- seq(1:study_duration)

# Set the sampling frequency and aggregated cases
times_agg <- seq(365, max(set.ODEtime), by=samp_freq) # in days
times_agg_mid <- seq(365, (max(set.ODEtime)-samp_freq), by=samp_freq)+ round(samp_freq/2) # in days
agg_cases <- c()
for (i in 1:(length(times_agg)-1)) {
  tim <- times_agg[i]
  agg_cases[i] <- sum(daily_cases[tim:(tim+samp_freq-1)])
}

#------------------------------------------------------------------------------#
# Set up parameters
#------------------------------------------------------------------------------#

# Initial states for ODE
set.x0        <- c(S[1], Ihh[1], Ihw[1], Ihf[1], R[1])
names(set.x0) <- c('S', 'Ihh',  'Ihw',  'Ihf',  'R')

#------------------------------------------------------------------------------#
# Run ODE with each parameter set and calculate nLL
#------------------------------------------------------------------------------#
rho_all <- readRDS(file=paste0("samps50_noise_unscaled/results/Sobol_samples/beta_", beta_scenario,
                               "_phi_", phi_scenario, "_.RDS"))

# All parameters need to be declared for C code
gamma  <- 1/14                # Recovery rate (I --> R)
omega  <- 1/(30.4167*2)       # Waning immunity (R --> S)
mu     <- 70/1000/365.25      # Background death rate for children <5 yo (70 per 1,000 population during a year at midyear of 2019)
b      <- mu
M <- length(times_d)

# 2 million Sobol samples 
n.samples <- 2000000
nllsample <- numeric(n.samples) # negative log-likelihood will be stored here

# Run ODE and calculate negative log-likelihood for each sampled parameter set
for(i in 1:n.samples){
  if (i%%1000==0) {
  print(i)
  }

  # Scaled Sobol sampled parameter values
  par <- c(rho_all[i,])
  nLL.out <- func.nLL(par)

  # Store output
  nllsample[i] <- nLL.out
}

#------------------------------------------------------------------------------#
# Resampling
#------------------------------------------------------------------------------#

# Calculate the relative negative log-likelihood
rel.nllsample <- nllsample - min(nllsample)

# Calculate the probability (weights) based on the relative nLL
prob.nllsample <- exp(-rel.nllsample)

# Set the number of samples you want to resample
num.resample <- 10000

# Resample the rows based on the sample importance, prob.nllsample (with replacement)
resample.ind <- sample(1:length(nllsample), num.resample, replace=T, prob=prob.nllsample)

# Extract parameter values
resampled.parsample <- rho_all[resample.ind, ]
resampled.nll <- nllsample[resample.ind]

# Combine and save
res_out <- as.data.frame(cbind(resampled.parsample, resampled.nll, beta_scenario, phi_scenario, true_beta_I, true_beta_W, true_beta_F, iTask, seed))
names(res_out) <- c("betaI", "betaW", "betaF", "nLL", "beta_scenario", "phi_scenario",  "true_betaI", "true_betaW",  "true_betaF", "iTask", "seed")
res_out <- res_out %>% 
  mutate(betaI = as.numeric(betaI),
         betaF = as.numeric(betaF),
         betaW = as.numeric(betaW),
         true_betaI = as.numeric(true_betaI),
         true_betaF = as.numeric(true_betaF),
         true_betaW = as.numeric(true_betaW),
         nLL = as.numeric(nLL))

#------------------------------------------------------------------------------#
# Calculate CrIs
#------------------------------------------------------------------------------#

# Calculate medians and 95% CrIs from the resampled parameter sets
ci_results <- res_out %>%
  mutate(diff = betaF - betaW) %>%
  group_by(beta_scenario, phi_scenario) %>%
  summarise(
    # Calculate the bounds of the CrI
    lower_betaI = quantile(betaI, 0.025)[[1]],
    upper_betaI = quantile(betaI, 0.975)[[1]],
    
    lower_betaF = quantile(betaF, 0.025)[[1]],
    upper_betaF = quantile(betaF, 0.975)[[1]],
    
    lower_betaW = quantile(betaW, 0.025)[[1]],
    upper_betaW = quantile(betaW, 0.975)[[1]],
    
    lower_diff = quantile(diff, 0.025)[[1]],
    upper_diff = quantile(diff, 0.975)[[1]],
    
    med_betaI = median(betaI),
    med_betaF = median(betaF),
    med_betaW = median(betaW),
    med_diff = median(diff),
    
    true_betaI = median(true_betaI),
    true_betaF = median(true_betaF),
    true_betaW = median(true_betaW),
    
    # Number of resampled parameter sets
    samples_in_ci = n(),
    .groups = "drop"
  )


saveRDS(ci_results, file=paste0("samps50_noise_unscaled/par_capture_res/beta_", beta_scenario, 
                             "_phi_", phi_scenario, "_iTask_", iTask, "_.RDS"))
