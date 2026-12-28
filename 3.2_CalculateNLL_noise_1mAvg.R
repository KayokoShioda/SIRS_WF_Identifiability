################################################################################
# 
#   PROJECT: Identifiability analysis paper
#
#      DATE: November 2021
#  CODED BY: Kayoko Shioda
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

# Load c script with model function
dyn.load("sirwf.so") 
args <- c(2, 2, 2, 50, 7); iTask <- 1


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

study_duration_yrs <- 3 # Same as the main analysis (M_FIXED in sirwf.c is for 3 years)


#------------------------------------------------------------------------------#
# Function to calculate negative log likelihood
#------------------------------------------------------------------------------#

func.nLL <- function (par) {
  
  par = abs(par) # Make sure all parameters are positive
  
  # Parameters
  beta_I   <- par[1] 
  beta_W   <- par[2] 
  beta_F   <- par[3] 
  set.parms <- c(beta_I, beta_W, beta_F, gamma, omega, b, mu, M, Wt_fit, Ft_fit)
  
  out <- tryCatch({
    # Run the solver
    ode(y = set.x0, times = set.ODEtime, 
        func = "sirwf_derivs",
        parms   = set.parms,
        dllname = "sirwf",
        initfunc = "initmod",
        method  = "vode")
  }, error = function(e) {
    # If the solver fails, return NULL
    return(NULL)
  })
  
  # If the solver failed OR returned something non-finite, return a very high NLL
  if (is.null(out) || any(is.na(out)) || nrow(out) < length(set.ODEtime)) {
    return(1e10) # A penalty value so this parameter set is ignored
  }
  
  out <- as.data.frame(out)
  
  # Calculate the proportion of infected children
  out$I <- out$Ihh + out$Ihw + out$Ihf 
  
  # Check if prevalence values are valid (between 0 and 1)
  # The solver can finish but return negative or missing values
  prev = out[times_agg_mid, "I"]
  
  if (any(is.na(prev)) || any(prev <= 0) || any(prev >= 1)) {
    return(1e10)
  }
  
  n_samp = num.samples.day * samp_freq
  
  # Calculate NLL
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

source("2_SimulateTrueData_mAvg.R")

# Create observed prevalence data
daily_cases <- rbinom(length(out_ODE$I), 
                      size = num.samples.day,
                      prob = out_ODE$I)
# Time steps for ODE
set.ODEtime <- seq(1:study_duration)

# Set the sampling frequency and aggregated cases
# (same weeks as in 3.2_CalculateNLL_noise_likCI.R, without the first year of data)
start_day <- 365
end_day   <- max(set.ODEtime)

# Define the start of each sampling window
times_agg_start <- seq(start_day, end_day - samp_freq, by = samp_freq)

# Define the midpoints for these specific windows
times_agg_mid <- times_agg_start + round(samp_freq / 2)

# Calculate aggregated cases for those specific windows
agg_cases <- numeric(length(times_agg_start))
for (i in 1:length(times_agg_start)) {
  tim <- times_agg_start[i]
  agg_cases[i] <- sum(daily_cases[tim:(tim + samp_freq - 1)])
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

# The C code needs one water value and one food value for each day
stopifnot(length(Wt_fit) == M, length(Ft_fit) == M)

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

# Difference between food and water, to see which pathway is larger
res_diff <- as.numeric(res_out$betaF) - as.numeric(res_out$betaW)

# Calculate medians and 95% CrI of all variables
out_pars <- as.data.frame(cbind(

  true_beta_I = true_beta_I, 
  true_beta_F = true_beta_F, 
  true_beta_W = true_beta_W,
  
  betaI_med = median(as.numeric(res_out$betaI)), 
  betaF_med = median(as.numeric(res_out$betaF)), 
  betaW_med = median(as.numeric(res_out$betaW)),  
  
  betaI_l = quantile(as.numeric(res_out$betaI), probs = 0.025)[[1]],
  betaI_u = quantile(as.numeric(res_out$betaI), probs = 0.975)[[1]],
  betaF_l = quantile(as.numeric(res_out$betaF), probs = 0.025)[[1]],
  betaF_u = quantile(as.numeric(res_out$betaF), probs = 0.975)[[1]],
  betaW_l = quantile(as.numeric(res_out$betaW), probs = 0.025)[[1]],
  betaW_u = quantile(as.numeric(res_out$betaW), probs = 0.975)[[1]],
  
  diff_med = median(res_diff),
  diff_l = quantile(res_diff, probs = 0.025)[[1]],
  diff_u = quantile(res_diff, probs = 0.975)[[1]]
  
))
  

#------------------------------------------------------------------------------#
# Rerun ODE with median
#------------------------------------------------------------------------------#
# Initial states for ODE
set.x0        <- c(S[1], Ihh[1], Ihw[1], Ihf[1], R[1])
names(set.x0) <- c('S', 'Ihh',  'Ihw',  'Ihf',  'R')

resamp.pars <- as.numeric(c(
  as.numeric(out_pars$betaI_med), 
  as.numeric(out_pars$betaW_med), 
  as.numeric(out_pars$betaF_med), 
  gamma, omega, b, mu,
  length(times_d),  
  Wt_fit, Ft_fit
))

out_est <- ode(y = set.x0,
               times  = set.ODEtime,
               func   = "sirwf_derivs", # Name of the C function
               parms  = resamp.pars,
               dllname = "sirwf",       # Must match the .so file name
               initfunc = "initmod",
               method = 'vode')
out_est <- as.data.frame(out_est)

# Calculate the proportion of infected children (regardless of transmission routes)
out_est <- out_est %>%
  mutate(I = Ihh + Ihw + Ihf,
         prop_Ihh = Ihh/I,
         prop_Ihw = Ihw/I,
         prop_Ihf = Ihf/I) %>%
  select(time, I, prop_Ihh:prop_Ihf) %>%
  pivot_longer(cols = prop_Ihh:prop_Ihf) %>%
  mutate(type = "Smoothing via moving average")

    
saveRDS(out_pars, file=paste0("samps50_noise_unscaled/smoothing_sensitivity_analysis/results/pars_mAvg.RDS"))
saveRDS(out_est, file=paste0("samps50_noise_unscaled/smoothing_sensitivity_analysis/results/time_series_mAvg.RDS"))
saveRDS(res_out, file=paste0("samps50_noise_unscaled/smoothing_sensitivity_analysis/results/resamples_mAvg.RDS"))

