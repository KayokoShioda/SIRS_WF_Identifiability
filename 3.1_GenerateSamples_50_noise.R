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

numsamples <- as.numeric(args[6])

pct_change <- as.numeric(args[7])

true_gamma  <- 1/14                # Recovery rate (I --> R)
true_omega  <- 1/(30.4167*2)       # Waning immunity (R --> S)
#------------------------------------------------------------------------------#
# Define ranges of each parameter
#------------------------------------------------------------------------------#
bounds_all <- as.data.frame(rbind(
  c("A", "i",   
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("A", "ii",  
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("A", "iii",
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("A", "iv",  
    0, 1,
    0, 1,
    0, 1),
  c("B", "i",   
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("B", "ii",  
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("B", "iii", 
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("B", "iv",  
    0, 1,
    0, 1,
    0, 1),
  c("C", "i",   
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("C", "ii",  
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("C", "iii",
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("C", "iv",  
    0, 1,
    0, 1,
    0, 1),
  c("D", "i",  
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("D", "ii",  
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("D", "iii", 
    0, 0.75,
    0, 0.75,
    0, 0.75),
  c("D", "iv",  
    0, 1,
    0, 1,
    0, 1)))


names(bounds_all) <- c("beta_scenario", "phi_scenario",
                       "betaF_l","betaF_u",
                       "betaI_l","betaI_u",
                       "betaW_l","betaW_u")
beta_filter <- beta_scenario; phi_filter  <- phi_scenario

bounds <- bounds_all %>% filter(beta_scenario == beta_filter , phi_scenario == phi_filter) %>%
  select(-c(beta_scenario, phi_scenario))

assign_df_row_to_environment <- function(df_row) {
  # Iterate over each column in the data frame
  for (col_name in names(df_row)) {
    # Get the value from the current column
    # For a single-row data frame, df_row[[col_name]] will be a vector of length 1
    col_value <- as.numeric(df_row[[col_name]])
    
    # Assign the value to an object in the global environment
    # The object's name will be the column name
    assign(col_name, col_value, envir = .GlobalEnv)
    
  }
}

# Create one object for each bound
assign_df_row_to_environment(bounds)

#------------------------------------------------------------------------------#
# Set up Sobol sampling
#------------------------------------------------------------------------------#

# Number of parameters you want to estimate
numparam <- 3 # betaI, betaW, betaF

# Sobol sampling
set.seed(1)
p <- sobolSequence.points(numparam, count=numsamples)

# Lower and upper bounds for the Sobol sampling
lhs_low  <-  c(betaI_l, betaW_l, betaF_l)
lhs_high <-  c(betaI_u, betaW_u, betaF_u)

# Scale Sobol samples, using the lower and upper bounds defined above
rho <- t(lhs_low + (lhs_high - lhs_low)*t(p)) # Scaled parameter sets
names(rho) <- c("betaI", "betaW", "betaF")

saveRDS(rho, file=paste0("samps50_noise_unscaled/results/Sobol_samples/beta_", beta_scenario,
                             "_phi_", phi_scenario, "_.RDS"))
