################################################################################
# 
#   PROJECT: Identifiability analysis paper
#
#      DATE: April 2026
#  CODED BY: Kayoko Shioda and Anne Shapiro
# 
################################################################################


#------------------------------------------------------------------------------#
# Set up simulation settings
#------------------------------------------------------------------------------#

# Set the study duration (duration of the simulated time series data).
study_duration <- round(365*study_duration_yrs) # in days

#------------------------------------------------------------------------------#
# Simulate the "true" concentration of Campylobacter in food (F_t, CFU/g)
# (One of two forcing functions in the model)
#------------------------------------------------------------------------------#

# Create time series for pathogen concentration in food (F_t, CFU/g) with 
# a hypothetical annual seasonality. Log-normal noise is added using rlnorm() 
# in the analysis with noise.

# Time unit
time_d  <- seq(1, study_duration+7, by=1) # time index variable

# Create the true mean of Ft and add noise
set.seed(seed)
if (noise == "none"){
    Ft_mean <- 2.5 + 2.5*sin(2*pi*(time_d + phi_F)/365) 
    summary(Ft_mean)
}else{
    Ft_mean <- 2.5 + 2.5*sin(2*pi*(time_d + phi_F)/365) 
    # Add log-normal noise around the mean 
    Ft_noise <- rlnorm(length(time_d), 
                       meanlog=log(Ft_mean), 
                       sdlog=0.25) 
    summary(Ft_noise)
    
}
  
#------------------------------------------------------------------------------#
# Simulate the "true" concentration of Campylobacter in water (W_t, CFU/mL)
# (One of two forcing functions in the model)
#------------------------------------------------------------------------------#

# Create time series for pathogen concentration in water (W_t, CFU/mL) with 
# a hypothetical annual seasonality. Log-normal noise is added using rlnorm() 
# in the analysis with noise.

set.seed(seed)
if (noise == "none"){
  Wt_mean <- 2.5 + 2.5*sin(2*pi*(time_d + phi_W)/365) 
  summary(Wt_mean)
}else{
  Wt_mean <- 2.5 + 2.5*sin(2*pi*(time_d + phi_W)/365) 
  # Add log-normal noise around the mean 
  Wt_noise <- rlnorm(length(time_d), 
                     meanlog=log(Wt_mean), 
                     sdlog=0.25) 
  summary(Wt_noise)
  
} 

#------------------------------------------------------------------------------#
# Set up other parameters for data simulation
#------------------------------------------------------------------------------#

# The "true" parameter values for the transmission dynamic model 
true_gamma  <- 1/14                # Recovery rate (I --> R)
true_omega  <- 1/(30.4167*2)       # Waning immunity (R --> S)
mu     <- 70/1000/365.25      # Background death rate for children <5 yo (70 per 1,000 population during a year at midyear of 2019)
b      <- mu

# Initialize arrays 
S    <- array(NA,study_duration) 
Ihh  <- array(NA,study_duration)
Ihw  <- array(NA,study_duration)
Ihf  <- array(NA,study_duration)
Ihe  <- array(NA,study_duration)
R    <- array(NA,study_duration)

# Set the initial condition (i.e., proportion of individuals in each status at Time 1)
S[1]   <- 0.18      
Ihh[1] <- 0.12*0.05
Ihw[1] <- 0.12*0.05 
Ihf[1] <- 0.12*0.9 
R[1]   <- 0.7 
i      <- 1

# Create a vector containing the proportion of individuals in each status at Time 1
x0        <- c(S[1], Ihh[1], Ihw[1], Ihf[1], R[1]) 
names(x0) <- c('S', 'Ihh',  'Ihw',  'Ihf',  'R') # Label the vector

#------------------------------------------------------------------------------#
# Create the SIRWF model function
#------------------------------------------------------------------------------#

# Function for linear interpolation (for Ft and Wt, used in the SIRWF_model function below)
lin_interp <- function (u,   # Time index
                        P) { # Vector that you want to interpolate (e.g., Ft and Wt)
  (P[(ceiling(u)+1)] - P[(floor(u)+1)]) * (u-floor(u)) + P[(floor(u)+1)]
}

# SIRS model with person-to-person, water, and food transmission
SIRWF_model <- function(t,       # Time 
                        x,       # Vector containing the proportion of each status 
                        parms) { # Vector storing transmission rates, etc.
  
  # Define each rate moving from one compartment to the other
  beta_I   <- parms[1]  # Transmission rate from person to person
  beta_W   <- parms[2]  # Transmission rate from water to person
  beta_F   <- parms[3]  # Transmission rate from food to person
  gamma    <- parms[4]  # Recovery rate 
  omega    <- parms[5]  # Rate of waning immunity
  M        <- parms[6] # Length of Ft and Wt (i.e., number of days in the simulation)
  Wt       <- parms[7:(7+M-1)] # Vector of Wt (pathogen concentration in water)
  Ft       <- parms[(7+M):(7+M+M-1)] # Vector of Ft (pathogen concentration in food)
  
  # Linear interpolation of the forcing functions (Ft and Wt)
  # NOTE: They need linear interpolation or the answer will depend on solver step size
  Wt_interp <- lin_interp(t, Wt)
  Ft_interp <- lin_interp(t, Ft)
  
  # Proportion of children in each status
  S   <- x[1] # Proportion of susceptible children
  Ihh <- x[2] # Proportion of children infected by other infected children
  Ihw <- x[3] # Proportion of children infected by water
  Ihf <- x[4] # Proportion of children infected by food
  R   <- x[5] # Proportion of recovered children
  
  dxdt <- numeric(length(x))
  dxdt[1] <- b - beta_I*S*(Ihh+Ihw+Ihf) - beta_W*S*Wt_interp - beta_F*S*Ft_interp - mu*S + omega*R # dS/dt
  dxdt[2] <- beta_I*S*(Ihh+Ihw+Ihf) - gamma*Ihh - mu*Ihh # dIhh/dt (person-to-person transmission)
  dxdt[3] <- beta_W*S*Wt_interp     - gamma*Ihw - mu*Ihw # dIhw/dt (water-to-person transmission)
  dxdt[4] <- beta_F*S*Ft_interp     - gamma*Ihf - mu*Ihf # dIhf/dt (food-to-person transmission)
  dxdt[5] <- gamma*(Ihh+Ihw+Ihf)    - omega*R   - mu*R   # dR/dt
  
  list(dxdt)
}

