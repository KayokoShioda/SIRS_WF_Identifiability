################################################################################
# 
#   PROJECT: Identifiability analysis paper
#
#      DATE: April 2026
#  CODED BY: Kayoko Shioda and Anne Shapiro
# 
################################################################################

library(deSolve)
#------------------------------------------------------------------------------#
# 1. Run the script that sets up parameters and creates functions for data
#    simulation
#------------------------------------------------------------------------------#

source("1_ParametersForDataSimulation.R")

#------------------------------------------------------------------------------#
# 2. Simulate data by running ODE
#------------------------------------------------------------------------------#

times_d <- seq(1, study_duration +7, by=1)

parms <- c(true_beta_I, true_beta_W, true_beta_F, true_gamma, true_omega,  
           length(times_d), Wt_mean, Ft_mean)

# Run ODE
out_ODE <- ode(y = x0,                # initial state values
               t = 1:study_duration,  # Time steps (dt)
               func   = SIRWF_model , # ODE function created in '1_ParametersForDataSimulation.R'
               parms  = parms,        # Vector containing rates moving from one compartment to the other
               method = 'vode')       # Method that performs integration (lsode, ode45, etc.)
out_ODE <- as.data.frame(out_ODE)

# Calculate the total proportion infected, I (adding all 3 transmission pathways)
out_ODE$I <- out_ODE$Ihh + out_ODE$Ihw + out_ODE$Ihf 

#------------------------------------------------------------------------------#
# 3. Smooth Ft and Wt
#------------------------------------------------------------------------------#

env_samp_freq <- 7 
times_agg_env <- seq(1, nrow(out_ODE), by=env_samp_freq) # in days

# Negative log-likelihood of a sine curve, used to smooth the data
# model = a + b*sin(c*2*pi*(time_d+d)/365) (want to estimate a, b, c, d)

fit_sinusoid= function(par,data,times){
  a=par[1]
  b=par[2]
  c=par[3]
  d=par[4]
  model = a + b*sin(c*2*pi*(time_d+d)/365)
  NLL = -sum(dlnorm(data, mean = log(model), sd = 0.25))
  return(NLL)
}


if (noise == "none"){
  Ft_fit = Ft_mean; Wt_fit = Wt_mean
}else{
  df <- data.frame(time = time_d[times_agg_env], Ft = Ft_noise[times_agg_env], Wt = Wt_noise[times_agg_env])
  
  df$Ft_fit <- zoo::rollmean(df$Ft, k = 4, fill = "extend", align = "center")
  df$Wt_fit <- zoo::rollmean(df$Wt, k = 4, fill = "extend", align = "center")
  
  # The model runs on a daily time step, so connect the weekly moving averages
  # with straight lines to get one value per day. Days after the last weekly 
  # value keep that value (rule = 2).
  # 
  # With k = 4, rollmean averages the week before, the current week, and the two
  # weeks after. The middle of that window is 3.5 days after the current week. 
  # center_window = TRUE places each average at the middle of its window. 
  # center_window = FALSE places it at the current week, 3.5 days too early.
  center_window <- TRUE
  day_shift <- ifelse(center_window, env_samp_freq/2, 0)
  Ft_fit <- approx(x = df$time + day_shift, y = df$Ft_fit, xout = times_d, rule = 2)$y
  Wt_fit <- approx(x = df$time + day_shift, y = df$Wt_fit, xout = times_d, rule = 2)$y
  
  # Fitted sine curve, for comparison
  outF = optim(c(2.5, 2.5, 1, phi_F), fit_sinusoid, data=Ft_noise, times = times_agg_env[times_agg_env>365])
  Ft_fit_smooth = outF$par[1] + outF$par[2]*sin(outF$par[3]*2*pi*(times_d+outF$par[4])/365)
  Ft_fit_smooth <- ifelse(Ft_fit_smooth < 0, 0, Ft_fit_smooth)


  outW = optim(c(2.5, 2.5, 1, phi_W), fit_sinusoid, data=Wt_noise, times = times_agg_env[times_agg_env>365])
  Wt_fit_smooth = outW$par[1] + outW$par[2]*sin(outW$par[3]*2*pi*(times_d+outW$par[4])/365)
  Wt_fit_smooth <- ifelse(Wt_fit_smooth < 0, 0, Wt_fit_smooth)

}
