################################################################################
# 
#   PROJECT: Identifiability analysis paper
#
#   Table and figure for eAppendix 4 (sine curve vs. 4-week moving average).
#   Run after 3.2_CalculateNLL_noise_likCI.R (Scenario ii-B, noisy dataset 1)
#   and 3.2_CalculateNLL_noise_1mAvg.R.
# 
################################################################################

project_dir <- Sys.getenv("SIRWF_DIR", unset = getwd())
setwd(project_dir)

library(dplyr)
library(ggplot2)

out_dir <- "samps50_noise_unscaled/smoothing_sensitivity_analysis/results/"

#------------------------------------------------------------------------------#
# Table
#------------------------------------------------------------------------------#

sine <- readRDS("samps50_noise_unscaled/par_capture_res/beta_B_phi_ii_iTask_1_.RDS")
mavg <- readRDS(paste0(out_dir, "pars_mAvg.RDS"))

fmt <- function(m, l, u) sprintf("%.3f (%.3f, %.3f)", m, l, u)

tab <- data.frame(
  smoothing = c("Sine curve", "4-week moving average"),
  betaI = c(fmt(sine$med_betaI, sine$lower_betaI, sine$upper_betaI),
            fmt(mavg$betaI_med, mavg$betaI_l, mavg$betaI_u)),
  betaF = c(fmt(sine$med_betaF, sine$lower_betaF, sine$upper_betaF),
            fmt(mavg$betaF_med, mavg$betaF_l, mavg$betaF_u)),
  betaW = c(fmt(sine$med_betaW, sine$lower_betaW, sine$upper_betaW),
            fmt(mavg$betaW_med, mavg$betaW_l, mavg$betaW_u)),
  betaF_minus_betaW = c(fmt(sine$med_diff, sine$lower_diff, sine$upper_diff),
                        fmt(mavg$diff_med, mavg$diff_l, mavg$diff_u)))
print(tab)
write.csv(tab, paste0(out_dir, "eAppendix4_table.csv"), row.names = FALSE)

#------------------------------------------------------------------------------#
# Figure
#------------------------------------------------------------------------------#

# Same simulated data as in the analysis (Scenario ii-B, noisy dataset 1)
true_beta_I <- 0.05; true_beta_W <- 0.06; true_beta_F <- 0.09
phi_W <- 365/4; phi_F <- 365/6
noise <- "noise"; study_duration_yrs <- 3; seed <- 1
source("2_SimulateTrueData_mAvg.R")

panels <- c("A. Water, W(t)", "B. Food, F(t)")
types  <- c("True curve", "Fitted sine curve", "4-week moving average")

lines_df <- rbind(
  data.frame(day = times_d, value = Wt_mean,       type = types[1], panel = panels[1]),
  data.frame(day = times_d, value = Wt_fit_smooth, type = types[2], panel = panels[1]),
  data.frame(day = times_d, value = Wt_fit,        type = types[3], panel = panels[1]),
  data.frame(day = times_d, value = Ft_mean,       type = types[1], panel = panels[2]),
  data.frame(day = times_d, value = Ft_fit_smooth, type = types[2], panel = panels[2]),
  data.frame(day = times_d, value = Ft_fit,        type = types[3], panel = panels[2])) %>%
  mutate(type = factor(type, levels = types))

points_df <- rbind(
  data.frame(day = times_d, value = Wt_noise, panel = panels[1]),
  data.frame(day = times_d, value = Ft_noise, panel = panels[2])) %>%
  mutate(weekly = ifelse(day %in% times_agg_env, "Weekly value used for moving average", "Daily value with noise"))

# Methods:
# 1. Simulated daily water and food contamination with log-normal noise (SD 0.25), Scenario ii-B, dataset 1.
# 2. Fitted a sine curve to the daily noisy values.
# 3. Took one value per week, averaged over 4 weeks, and joined the averages with straight lines.
fig <- ggplot() +
  geom_point(aes(day, value, shape = weekly, color = weekly), data = points_df, size = 0.9) +
  geom_line(aes(day, value, linetype = type, linewidth = type, group = type,
                color = type), data = lines_df) +
  facet_wrap(~panel, ncol = 1) +
  scale_color_manual(values = c("True curve" = "black", "Fitted sine curve" = "#0072B2",
                                "4-week moving average" = "#D55E00",
                                "Daily value with noise" = "grey80",
                                "Weekly value used for moving average" = "grey45"), guide = "none") +
  scale_shape_manual(name = NULL, values = c("Daily value with noise" = 16, "Weekly value used for moving average" = 1),
                     guide = guide_legend(order = 2, override.aes = list(color = c("grey80", "grey45"), size = 1.8))) +
  scale_linetype_manual(name = NULL, values = c("solid", "22", "solid"),
                        guide = guide_legend(order = 1, override.aes = list(color = c("black", "#0072B2", "#D55E00")))) +
  scale_linewidth_manual(name = NULL, values = c(0.8, 0.9, 0.6), guide = guide_legend(order = 1)) +
  scale_x_continuous(breaks = seq(0, 1000, 200), limits = c(0, 1105), expand = expansion(mult = 0.01)) +
  labs(x = "Time (days)", y = "Pathogen concentration") +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(hjust = 0, face = "bold", size = 10),
        legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "pt"),
        legend.key.width = unit(26, "pt"), axis.text = element_text(color = "black"))

ggsave(paste0(out_dir, "eAppendix4_figure.png"), fig, width = 6.5, height = 6, dpi = 300)
