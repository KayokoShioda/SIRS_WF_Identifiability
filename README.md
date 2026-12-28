# Identifiability of transmission pathways in a SIRS model

This repository holds the R and C code for a simulation study. The code was written by Kayoko Shioda and Anne Shapiro. The study asks when seasonal prevalence data can separate three transmission pathways of an enteric infection (*Campylobacter*): person-to-person, water, and food.

We simulate prevalence from a SIRS model with known transmission rates. We then estimate those rates from the simulated data by Sobol sampling and importance resampling, and check whether each rate can be identified.

## Scenarios

There are 16 scenarios, one for each combination of the two settings below.

| Argument 1 | Scenario | beta_I | beta_W | beta_F | Food to water ratio |
|---|---|---|---|---|---|
| 1 | A | 0.05 | 0.075 | 0.075 | 1 |
| 2 | B | 0.05 | 0.06 | 0.09 | 1.5 |
| 3 | C | 0.05 | 0.05 | 0.10 | 2 |
| 4 | D | 0.05 | 0.03 | 0.12 | 4 |

| Argument 2 | Scenario | Offset between the food and water peaks |
|---|---|---|
| 1 | i | 0 months |
| 2 | ii | 1 month |
| 3 | iii | 3 months |
| 4 | iv | 6 months |

## Files

| File | What it does |
|---|---|
| `1_ParametersForDataSimulation.R` | Sets parameters, creates the food and water time series, and defines the SIRS model. Called by the step 2 scripts. |
| `2_SimulateTrueData.R` | Simulates the true data. Called by the step 3.2 scripts. |
| `2_SimulateTrueData_mAvg.R` | Version of step 2 for the moving-average sensitivity analysis. It takes a 4-week moving average of the weekly water and food data, then connects the weekly averages with straight lines to get daily values for the model. The setting `center_window` places each average at the middle of its 4-week window. |
| `3.1_GenerateSamples_50.R` | Generates the Sobol samples, analysis without noise. |
| `3.1_GenerateSamples_50_noise.R` | Generates the Sobol samples, analysis with noise. |
| `3.2_CalculateNLL_likCI.R` | Calculates the likelihood of each sample and resamples, without noise. |
| `3.2_CalculateNLL_noise_likCI.R` | The same step with noise. One run is one noisy dataset. |
| `3.2_CalculateNLL_noise_1mAvg.R` | Moving-average sensitivity analysis. The scenario is set inside the script (Scenario ii-B). |
| `eAppendix4_moving_average.R` | Table and figure comparing the sine curve and the moving average (eAppendix 4). |
| `sirwf.c` | The SIRS model in C. Used by the main analysis and the sensitivity analysis. |
| `no_noise_50_unscaled.Rmd` | Tables and figures, without noise. |
| `noise_50_all.Rmd` | Tables and figures, with noise. |


## Setup

1. Install R (we used version 4.4.0) and these packages.

   ```r
   install.packages(c("deSolve", "dplyr", "tidyr", "SobolSequence", "tictoc", "beepr",
                      "zoo", "ggplot2", "stringr", "knitr", "rmarkdown"))
   ```

2. Go to the repository folder and compile the C code. This needs a C compiler.

   ```bash
   R CMD SHLIB sirwf.c
   ```

   The scripts load `sirwf.so`, which is what this creates on Linux and macOS. The no-noise step 3.2 uses `parallel::mclapply`, which does not run in parallel on Windows. That step also needs a computer with at least 3 cores.

3. Create the output folders. The scripts do not create them.

   ```bash
   mkdir -p samps50_unscaled/results/{Sobol_samples,time_series,true_ts,optimized_pars,all_resamples}
   mkdir -p samps50_unscaled/visualizations
   mkdir -p samps50_noise_unscaled/results/Sobol_samples
   mkdir -p samps50_noise_unscaled/par_capture_res
   mkdir -p samps50_noise_unscaled/smoothing_sensitivity_analysis/results
   ```

### Folder path

Run everything from the repository folder and no path needs to change. To keep the project somewhere else, set the environment variable `SIRWF_DIR` to that folder.

## Running the analysis

Each step 3.2 run solves the model 2 million times, so expect it to take many hours. On our cluster, we allowed up to 72 hours for one scenario without noise and 12 hours for one noisy dataset. The loops below show every run that is needed, one after another. In practice, run them in parallel on a computing cluster, with each `Rscript` line as its own job. Finish each step before starting the next one.

### Without noise

Step 3.1 generates the Sobol samples for the 16 scenarios.

```bash
for beta in 1 2 3 4; do
  for phi in 1 2 3 4; do
    Rscript 3.1_GenerateSamples_50.R $beta $phi 1 50 7 2000000
  done
done
```

Step 3.2 estimates the transmission rates for the 16 scenarios.

```bash
for beta in 1 2 3 4; do
  for phi in 1 2 3 4; do
    Rscript 3.2_CalculateNLL_likCI.R $beta $phi 1 50 7 2000000 2
  done
done
```

Then knit `no_noise_50_unscaled.Rmd`.

### With noise

Step 3.1 generates the Sobol samples for the 16 scenarios.

```bash
for beta in 1 2 3 4; do
  for phi in 1 2 3 4; do
    Rscript 3.1_GenerateSamples_50_noise.R $beta $phi 2 50 7 2000000 30
  done
done
```

Step 3.2 estimates the transmission rates for 200 noisy datasets in each scenario, which is 3,200 runs in total. The environment variable `SGE_TASK_ID` gives the number of the noisy dataset (1 to 200). The script also uses it as the random seed, so it must be set for every run. Array jobs on Sun Grid Engine set it automatically.

```bash
for beta in 1 2 3 4; do
  for phi in 1 2 3 4; do
    for dataset in $(seq 1 200); do
      SGE_TASK_ID=$dataset Rscript 3.2_CalculateNLL_noise_likCI.R $beta $phi 2 50 7
    done
  done
done
```

Then knit `noise_50_all.Rmd`.

### Moving-average sensitivity analysis

Run this after the analysis with noise, because it uses the same Sobol samples and compares the results. It uses noisy dataset number 1 of Scenario ii-B, which is set inside the script.

```bash
Rscript 3.2_CalculateNLL_noise_1mAvg.R
```

The estimates and 95% credible intervals are saved in `samps50_noise_unscaled/smoothing_sensitivity_analysis/results/pars_mAvg.RDS`. The sine curve results for the same dataset come from the main analysis, in `samps50_noise_unscaled/par_capture_res/beta_B_phi_ii_iTask_1_.RDS`. The next script makes the table and figure.

```bash
Rscript eAppendix4_moving_average.R
```

### Arguments

The arguments are, in order:

1. Transmission rate scenario (1 to 4 for A to D)
2. Seasonality scenario (1 to 4 for i to iv)
3. Noise (1 = without, 2 = with)
4. Number of stool samples per day
5. Number of days in each aggregation period
6. Number of Sobol samples. The step 3.2 scripts and `3.1_GenerateSamples_50.R` always use 2,000,000.
7. Extra setting that does not affect the results
