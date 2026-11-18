# Disentangling network dependence among multiple variables

Start R in the folder containing this README. The two parts run independently.

## 1. Reproduce figures and Table 1 in the [paper](https://arxiv.org/abs/2506.20974)

```r
source("illustrations/01_figures.R", chdir = TRUE)    # Figures 1 and 2
```

The PDFs are in `illustrations/figures/`. For Table 1, run these steps in order:

```r
source("simulation/01_generate_data.R", chdir = TRUE) # Generate six simulation settings
source("simulation/02_run_analysis.R", chdir = TRUE)  # Fit the methods
source("simulation/03_make_table.R", chdir = TRUE)    # Summarize rejection proportions
```

The default is 500 replications per setting. The fitting script parallelizes replications on Windows, macOS and Linux, using up to four workers by default and leaving one physical core free when possible. To choose a worker count, set `options(table1.workers = 6L)` before sourcing step 2 (use `1L` for serial execution).

## 2. Apply pre-whitening with the covariance structure d=2 to one synthetic cohort

```r
source("examples/run_analysis.R")
```

The script generates and plots an artificial familial network. It generates (synthetic) network-dependent BMI, age, sex and systolic blood pressure, then a height-indexed left ventricular mass outcome. 

The final block calls `fit()` in `R/fit.R` to perform pre-whitening with the covariance structure d=2 as in the FHS data application. The console compares the BMI coefficient, standard error and 95% interval from both the pre-whitening appraoch and the network autocorrelation model.
To use another data, replace the generation part with a symmetric adjacency matrix `A` and a dataframe `dat`.
