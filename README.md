# Disentangling network dependence among multiple variables

R code for [Accounting for shared network dependence in
association studies](https://arxiv.org/abs/2506.20974).

## Simulation study (Table 1)

```r
source("simulation/01_generate_data.R", chdir = TRUE)
source("simulation/02_run_analysis.R", chdir = TRUE)
source("simulation/03_make_table.R", chdir = TRUE)
```

The simulation considers weak, medium and strong network dependence under the direct transmission process at *t* = 1 and the equilibrium transmission process. The default is 500 replications per setting. For a short run, reduce `n_sim` in `simulation/01_generate_data.R` before running the scripts in order.

| Step | Output | Contents |
| --- | --- | --- |
| 1 | `simulation/data/simulations.rds` | Network and simulated variables X and Y |
| 2 | `simulation/results/analysis.rds` | Model fits and pre-whitened variables |
| 3 | `simulation/results/table1.csv` | Rejection rates for the tests in Table 1 |

Step 2 runs simulation replications in parallel using up to four workers by default. Step 3 uses the saved results from Steps 1 and 2 to calculate the rejection rates in Table 1.

## Reproduce Figures 1 and 2

```r
source("illustrations/01_figures.R", chdir = TRUE)
```

The script generates a network with 10 nodes and 15 ties. It saves `figure1.pdf`, `figure2.pdf` and the individual panels in `illustrations/figures/`, and the variance-covariance matrices in `illustrations/results/illustration_matrices.rds`.

## Example with artificial FHS data

Because access to the Framingham Heart Study (FHS) data is restricted, we provide an example using artificially generated data to illustrate how to apply the two approaches discussed in the paper.

Following the FHS application in Section 6, we consider the association between body mass index (BMI) and height-indexed left ventricular mass (LVM), adjusting for age, sex, and systolic blood pressure. The example generates a familial network and network-dependent variables and applies both pre-whitening with the proposed covariance specification (*d* = 2) and the network autocorrelation model (NAM).

```r
source("examples/run_analysis.R")
```

The script displays the generated familial network and reports the estimated BMI coefficient, standard error, and 95% confidence interval for each approach.

The following results are obtained using the artificial data:

| Method | Estimate (SE) | 95% CI |
|---|---|---|
| Pre-whitening (*d* = 2) | 2.052 (0.300) | (1.465, 2.640) |
| NAM | 2.140 (0.310) | (1.526, 2.755) |

To apply the methods to your own dataset, replace the data generation steps in `examples/run_analysis.R` with your own adjacency matrix `A` and data frame `dat`. The pre-whitening approach is implemented in `fit()` in `R/fit.R`.

The Framingham Heart Study data are not included.
