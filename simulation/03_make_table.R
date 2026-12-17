# Step 3: Calculate the rejection rates in Table 1.
source("../R/summary.R")

simulations <- readRDS("data/simulations.rds")$simulations
fits <- readRDS("results/analysis.rds")

# Do not combine newly generated data with fits from a previous run.
if (!identical(fits$simulation_md5, unname(tools::md5sum("data/simulations.rds")))) {
  stop("The fits do not match the simulated data. Run 02_run_analysis.R again.")
}

rejection_rates <- summarize_rejection_rates(
  simulations, fits$mle_adjustments, fits$lnam_adjustments
)

# Table 1 lists direct transmission first, from weak to strong dependence.
table1 <- rejection_rates[rev(seq_len(nrow(rejection_rates))), ]
rownames(table1) <- NULL
write.csv(table1, "results/table1.csv", row.names = FALSE)
print(table1, row.names = FALSE)
