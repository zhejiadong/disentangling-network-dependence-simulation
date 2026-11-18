# Run from simulation/ after 01_generate_data.R.
source("../R/prewhiten.R")
source("../R/lnam.R")
simulation_md5 <- unname(tools::md5sum("data/simulations.rds"))
simulation_data <- readRDS("data/simulations.rds")
network <- simulation_data$network
adjacency <- network$adjacency
simulations <- simulation_data$simulations
rng_after_generation <- simulation_data$rng_after_generation
# Replications share a fixed network but can be fitted independently.
physical <- parallel::detectCores(logical = FALSE)
if (is.na(physical)) physical <- 1L
workers <- getOption("table1.workers", max(1L, min(4L, physical - 1L)))
stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1, workers == floor(workers))
workers <- min(workers, max(lengths(simulations)))
adjacency_eig <- eigen(adjacency)
fit_one <- function(task, method) {
  x <- task$data$covariate[[2]]
  y <- task$data$outcome[[2]]
  if (method == "finite") {
    estimate_mle_prewhiten_vectors(adjacency, x, y, initial_values = task$start, eig = adjacency_eig)
  } else {
    estimate_lnam_prewhiten_vectors(adjacency, x, y)
  }
}

mle_adjustments <- lnam_adjustments <- setNames(vector("list", length(simulations)), names(simulations))
cl <- if (workers > 1L) parallel::makePSOCKcluster(workers) else NULL
tryCatch({
  if (!is.null(cl)) {
    parallel::clusterExport(cl, c("adjacency", "adjacency_eig", "fit_one", "pre_whiten",
      "make_mle_objective", "constrain_variance_params", "estimate_mle_prewhiten_vectors",
      "estimate_lnam", "estimate_lnam_prewhiten_vectors"), envir = environment())
  }
  # Generate the same optimizer starts on the master, in the original serial order.
  .Random.seed <- rng_after_generation
  cat("Table 1 fitting with", workers, "worker(s)\n")
  for (method in c("finite", "NAM")) {
    for (scenario in names(simulations)) {
      datasets <- simulations[[scenario]]
      fits <- vector("list", length(datasets))
      for (first in seq(1L, length(datasets), by = 50L)) {
        ids <- first:min(first + 49L, length(datasets))
        tasks <- lapply(datasets[ids], function(dataset) {
          start <- if (method == "finite") constrain_variance_params(
            runif(3, c(0.01, 0.01, 0.01), c(1, 0.5, 0.5)), adjacency_eig$values)
          list(data = dataset, start = start)
        })
        fits[ids] <- if (is.null(cl)) lapply(tasks, fit_one, method = method) else
          parallel::parLapply(cl, tasks, fit_one, method = method)
        cat(scenario, method, max(ids), "/", length(datasets), "complete\n")
      }
      if (method == "finite") mle_adjustments[[scenario]] <- fits else lnam_adjustments[[scenario]] <- fits
    }
  }
}, finally = if (!is.null(cl)) parallel::stopCluster(cl))

# Inspect one fitted dataset without retaining a dense covariance for every repeat.
# Change these two indices to examine another scenario or replication.
inspect_scenario <- 1
inspect_replication <- 1
inspect_data <- simulations[[inspect_scenario]][[inspect_replication]]
mle_fit <- mle_adjustments[[inspect_scenario]][[inspect_replication]]
lnam_fit <- lnam_adjustments[[inspect_scenario]][[inspect_replication]]
coef_x <- mle_fit$est_coef_x
coef_y <- mle_fit$est_coef_y
covariance_x <- coef_x[1] * diag(nrow(adjacency)) +
  coef_x[2] * adjacency + coef_x[3] * adjacency %*% adjacency
covariance_y <- coef_y[1] * diag(nrow(adjacency)) +
  coef_y[2] * adjacency + coef_y[3] * adjacency %*% adjacency
# Extract the NAM-whitened X and Y vectors.
x_lnam_whitened <- lnam_fit$covariate_pre
y_lnam_whitened <- lnam_fit$outcome_pre
x_whitened <- mle_fit$covariate_pre
y_whitened <- mle_fit$outcome_pre

analysis_results <- list(simulation_md5 = simulation_md5,
                         mle_adjustments = mle_adjustments,
                         lnam_adjustments = lnam_adjustments)
dir.create("results", showWarnings = FALSE)
saveRDS(analysis_results, "results/analysis.rds")
