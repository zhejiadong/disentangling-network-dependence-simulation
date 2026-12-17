# Step 2: Fit both models and pre-whiten X and Y in each replication.
source("../R/prewhiten.R")
source("../R/lnam.R")

simulation_md5 <- unname(tools::md5sum("data/simulations.rds"))
simulation_data <- readRDS("data/simulations.rds")
simulations <- simulation_data$simulations
adjacency <- simulation_data$network$adjacency
adjacency_eig <- eigen(adjacency)

# Use X and Y at t = 1 or at equilibrium.
fit_replication <- function(dataset, start) {
  x <- dataset$covariate[[2]]
  y <- dataset$outcome[[2]]
  list(
    mle = estimate_mle_prewhiten_vectors(
      adjacency, x, y, initial_values = start, eig = adjacency_eig
    ),
    nam = estimate_lnam_prewhiten_vectors(adjacency, x, y, eig = adjacency_eig)
  )
}

# Use at most four workers by default. Set table1.workers to 1 for a serial run.
cores <- parallel::detectCores(logical = FALSE)
default_workers <- min(4L, max(1L, cores - 1L, na.rm = TRUE))
workers <- min(getOption("table1.workers", default_workers), max(lengths(simulations)))
stopifnot(workers >= 1, workers == floor(workers))

fit_settings <- function() {
  if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, function(paths) .libPaths(paths), .libPaths())
    parallel::clusterExport(cl, c("adjacency", "adjacency_eig", "constrain_variance_params",
                                  "solve_marginal", "estimate_mle_prewhiten_vectors",
                                  "nam_beta_se", "estimate_lnam_prewhiten_vectors"),
                            envir = environment(fit_replication))
  }

  mle_adjustments <- lnam_adjustments <- list()
  for (setting in names(simulations)) {
    datasets <- simulations[[setting]]
    starts <- replicate(length(datasets), {
      initial <- runif(3, 0.01, c(1, 0.5, 0.5))
      constrain_variance_params(initial, adjacency_eig$values)
    }, simplify = FALSE)

    fits <- if (workers == 1L) {
      Map(fit_replication, datasets, starts)
    } else {
      parallel::clusterMap(cl, fit_replication, datasets, starts)
    }
    mle_adjustments[[setting]] <- lapply(fits, `[[`, "mle")
    lnam_adjustments[[setting]] <- lapply(fits, `[[`, "nam")
  }
  list(simulation_md5 = simulation_md5, mle_adjustments = mle_adjustments,
       lnam_adjustments = lnam_adjustments)
}

# Restore the random number state from Step 1.
.Random.seed <- simulation_data$rng_after_generation
analysis_results <- fit_settings()
dir.create("results", showWarnings = FALSE)
saveRDS(analysis_results, "results/analysis.rds")
