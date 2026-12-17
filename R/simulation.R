if (!requireNamespace("igraph", quietly = TRUE)) {
  install.packages("igraph", repos = "https://cloud.r-project.org")
}

# Use the same network for the direct and equilibrium transmission processes.
make_erdos_renyi_network <- function(popn = 500, edges = 500, seed = 321) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  graph <- igraph::sample_gnm(popn, edges)
  adjacency <- as.matrix(igraph::as_adjacency_matrix(graph))

  list(graph = graph, adjacency = adjacency, popn = popn, edges = edges, seed = seed)
}

simulate_scenarios <- function(adjacency, n_sim = 500, rho = c(0.29, 0.27, 0.25),
                               k = c(0.9, 0.8, 0.7), alpha = c(0.1, 0.2, 0.3),
                               epsilon = 0.1, seed = 321) {
  n <- nrow(adjacency)
  settings <- c(paste0("lnam_rho_", rho), paste0("direct_k_", k, "_alpha_", alpha))
  simulations <- setNames(rep(list(vector("list", n_sim)), length(settings)), settings)

  # Draw equilibrium errors separately to preserve the initial values and direct draws.
  set.seed(seed, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  errors <- array(rnorm(n * n_sim * 2 * length(rho), sd = epsilon),
                  dim = c(n, n_sim, 2, length(rho)))  # node, replication, X or Y, setting
  systems <- lapply(rho, function(r) qr(diag(n) - r * adjacency))
  equilibrium <- function(j, error) {
    y0 <- rnorm(n)
    y <- qr.solve(systems[[j]], y0 + error)
    list(time0 = y0, timeequl = as.numeric(y))
  }

  direct <- function(j) {
    y0 <- rnorm(n)
    y <- k[j] * adjacency %*% y0 + alpha[j] * y0 + rnorm(n, sd = epsilon)
    list(time0 = y0, time1 = as.numeric(y))
  }

  # The original Table 1 draws begin at this position in the seed-321 stream.
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  invisible(runif(9501525L))
  for (i in seq_len(n_sim)) {
    for (j in seq_along(rho)) {
      simulations[[j]][[i]] <- list(covariate = equilibrium(j, errors[, i, 1, j]),
                                     outcome = equilibrium(j, errors[, i, 2, j]))
    }
    for (j in seq_along(k)) {
      simulations[[length(rho) + j]][[i]] <- list(covariate = direct(j), outcome = direct(j))
    }
  }
  simulations
}
