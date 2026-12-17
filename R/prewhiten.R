# Make only the starting value feasible. Do not alter a fitted parameter.
constrain_variance_params <- function(theta, lambda) {
  minimum <- min(theta[2] * lambda + theta[3] * lambda^2) + theta[1]
  if (minimum <= 0) theta[1] <- theta[1] - minimum + 0.01
  theta
}

# Fit the Gaussian likelihood on the positive-definite domain. Infeasible
# trial steps cost more than the initial point and cannot be accepted.
solve_marginal <- function(z, B, start) {
  lower <- c(0.001, 0.001, 0.01)
  z2 <- z^2
  v0 <- as.vector(B %*% start)
  stopifnot(all(v0 > 0), all(start >= lower))
  outside <- sum(log(v0) + z2 / v0) + length(z)
  fn <- function(theta) {
    v <- as.vector(B %*% theta)
    if (min(v) <= 0) return(outside - length(z) * min(v))
    sum(log(v) + z2 / v)
  }
  gr <- function(theta) {
    v <- as.vector(B %*% theta)
    if (min(v) <= 0) return(-length(z) * B[which.min(v), ])
    as.vector(crossprod(B, (1 - z2 / v) / v))
  }

  # Two feasible starts guard against a local maximum near a singular covariance.
  # Select by likelihood alone, without using the association test.
  fit <- function(initial) {
    optim(initial, fn, gr, method = "L-BFGS-B", lower = lower,
          control = list(factr = 1e5, maxit = 500))
  }
  diagonal <- c(max(mean(z2), lower[1]), lower[2:3])
  opt <- fit(start)
  outside <- max(outside, fn(diagonal) + length(z))
  alt <- fit(diagonal)
  best <- min(opt$value, alt$value)
  if (alt$convergence == 0L && (opt$convergence != 0L || alt$value < opt$value)) {
    opt <- alt
  }
  if (opt$value > best + 1e-6) stop("A nonconverged fit has a higher likelihood.")

  v <- as.vector(B %*% opt$par)
  stopifnot(all(v > 0), all(opt$par >= lower))
  score <- gr(opt$par)
  score[opt$par <= lower + 1e-10 & score > 0] <- 0
  scale <- sqrt(colSums((B / v)^2))
  if (opt$convergence != 0L || max(abs(score / scale)) > 0.001)
    stop("The marginal likelihood fit did not pass the convergence check.")
  opt$par
}

# Fit the marginal covariance separately for X and Y on the same network.
estimate_mle_prewhiten_vectors <- function(adjacency, x, y, initial_values = NULL,
                                           eig = eigen(adjacency)) {
  U <- eig$vectors
  lambda <- eig$values
  if (is.null(initial_values)) {
    initial_values <- constrain_variance_params(runif(3, 0.01, c(1, 0.5, 0.5)), lambda)
  }

  B <- cbind(1, lambda, lambda^2)
  fit_variable <- function(y) {
    z <- as.vector(crossprod(U, y))
    theta <- solve_marginal(z, B, initial_values)
    list(coef = theta, whitened = as.numeric(U %*% (z / sqrt(as.vector(B %*% theta)))))
  }

  fit_x <- fit_variable(x)
  fit_y <- fit_variable(y)
  list(covariate_pre = fit_x$whitened, outcome_pre = fit_y$whitened,
       est_coef_x = fit_x$coef, est_coef_y = fit_y$coef)
}
