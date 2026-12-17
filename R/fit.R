# Adjusted pre-whitening with the proposed covariance specification (d = 2).
# A is the symmetric adjacency matrix, D the full-rank design, and Y the outcome.
# beta_column selects the coefficient of interest in D.
# Include the intercept in D so it is transformed with the other columns.
# The first- and second-order covariance coefficients may have either sign.

fit <- function(A, D, Y, beta_column) {
  A <- as.matrix(A)
  D <- as.matrix(D)
  Y <- as.numeric(Y)
  stopifnot(isSymmetric(A), nrow(A) == length(Y), nrow(D) == length(Y),
            all(is.finite(A)), all(is.finite(D)), all(is.finite(Y)),
            qr(D)$rank == ncol(D))
  n <- length(Y); p <- ncol(D)
  k <- beta_column
  stopifnot(is.numeric(k), length(k) == 1L, is.finite(k), k == floor(k), k >= 1, k <= p)

  # In the eigenbasis of A, the covariance eigenvalues are quadratic in lambda.
  eg <- eigen(A, symmetric = TRUE)
  lambda <- eg$values; U <- eg$vectors
  B <- cbind(1, lambda, lambda^2)
  stopifnot(qr(B)$rank == 3L)
  Z <- crossprod(U, D)
  y <- as.numeric(crossprod(U, Y))
  epsilon <- 1e-8

  # For fixed covariance parameters, estimate the regression coefficients by GLS.
  profile <- function(theta) {
    v <- as.numeric(B %*% theta)
    if (any(!is.finite(v)) || min(v) <= 0) return(NULL)
    info <- crossprod(Z, Z / v)
    beta <- as.numeric(solve(info, crossprod(Z, y / v)))
    residual <- as.numeric(y - Z %*% beta)
    list(v = v, beta = beta, residual = residual,
      value = 0.5 * sum(log(v) + residual^2 / v))
  }
  fn <- function(theta) {
    z <- profile(theta)
    if (is.null(z)) return(Inf)
    z$value
  }
  gr <- function(theta) {
    z <- profile(theta)
    as.numeric(crossprod(B, 0.5 * (1 / z$v - z$residual^2 / z$v^2)))
  }
  ols <- lm.fit(Z, y)
  v0 <- mean(ols$residuals^2)
  stopifnot(v0 > 100 * epsilon)
  # Choose five starting points with positive covariance eigenvalues.
  radius <- max(1, max(abs(lambda)))
  first <- 0.2 * v0 / radius
  second <- 0.2 * v0 / radius^2
  starts <- rbind(c(v0, 0, 0), c(v0, first, 0), c(v0, -first, 0),
                  c(v0, 0, second), c(v0, 0, -second))
  best <- NULL
  for (i in seq_len(nrow(starts))) {
    candidate <- tryCatch(
      constrOptim(starts[i, ], fn, gr, ui = B, ci = rep(epsilon, n),
                  method = "BFGS", mu = 1e-8, outer.eps = 1e-12,
                  control = list(maxit = 3000, reltol = 1e-14)),
      error = function(e) NULL
    )
    if (is.null(candidate) || candidate$convergence != 0) next
    value <- fn(candidate$par)
    if (is.finite(value) && (is.null(best) || value < best$value)) {
      best <- list(theta = candidate$par, value = value, convergence = candidate$convergence)
    }
  }
  if (is.null(best)) stop("No starting point converged.")

  # Evaluate the full joint information at the profile likelihood solution.
  theta <- best$theta
  z <- profile(theta)
  beta <- z$beta
  v <- z$v
  e <- z$residual
  Hbb <- crossprod(Z, Z / v)
  Hbg <- crossprod(Z, B * as.numeric(e / v^2))
  Hgg <- crossprod(B, B * as.numeric(-0.5/v^2 + e^2/v^3))
  H <- rbind(cbind(Hbb, Hbg), cbind(t(Hbg), Hgg))
  H <- (H + t(H)) / 2
  min_hessian <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
  score_max <- max(abs(c(crossprod(Z, e / v), gr(theta))))
  if (min(v) <= 100 * epsilon || min_hessian <= 1e-8 || score_max > 1e-3)
    stop("Boundary/curvature/score check failed; do not report ordinary Hessian CI.")
  vcov_full <- solve(H)
  names(beta) <- colnames(D); names(theta) <- paste0("theta", 0:2)
  se <- sqrt(diag(vcov_full)[seq_len(p)])
  stopifnot(all(is.finite(se)), all(se > 0))

  results <- data.frame(
    method = "Pre-whitening with the covariance structure d=2",
    estimate = beta[k], std_error = se[k],
    ci_lower_95 = beta[k] - 1.96 * se[k], ci_upper_95 = beta[k] + 1.96 * se[k],
    coefficient_p = 2 * pnorm(abs(beta[k] / se[k]), lower.tail = FALSE),
    n = n, row.names = NULL
  )
  list(coefficients = beta, theta = theta, full_vcov = vcov_full, results = results,
       quality = data.frame(profile_convergence = best$convergence, max_score = score_max),
       whitened_residual = as.numeric(U %*% (e / sqrt(v))),
       objective = z$value + n * log(2 * pi) / 2)
}
