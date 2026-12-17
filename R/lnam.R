if (!requireNamespace("sna", quietly = TRUE)) {
  install.packages("sna", repos = "https://cloud.r-project.org")
}

# Evaluate the joint information without differencing across singularities of I - rho A.
nam_beta_se <- function(fit, x, Ay, lambda) {
  rho <- as.numeric(fit$rho1)
  variance <- as.numeric(fit$sigmasq)
  Z <- cbind(x, Ay)
  info <- crossprod(Z) / variance
  info[2, 2] <- info[2, 2] + sum((lambda / (1 - rho * lambda))^2)
  cross <- as.numeric(crossprod(Z, fit$disturbances)) / variance^2
  info <- rbind(cbind(info, cross), c(cross, length(x) / (2 * variance^2)))
  sqrt(chol2inv(chol(info))[1, 1])
}

estimate_lnam_prewhiten_vectors <- function(adjacency, x, y, eig = eigen(adjacency)) {
  # Test the coefficient of X in the NAM for Y given X.
  fit <- sna::lnam(y, x = x, W1 = adjacency)
  se <- nam_beta_se(fit, x, as.numeric(adjacency %*% y), eig$values)
  t_value <- fit$beta / se
  lnam_p <- 2 * pt(abs(t_value), fit$df.residual, lower.tail = FALSE)

  # For pre-whitening, fit a separate NAM to each variable without covariates.
  # The inverse square root has eigenvalues |1 - rho * lambda| / sigma.
  whiten <- function(z) {
    model <- sna::lnam(z, W1 = adjacency)
    weights <- abs(1 - as.numeric(model$rho1) * eig$values) / as.numeric(model$sigma)
    stopifnot(all(is.finite(weights)), all(weights > 0))
    as.numeric(eig$vectors %*% (weights * crossprod(eig$vectors, z)))
  }

  list(covariate_pre = whiten(x), outcome_pre = whiten(y),
       beta = coef(fit)[1], rho = coef(fit)[2], lnam_p = lnam_p)
}
