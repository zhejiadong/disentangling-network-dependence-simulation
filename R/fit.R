# Pre-whitening with the covariance structure d=2.
if (!requireNamespace("ape", quietly = TRUE)) {
  install.packages("ape", repos = "https://cloud.r-project.org")
}

fit <- function(x) {
  A <- as.matrix(x$A); D <- as.matrix(x$D); Y <- as.numeric(x$Y)
  stopifnot(isSymmetric(A), nrow(A) == length(Y), nrow(D) == length(Y),
            all(is.finite(A)), all(is.finite(D)), all(is.finite(Y)),
            qr(D)$rank == ncol(D))
  n <- length(Y); p <- ncol(D)
  eg <- eigen(A, symmetric = TRUE)
  lambda <- eg$values; U <- eg$vectors
  # Fixed numerical units only; coefficients/covariance returned in original units.
  a_scale <- max(1, max(abs(lambda)))
  B <- cbind(1, lambda / a_scale, (lambda / a_scale)^2)
  stopifnot(qr(B)$rank == 3L)
  d_scale <- sqrt(colMeans(D^2))
  y_scale <- sd(Y)
  stopifnot(all(d_scale > 0), is.finite(y_scale), y_scale > 0)
  Z <- crossprod(U, sweep(D, 2, d_scale, "/"))
  y <- as.numeric(crossprod(U, Y / y_scale))
  epsilon <- 1e-8 # Numerical positivity tolerance in scaled covariance units.
  profile <- function(gamma) {
    v <- as.numeric(B %*% gamma)
    if (any(!is.finite(v)) || min(v) <= 0) return(NULL)
    info <- crossprod(Z, Z / v)
    beta <- as.numeric(solve(info, crossprod(Z, y / v)))
    residual <- as.numeric(y - Z %*% beta)
    list(v = v, beta = beta, residual = residual,
      value = 0.5 * sum(log(v) + residual^2 / v))
  }
  fn <- function(gamma) {
    z <- profile(gamma)
    if (is.null(z)) return(Inf)
    z$value
  }
  gr <- function(gamma) {
    z <- profile(gamma)
    as.numeric(crossprod(B, 0.5 * (1 / z$v - z$residual^2 / z$v^2)))
  }
  ols <- lm.fit(Z, y)
  v0 <- mean(ols$residuals^2)
  stopifnot(v0 > 100 * epsilon)
  # Deterministic starts, all strictly feasible.
  starts <- rbind(c(v0, 0, 0), c(v0, .2*v0, 0), c(v0, -.2*v0, 0),
                  c(v0, 0, .2*v0), c(v0, 0, -.2*v0))
  candidates <- vector("list", nrow(starts))
  for (i in seq_len(nrow(starts))) {
    candidates[[i]] <- tryCatch(constrOptim(starts[i, ], fn, gr,
      ui = B, ci = rep(epsilon, n), method = "BFGS", mu = 1e-8,
      control = list(maxit = 3000, reltol = 1e-11), outer.iterations = 100,
      outer.eps = 1e-10), error = function(e) list(convergence = 999L, message = conditionMessage(e)))
  }
  ok <- vapply(candidates, function(f) identical(f$convergence, 0L) &&
    !is.null(f$par) && is.finite(fn(f$par)), logical(1))
  if (!any(ok)) stop("No profile start converged; do not use a partial result.")
  good <- candidates[ok]
  best <- good[[which.min(vapply(good, function(f) fn(f$par), numeric(1)))]]
  init <- profile(best$par)
  joint_fn <- function(par) {
    beta <- par[seq_len(p)]; gamma <- par[p + seq_len(3)]
    v <- as.numeric(B %*% gamma)
    if (any(!is.finite(v)) || min(v) <= 0) return(Inf)
    e <- as.numeric(y - Z %*% beta)
    0.5 * sum(log(v) + e^2/v)
  }
  joint_gr <- function(par) {
    v <- as.numeric(B %*% par[p + seq_len(3)])
    e <- as.numeric(y - Z %*% par[seq_len(p)])
    c(-as.numeric(crossprod(Z, e/v)),
      as.numeric(crossprod(B, 0.5 * (1/v - e^2/v^2))))
  }
  joint <- constrOptim(c(init$beta, best$par), joint_fn, joint_gr,
    ui = cbind(matrix(0, n, p), B), ci = rep(epsilon, n),
    method = "BFGS", mu = 1e-8, control = list(maxit = 3000, reltol = 1e-11),
    outer.iterations = 100, outer.eps = 1e-10)
  stopifnot(joint$convergence == 0L)
  gamma <- joint$par[p + seq_len(3)]
  z <- profile(gamma)
  par <- c(z$beta, gamma)
  v <- z$v; e <- z$residual
  # Exact full observed Hessian in the same linear numerical coordinates.
  Hbb <- crossprod(Z, Z / v)
  Hbg <- crossprod(Z, B * as.numeric(e / v^2))
  Hgg <- crossprod(B, B * as.numeric(-0.5/v^2 + e^2/v^3))
  H <- rbind(cbind(Hbb, Hbg), cbind(t(Hbg), Hgg))
  H <- (H + t(H)) / 2
  min_hessian <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
  score_max <- max(abs(joint_gr(par)))
  if (min(v) <= 100 * epsilon || min_hessian <= 1e-8 || score_max > 1e-3)
    stop("Boundary/curvature/score check failed; do not report ordinary Hessian CI.")
  invH <- solve(H)
  transform <- c(y_scale/d_scale, y_scale^2/c(1, a_scale, a_scale^2))
  vcov_full <- invH * outer(transform, transform)
  beta <- z$beta * y_scale / d_scale
  theta <- gamma * y_scale^2 / c(1, a_scale, a_scale^2)
  names(beta) <- colnames(D); names(theta) <- paste0("theta", 0:2)
  se <- sqrt(diag(vcov_full)[seq_len(p)])
  k <- x$beta_column
  if (is.null(k)) k <- match("bmi", colnames(D))
  stopifnot(length(k) == 1, !is.na(k), all(is.finite(se)), all(se > 0))
  whitened_residual <- as.numeric(U %*% (e / sqrt(v)))
  white_beta <- lm.fit(Z/sqrt(v), y/sqrt(v))$coefficients * y_scale/d_scale
  equivalence_error <- max(abs(white_beta - beta))
  stopifnot(equivalence_error < 1e-6)
  mt <- ape::Moran.I(whitened_residual, A, scaled = FALSE,
                    na.rm = FALSE, alternative = "two.sided")
  list(coefficients = beta, theta = theta, full_vcov = vcov_full,
    results = data.frame(method = "Pre-whitening with the covariance structure d=2", estimate = beta[k],
      std_error = se[k], ci_lower_95 = beta[k] - 1.96*se[k],
      ci_upper_95 = beta[k] + 1.96*se[k],
      coefficient_p = 2*pnorm(abs(beta[k]/se[k]), lower.tail = FALSE),
      residual_moran_I = mt$observed, residual_moran_p_two_sided = mt$p.value,
      n = n, row.names = NULL),
    quality = data.frame(profile_convergence = best$convergence,
      joint_convergence = joint$convergence, min_variance_eigenvalue = min(v)*y_scale^2,
      min_scaled_hessian = min_hessian, max_scaled_score = score_max,
      gls_equivalence_error = equivalence_error),
    whitened_residual = whitened_residual,
    objective = joint_fn(par) + n*log(y_scale) + n*log(2*pi)/2,
    numerical_scales = list(y = y_scale, D = d_scale, A = a_scale),
    diagnostic = list(B = B, Z = Z, y = y, par = par, H = H,
                      gradient = joint_gr(par)))
}
