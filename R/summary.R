if (!requireNamespace("energy", quietly = TRUE)) {
  install.packages("energy", repos = "https://cloud.r-project.org")
}

# Test the linear coefficient and distance correlation for one pair of variables.
association_p_values <- function(x, y) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)))
  c(summary(lm(y ~ x))$coefficients[2, 4], energy::dcorT.test(x, y)$p.value)
}

summarize_rejection_rates <- function(simulations, mle_adjustments, lnam_adjustments) {
  n <- lengths(simulations)
  stopifnot(all(n > 0), identical(n, lengths(mle_adjustments)),
            identical(n, lengths(lnam_adjustments)))

  # The seven columns follow Table 1. LNAM denotes the NAM in the saved output.
  rates <- matrix(NA_real_, nrow = length(simulations), ncol = 7)
  colnames(rates) <- c(
    "Linear model, raw", "Distance correlation, raw", "LNAM coefficient test",
    "Linear model, pre-whitened", "Distance correlation, pre-whitened",
    "Linear model, LNAM pre-whitened", "Distance correlation, LNAM pre-whitened"
  )

  for (i in seq_along(simulations)) {
    p_values <- vapply(seq_len(n[i]), function(j) {
      data <- simulations[[i]][[j]]
      mle <- mle_adjustments[[i]][[j]]
      nam <- lnam_adjustments[[i]][[j]]
      c(association_p_values(data$covariate[[2]], data$outcome[[2]]),
        nam$lnam_p,
        association_p_values(mle$covariate_pre, mle$outcome_pre),
        association_p_values(nam$covariate_pre, nam$outcome_pre))
    }, numeric(7))
    if (any(!is.finite(p_values))) stop("Missing or nonfinite p-values.")
    rates[i, ] <- rowMeans(p_values < 0.05)
  }
  data.frame(Scenario = names(simulations), rates, check.names = FALSE)
}
