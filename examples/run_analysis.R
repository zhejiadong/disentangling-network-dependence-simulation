# Run from the folder containing README.md. All people and ties are artificial.
if (!requireNamespace("igraph", quietly = TRUE)) {
  install.packages("igraph", repos = "https://cloud.r-project.org")
}
source("R/fit.R")
set.seed(321)

# 1. Make a familial network. In each household, link the two partners,
# both parents to each child, and siblings to one another. Some parents in
# different households are siblings; single participants have no observed tie.
size <- sample(2:5, 32, replace = TRUE)
household <- rep(seq_along(size), size)
n <- length(household) + 10L
id <- sprintf("P%03d", seq_len(n))
A <- matrix(0, n, n, dimnames = list(id, id))
families <- split(seq_along(household), household)
for (members in families) A[members, members] <- 1
diag(A) <- 0
for (h in seq(1, 23, by = 2)) {
  i <- families[[h]][1]; j <- families[[h + 1]][1]
  A[i, j] <- A[j, i] <- 1
}
g <- igraph::graph_from_adjacency_matrix(A, mode = "undirected", diag = FALSE)
plot(g, vertex.label = NA, vertex.size = 5,
     vertex.color = ifelse(rowSums(A) == 0, "orange", "steelblue"),
     main = "Synthetic familial network (isolates in orange)")

# 2. Generate measurements in the same node order as A. Each draw combines
# an individual's innovation with neighbors' innovations. Separate draws
# give each covariate its own network dependence, not a shared noise vector.
network_draw <- function() {
  z <- rnorm(n)
  as.numeric(z + 0.22 * A %*% z) / sqrt(1 + 0.22^2 * rowSums(A))
}
dat <- data.frame(id = id, age = 50 + 9 * network_draw(),
                  female = as.integer(network_draw() > 0))
dat$bmi <- 26 + 0.06 * (dat$age - 50) + 3 * network_draw()
dat$sbp <- 120 + 0.4 * (dat$age - 50) + 0.8 * (dat$bmi - 26) + 9 * network_draw()
# Height-indexed LVM is the outcome. The illustrative adjusted BMI slope is 2.
# Independent errors filtered through I + 0.22 A have degree-two covariance.
z <- rnorm(n)
dat$lvm_height <- 85 + 2 * (dat$bmi - 26) + 0.3 * (dat$age - 50) -
  7 * dat$female + 0.2 * (dat$sbp - 120) + 9 * as.numeric(z + 0.22 * A %*% z)

# 3. With your own data, start here: align the rows of dat with both axes of A.
# The joint likelihood estimates the adjusted mean and network covariance together.
stopifnot(identical(dat$id, rownames(A)), identical(dat$id, colnames(A)))
D <- model.matrix(~ bmi + age + female + sbp, data = dat)
result <- fit(list(A = A, D = D, Y = dat$lvm_height,
                             beta_column = match("bmi", colnames(D))))

# Compare with an outcome-lag NAM using the same participants, design and network.
if (!requireNamespace("sna", quietly = TRUE)) {
  install.packages("sna", repos = "https://cloud.r-project.org")
}
nam <- sna::lnam(y = dat$lvm_height, x = D, W1 = A)
b <- unname(nam$beta["bmi"])
se <- unname(nam$beta.se["bmi"])
margin <- qt(0.975, df = nam$df.residual) * se
comparison <- rbind(
  data.frame(method = "Pre-whitening (d=2)", term = "BMI",
             result$results[c("estimate", "std_error", "ci_lower_95", "ci_upper_95")]),
  data.frame(method = "NAM", term = "BMI", estimate = b, std_error = se,
             ci_lower_95 = b - margin, ci_upper_95 = b + margin)
)
print(comparison, row.names = FALSE)
