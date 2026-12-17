# Figures 1 and 2: direct transmission on a network with 10 nodes and 15 ties.
for (pkg in c("igraph", "plot.matrix", "RColorBrewer")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}
library(plot.matrix)

set.seed(124)
g <- igraph::sample_gnm(10, 15, directed = FALSE, loops = FALSE)
Adj <- as.matrix(igraph::as_adjacency_matrix(g, sparse = FALSE))
Geodesic <- igraph::distances(g)

# Use the 1,000 original replicates for the paper. Set to FALSE for new draws.
use_original <- TRUE
original <- readRDS("replicates.rds")
stopifnot(all(Adj == original$A))
if (use_original) {
  Y.T1 <- original$Y.T1
  Y.T2 <- original$Y.T2
  Y.Tin <- original$Y.Tin
} else {
  sim.process <- function(A, k, alpha, epsilon, max.time) {
    y <- rnorm(nrow(A))
    for (t in seq_len(max.time)) {
      y <- as.numeric(k * A %*% y) + alpha * y + rnorm(nrow(A), sd = epsilon)
    }
    y
  }
  Y.T1 <- Y.T2 <- matrix(0, 1000, 10)
  for (i in 1:1000) {
    Y.T1[i, ] <- sim.process(Adj, 0.9, 0.1, 0.5, 1)
    Y.T2[i, ] <- sim.process(Adj, 0.9, 0.1, 0.5, 2)
  }
  Y.Tin <- t(replicate(1000, sim.process(Adj, 0.234, 0.09, 0.1, 10000)))
}

V.T1 <- cov(Y.T1)
V.T2 <- cov(Y.T2)
V.Tin <- cov(Y.Tin)
# At t = 1, kappa = 0.9, alpha = 0.1 and the error variance is 0.5^2.
Vy1 <- 0.9^2 * Adj %*% Adj + 2 * 0.9 * 0.1 * Adj + (0.1^2 + 0.5^2) * diag(10)

palette_YlOrRd <- colorRampPalette(RColorBrewer::brewer.pal(9, "YlOrRd"))
# Use the same breaks for the theoretical and sample matrices at t = 1.
breaks1 <- quantile(V.T1, seq(0, 1, 0.2))
breaks2 <- quantile(V.T2, seq(0, 1, 0.2))
breaks_inf <- quantile(V.Tin, seq(0, 1, 0.2))
breaks_inf[1] <- -0.1

plot_matrix <- function(x, breaks, heading, colors = palette_YlOrRd(5)) {
  plot(x, breaks = breaks, col = colors, xlab = "", ylab = "",
       axis.col = NULL, axis.row = NULL, main = "",
       fmt.key = if (is.numeric(x)) "%.1f" else NULL,
       key = list(tick = FALSE, cex.axis = 1), spacing.key = c(1, 0.5, -0.5))
  title(main = heading)
}

panels <- list(
  network = function() {
    plot(g, layout = original$layout, vertex.size = 12, vertex.label.cex = 0.8,
         vertex.label.color = "black", edge.width = 1.5)
    title(main = "Network")
  },
  Adj = function() plot_matrix(matrix(as.character(Adj), 10), c("0", "1"),
                               "Adjacency matrix", palette_YlOrRd(2)),
  Geodesic = function() plot_matrix(matrix(as.character(Geodesic), 10),
                                    c("0", "1", "2", "3", "4", "Inf"),
                                    "Geodesic distance", rev(palette_YlOrRd(6))),
  Sample_t1 = function() plot_matrix(V.T1, breaks1, expression(bold(widehat(V)(t == 1)))),
  Sample_t2 = function() plot_matrix(V.T2, breaks2, expression(bold(widehat(V)(t == 2)))),
  Sample_tinfty = function() plot_matrix(V.Tin, breaks_inf, expression(bold(widehat(V)(t == infinity)))),
  True_t1 = function() plot_matrix(Vy1, breaks1,
    expression(bold(V) == bold(sigma)[0]^2 * bold(I) + bold(theta)[1] * bold(A) + bold(theta)[2] * bold(A)^2))
)

dir.create("figures", showWarnings = FALSE)
save_figure <- function(name, plots, rows, columns) {
  pdf(file.path("figures", paste0(name, ".pdf")), width = 6 * columns, height = 6 * rows)
  on.exit(dev.off())
  par(mfrow = c(rows, columns), mar = c(5.1, 4.1, 4.1, 4.1), cex = 1)
  for (draw in plots) draw()
}
for (name in names(panels)) save_figure(name, panels[name], 1, 1)
save_figure("figure1", panels[1:6], 2, 3)
save_figure("figure2", panels[c("True_t1", "Sample_t1")], 1, 2)

dir.create("results", showWarnings = FALSE)
saveRDS(list(A = Adj, True_t1 = Vy1, Sample_t1 = V.T1, Sample_t2 = V.T2,
             Sample_tinfty = V.Tin), "results/illustration_matrices.rds")
