# Step 1: Generate X and Y for the six settings in Table 1.
source("../R/simulation.R")

n_sim <- 500
popn <- 500
edges <- 500
seed <- 321
epsilon <- 0.1

# Direct transmission at t = 1
k <- c(0.9, 0.8, 0.7)
alpha <- c(0.1, 0.2, 0.3)

# Equilibrium transmission
rho <- c(0.29, 0.27, 0.25)

# Use the same network for all settings and replications.
network <- make_erdos_renyi_network(popn, edges, seed)
simulations <- simulate_scenarios(
  network$adjacency, n_sim, rho = rho, k = k, alpha = alpha, epsilon = epsilon, seed = seed
)

# Save the random number state for the starting values in Step 2.
simulation_data <- list(network = network, simulations = simulations,
                        rng_after_generation = .Random.seed)
dir.create("data", showWarnings = FALSE)
saveRDS(simulation_data, "data/simulations.rds")
