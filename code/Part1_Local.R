# ============================================================
# Part 1: Stochastic demographic population model
# Local simulations
# ============================================================

rm(list = ls())

# Reproducibility
set.seed(123)

# Load model functions and parameters
source("code/Demographic.R")
source("code/parameters.R")


# ============================================================
# 1. Simulation settings
# ============================================================

time_steps_a <- 24
time_steps_b <- 120

# Number of simulations for local testing
n_local <- 5

# Initial population structures:
# All individuals are adults
initial_100 <- c(0, 0, 0, 100)
initial_10  <- c(0, 0, 0, 10)

# Initial population sizes for extinction analysis
initial_sizes <- c(3, 10, 30, 100)

# Output directory
dir.create(
  "results/part1",
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. Deterministic simulations
# ============================================================

det_100 <- deterministic_simulation(
  initial_100,
  projection_matrix,
  time_steps_a
)

det_10 <- deterministic_simulation(
  initial_10,
  projection_matrix,
  time_steps_a
)


# ============================================================
# 3. Stochastic simulations for Panel a
# ============================================================

stoch_100 <- replicate(n_local, {
  stochastic_simulation(
    initial_100,
    growth_matrix,
    reproduction_matrix,
    clutch_distribution,
    time_steps_a
  )
})

stoch_10 <- replicate(n_local, {
  stochastic_simulation(
    initial_10,
    growth_matrix,
    reproduction_matrix,
    clutch_distribution,
    time_steps_a
  )
})


# ============================================================
# 4. Local preliminary extinction simulations for Panel b
# ============================================================

extinction_probability <- numeric(length(initial_sizes))

for (i in seq_along(initial_sizes)) {

  extinct <- replicate(n_local, {

    initial_state <- c(0, 0, 0, initial_sizes[i])

    result <- stochastic_simulation(
      initial_state,
      growth_matrix,
      reproduction_matrix,
      clutch_distribution,
      time_steps_b
    )

    # Extinction is defined as zero population
    # at the end of 120 time steps
    tail(result, 1) == 0
  })

  extinction_probability[i] <- mean(extinct)
}


# ============================================================
# 5. Validate simulation outputs
# ============================================================

# Check deterministic simulations
stopifnot(
  length(det_100) == time_steps_a + 1,
  length(det_10) == time_steps_a + 1
)

# Check stochastic simulations
stopifnot(
  nrow(stoch_100) == time_steps_a + 1,
  nrow(stoch_10) == time_steps_a + 1,
  ncol(stoch_100) == n_local,
  ncol(stoch_10) == n_local
)

# Check numerical validity
stopifnot(
  all(is.finite(det_100)),
  all(is.finite(det_10)),
  all(is.finite(stoch_100)),
  all(is.finite(stoch_10))
)

# Population size cannot be negative
stopifnot(
  all(det_100 >= 0),
  all(det_10 >= 0),
  all(stoch_100 >= 0),
  all(stoch_10 >= 0)
)

# Extinction probabilities must be between 0 and 1
stopifnot(
  all(extinction_probability >= 0),
  all(extinction_probability <= 1)
)

cat("All Part 1 local simulation checks passed.\n")


# ============================================================
# 6. Prepare plotting data
# ============================================================

time <- 0:time_steps_a

# Select five example stochastic trajectories
example_100 <- stoch_100[, 1:5, drop = FALSE]
example_10  <- stoch_10[, 1:5, drop = FALSE]

# Replace zero values with NA for log-scale plotting
# Original simulation results remain unchanged
example_100_plot <- example_100
example_10_plot  <- example_10

example_100_plot[example_100_plot <= 0] <- NA
example_10_plot[example_10_plot <= 0] <- NA

max_pop <- max(
  det_100,
  det_10,
  example_100,
  example_10,
  na.rm = TRUE
)


# ============================================================
# 7. Generate two-panel figure
# ============================================================

pdf(
  "results/part1/part1_local.pdf",
  width = 8,
  height = 10
)

par(
  mfrow = c(2, 1),
  oma = c(0.5, 0.5, 0.5, 0.5),
  cex = 0.9
)

# ---------------- Panel a ----------------

par(
  mar = c(3.8, 4.5, 2.8, 1)
)

plot(
  time,
  det_100,
  type = "l",
  col = "red3",
  lwd = 2,
  log = "y",
  ylim = c(1, max_pop * 1.15),
  xlab = "Time step",
  ylab = "Total population size",
  cex.main = 1.1,
  cex.lab = 1,
  cex.axis = 0.9
)

title("a) Population dynamics", adj = 0)

lines(
  time,
  det_10,
  col = "blue3",
  lwd = 2
)

matlines(
  time,
  example_100_plot,
  col = "red3",
  lty = 2,
  lwd = 1
)

matlines(
  time,
  example_10_plot,
  col = "blue3",
  lty = 2,
  lwd = 1
)

legend(
  "bottomright",
  legend = c(
    "100 adults: deterministic",
    "100 adults: stochastic",
    "10 adults: deterministic",
    "10 adults: stochastic"
  ),
  col = c("red3", "red3", "blue3", "blue3"),
  lty = c(1, 2, 1, 2),
  lwd = c(2, 1, 2, 1),
  bty = "n",
  cex = 0.8
)


# ---------------- Panel b ----------------

par(
  mar = c(4.2, 4.5, 2.8, 1)
)

plot(
  initial_sizes,
  extinction_probability,
  type = "b",
  pch = 19,
  cex = 1.1,
  lwd = 1.8,
  col = "darkgreen",
  ylim = c(0, 1),
  log = "x",
  xaxt = "n",
  xlab = "Initial adult population size",
  ylab = "Probability of extinction",
  cex.main = 1.1,
  cex.lab = 1,
  cex.axis = 0.9
)
title("b) Extinction probability", adj = 0)

axis(
  1,
  at = initial_sizes,
  labels = initial_sizes
)

mtext(
  paste0("Local pilot: ", n_local, " simulations per population size"),
  side = 3,
  line = 0.3,
  adj = 1,
  cex = 0.7
)

dev.off()


# ============================================================
# 8. Save simulation results
# ============================================================

local_settings <- list(
  time_steps_a = time_steps_a,
  time_steps_b = time_steps_b,
  n_local = n_local,
  initial_sizes = initial_sizes,
  seed = 123
)

save(
  det_100,
  det_10,
  stoch_100,
  stoch_10,
  initial_sizes,
  extinction_probability,
  local_settings,
  file = "results/part1/part1_local.RData"
)


# ============================================================
# 9. Report results
# ============================================================

cat("\nPart 1 local simulations completed.\n")

cat("\nLocal extinction probability estimates:\n")

print(
  data.frame(
    initial_population = initial_sizes,
    extinction_probability = extinction_probability
  )
)

cat("\nFiles saved:\n")
cat("results/part1/part1_local.pdf\n")
cat("results/part1/part1_local.RData\n")