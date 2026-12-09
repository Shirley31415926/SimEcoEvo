
# ============================================================
# Part 1: HPC simulations for extinction probability
# Each array job runs 40 simulations for each initial size
# ============================================================

rm(list = ls())

# ------------------------------------------------------------
# 1. Read the PBS array job index
# ------------------------------------------------------------

job_id <- as.integer(Sys.getenv("PBS_ARRAY_INDEX"))

if (is.na(job_id) || job_id < 1 || job_id > 20) {
  stop("PBS_ARRAY_INDEX must be an integer between 1 and 20.")
}

# ------------------------------------------------------------
# 2. Simulation settings
# ------------------------------------------------------------

time_steps <- 120

# Official coursework setting: 40 simulations per size.
# Can be reduced for testing using an environment variable.
n_simulations_per_size <- as.integer(
  Sys.getenv("N_SIMULATIONS_PER_SIZE", "40")
)

if (is.na(n_simulations_per_size) ||
    n_simulations_per_size < 1) {
  stop("N_SIMULATIONS_PER_SIZE must be a positive integer.")
}

initial_sizes <- c(3, 10, 30, 100)

# Each individual simulation receives a unique seed.
# This makes the random streams reproducible and distinct.
output_dir <- "results/part1/hpc"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 3. Load model functions and parameters
# ------------------------------------------------------------

source("code/Demographic.R")
source("code/parameters.R")

cat("Starting HPC job:", job_id, "\n")
cat("Simulations per initial size:", n_simulations_per_size, "\n")
cat("Time steps:", time_steps, "\n")

# ------------------------------------------------------------
# 4. Prepare the results table
# ------------------------------------------------------------

results <- expand.grid(
  initial_population = initial_sizes,
  simulation = seq_len(n_simulations_per_size)
)

results$job_id <- job_id
results$seed <- NA_integer_
results$final_population <- NA_real_
results$extinct <- NA

# ------------------------------------------------------------
# 5. Run stochastic simulations
# ------------------------------------------------------------

for (i in seq_len(nrow(results))) {

  population_size <- results$initial_population[i]

  # A unique seed for every replicate across all 20 jobs
  simulation_seed <- 100000L * job_id + i
  set.seed(simulation_seed)

  initial_state <- c(0, 0, 0, population_size)

  population_trajectory <- stochastic_simulation(
    initial_state,
    growth_matrix,
    reproduction_matrix,
    clutch_distribution,
    time_steps
  )

  final_population <- tail(population_trajectory, 1)

  results$seed[i] <- simulation_seed
  results$final_population[i] <- final_population
  results$extinct[i] <- (final_population == 0)

  if (i %% 20 == 0) {
    cat("Job", job_id, "- completed", i,
        "of", nrow(results), "simulations\n")
  }
}

# ------------------------------------------------------------
# 6. Validate results
# ------------------------------------------------------------

stopifnot(nrow(results) == 4 * n_simulations_per_size)

stopifnot(
  all(!is.na(results$extinct)),
  all(!is.na(results$final_population)),
  all(results$final_population >= 0),
  all(results$extinct %in% c(TRUE, FALSE)),
  length(unique(results$seed)) == nrow(results)
)

# Every initial population size should have the expected
# number of simulations.
stopifnot(
  all(
    table(results$initial_population) ==
      n_simulations_per_size
  )
)

# ------------------------------------------------------------
# 7. Save this job's results
# ------------------------------------------------------------

output_file <- file.path(
  output_dir,
  sprintf("part1_hpc_job_%02d.RData", job_id)
)

save(
  results,
  job_id,
  time_steps,
  n_simulations_per_size,
  initial_sizes,
  file = output_file
)

cat("\nHPC job", job_id, "completed successfully.\n")
cat("Results saved to:", output_file, "\n")

print(
  aggregate(
    extinct ~ initial_population,
    data = results,
    FUN = mean
  )
)
