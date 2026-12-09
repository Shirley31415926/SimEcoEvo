# ============================================================
# Part3.R
# SD model based on de Jager & Pos (2026)
#
# Workflow per replicate:
# 1. Initialise pristine 20 x 20 landscape (1,000 species per cell).
# 2. Run pristine dynamics for 1,000 iterations (pilot setting).
# 3. Save that same pristine endpoint and clone it for every treatment.
# 4. Apply sequential random (mu=1) or clustered (mu=5) habitat loss.
# 5. Record immediate landscape richness.
# 6. Run each habitat-loss condition for 1,000 iterations.
# 7. Record end-of-run richness and trajectories.
#
# NOTE: 1,000 iterations is a pilot, not proof of equilibrium.
# ============================================================

rm(list = ls())
source("code/Community.R")
source("code/Habitat.R")

# ----------------------------
# Parameters
# ----------------------------
nrow <- 20
ncol <- 20
n_species <- 1000
individuals_per_cell <- 1000  # fixed by the paper's initial condition
lambda_sd <- 0.8
window_radius <- 5              # 11 x 11 dispersal window
n_pristine_iterations <- 1000   # paper used 10,000; start with 1,000 pilot
n_post_loss_iterations <- 1000  # paper used 10,000
record_every <- 10
loss_levels <- seq(0, 0.95, by = 0.05)  # 20 levels, 5% increments
n_replicates <- 10

# Set to a replicate number for an HPC array task; otherwise run all replicates.
pbs_id <- Sys.getenv("PBS_ARRAY_INDEX", unset = Sys.getenv("PBS_ARRAYID", unset = ""))
if (nzchar(pbs_id)) {
  replicate_ids <- as.integer(pbs_id)
  if (is.na(replicate_ids) || replicate_ids < 1 || replicate_ids > n_replicates) {
    stop("PBS array index must be between 1 and n_replicates.")
  }
} else {
  replicate_ids <- seq_len(n_replicates)
}

out_dir <- "results/part3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

for (rep_id in replicate_ids) {
  message("Starting replicate ", rep_id)
  set.seed(20261208 + rep_id)

  # Every cell contains exactly one individual of every species.
  pristine_start <- initialise_pristine_community(nrow, ncol, n_species)
  pristine_habitat <- matrix(1L, nrow, ncol)

  # Establish the pristine reference community.
  pristine_fit <- simulate_community(
    community = pristine_start,
    habitat = pristine_habitat,
    n_generations = n_pristine_iterations,
    lambda = lambda_sd,
    window_radius = window_radius,
    record_every = record_every
  )
  stable_pristine <- pristine_fit$final_community
  saveRDS(stable_pristine,
          file.path(out_dir, sprintf("pristine_endpoint_rep_%02d.rds", rep_id)))

  # Generate one loss order per spatial configuration. Prefixes of each
  # order create nested landscapes at increasing habitat-loss levels.
  loss_orders <- list(
    Random = generate_loss_order(nrow, ncol, mu = 1),
    Clustered = generate_loss_order(nrow, ncol, mu = 5)
  )

  results <- list()
  trajectories <- list()
  counter <- 1L

  for (configuration in names(loss_orders)) {
    for (loss in loss_levels) {
      habitat <- habitat_from_loss_order(
        loss_order = loss_orders[[configuration]],
        loss_proportion = loss,
        nrow = nrow,
        ncol = ncol
      )
      active_cells <- which(as.vector(habitat) == 1)

      # Apply habitat loss to a fresh copy of the SAME pristine endpoint.
      community_after_loss <- apply_habitat_loss(stable_pristine, habitat)
      immediate_richness <- calculate_richness(community_after_loss, active_cells)

      post_loss_fit <- simulate_community(
        community = community_after_loss,
        habitat = habitat,
        n_generations = n_post_loss_iterations,
        lambda = lambda_sd,
        window_radius = window_radius,
        record_every = record_every
      )

      results[[counter]] <- data.frame(
        replicate = rep_id,
        configuration = configuration,
        habitat_loss = loss,
        habitat_loss_percent = 100 * loss,
        remaining_cells = length(active_cells),
        immediate_species_richness = immediate_richness,
        richness_after_1000_iterations = post_loss_fit$final_richness,
        post_loss_iterations = n_post_loss_iterations
      )
      trajectories[[paste(configuration, loss, sep = "_")]] <- post_loss_fit$trajectory
      counter <- counter + 1L

      message(configuration, " | loss = ", loss,
              " | immediate S = ", immediate_richness,
              " | final S = ", post_loss_fit$final_richness)
    }
  }

  replicate_results <- do.call(rbind, results)
  saveRDS(
    list(
      replicate = rep_id,
      parameters = list(
        nrow = nrow, ncol = ncol, n_species = n_species,
        individuals_per_cell = individuals_per_cell,
        lambda_sd = lambda_sd, window_radius = window_radius,
        pristine_iterations = n_pristine_iterations,
        post_loss_iterations = n_post_loss_iterations,
        loss_levels = loss_levels
      ),
      pristine_trajectory = pristine_fit$trajectory,
      results = replicate_results,
      trajectories = trajectories,
      loss_orders = loss_orders
    ),
    file.path(out_dir, sprintf("part3_sd_rep_%02d.rds", rep_id))
  )
  write.csv(replicate_results,
            file.path(out_dir, sprintf("part3_sd_rep_%02d.csv", rep_id)),
            row.names = FALSE)
}

message("Completed requested replicate(s). Results saved in: ", out_dir)
