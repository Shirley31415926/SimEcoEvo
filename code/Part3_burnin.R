
# ============================================================
# Part 3: Pristine Community Burn-in
#
# Objective:
# Establish a quasi-stable baseline community before applying
# habitat loss.
#
# Model:
# - 20 x 20 spatial landscape
# - 1,000 individuals per subcommunity
# - Neutral birth-death replacement
# - Distance-dependent spatial dispersal
# - No speciation
# - No regional immigration
# - Torus boundary
#
# Species richness is recorded every 10 generations.
# ============================================================


# ============================================================
# 1. PARAMETERS
# ============================================================

rm(list = ls())

# Landscape
nrow <- 20
ncol <- 20

# Community
n_species <- 1000

# Dispersal
lambda_sd <- 0.8
window_radius <- 5

# Burn-in
record_every <- 10

# Maximum number of pristine generations.
# Start with 13000 for a local pilot.
# Increase after inspecting the trajectory.
max_pristine_iterations <- 13000

# Stability assessment
stability_window <- 500
stability_check_every <- 50

stability_tolerance <- 0.01
slope_tolerance <- 0.02

required_stable_windows <- 3

# Reproducibility
random_seed <- 20261210
set.seed(random_seed)


# ============================================================
# 2. OUTPUT DIRECTORIES
# ============================================================

output_dir <- "results/part3"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

output_pdf <- file.path(
  output_dir,
  "pristine_burnin.pdf"
)

output_png <- file.path(
  output_dir,
  "pristine_burnin.png"
)

output_csv <- file.path(
  output_dir,
  "pristine_richness_trajectory.csv"
)

output_baseline <- file.path(
  output_dir,
  "pristine_baseline.rds"
)

output_diagnostic <- file.path(
  output_dir,
  "pristine_burnin_diagnostic.rds"
)


# ============================================================
# 3. LOAD MODEL FUNCTIONS
# ============================================================

source("code/Community_fixed.R")

stopifnot(
  exists("initialise_pristine_community"),
  exists("calculate_richness"),
  exists("update_sd_torus_cpp")
)


# ============================================================
# 4. CHECK PARAMETERS
# ============================================================

stopifnot(
  nrow >= 1,
  ncol >= 1,
  n_species >= 2,
  lambda_sd >= 0,
  window_radius >= 1,
  record_every >= 1,
  max_pristine_iterations >= record_every,
  stability_window >= 2 * record_every,
  stability_check_every >= record_every,
  stability_tolerance > 0,
  slope_tolerance >= 0,
  required_stable_windows >= 1
)

n_cells <- nrow * ncol

pristine_habitat <- matrix(
  1L,
  nrow = nrow,
  ncol = ncol
)

active_cells <- which(
  as.vector(pristine_habitat) == 1
)


# ============================================================
# 5. INITIALISE PRISTINE COMMUNITY
# ============================================================

cat("\n========================================\n")
cat("INITIALISING PRISTINE COMMUNITY\n")
cat("========================================\n")

community <- initialise_pristine_community(
  nrow = nrow,
  ncol = ncol,
  n_species = n_species
)

stopifnot(
  nrow(community) == n_cells,
  ncol(community) == n_species
)

initial_richness <- calculate_richness(
  community,
  active_cells
)

cat("Landscape:", nrow, "x", ncol, "\n")
cat("Subcommunities:", n_cells, "\n")
cat("Individuals per subcommunity:", n_species, "\n")
cat("Initial landscape richness:", initial_richness, "\n")


# ============================================================
# 6. STABILITY ASSESSMENT FUNCTION
# ============================================================

assess_stability <- function(
  trajectory,
    current_generation,
    window,
    richness_tolerance,
    slope_limit
) {

  # Select observations within the latest assessment window
  recent <- trajectory[
    trajectory$generation >= current_generation - window &
    trajectory$generation <= current_generation,
  ]

  # Require sufficient observations
  if (nrow(recent) < 10) {
    return(list(
      stable = FALSE,
      mean_difference = NA_real_,
      slope = NA_real_
    ))
  }

  midpoint <- current_generation - window / 2

  first_half <- recent[
    recent$generation <= midpoint,
    "richness"
  ]

  second_half <- recent[
    recent$generation > midpoint,
    "richness"
  ]

  if (
    length(first_half) < 2 ||
    length(second_half) < 2
  ) {
    return(list(
      stable = FALSE,
      mean_difference = NA_real_,
      slope = NA_real_
    ))
  }

  mean_first <- mean(first_half)
  mean_second <- mean(second_half)

  overall_mean <- mean(recent$richness)

  if (overall_mean <= 0) {
    return(list(
      stable = FALSE,
      mean_difference = Inf,
      slope = NA_real_
    ))
  }

  # Relative difference between the two half-window means
  mean_difference <- abs(
    mean_second - mean_first
  ) / overall_mean

  # Linear trend across the full assessment window
  trend_model <- lm(
    richness ~ generation,
    data = recent
  )

  slope <- unname(
    coef(trend_model)[["generation"]]
  )

  stable <- (
    mean_difference <= richness_tolerance &&
    abs(slope) <= slope_limit
  )

  return(list(
    stable = stable,
    mean_difference = mean_difference,
    slope = slope
  ))
}


# ============================================================
# 7. RUN PRISTINE NEUTRAL COMMUNITY DYNAMICS
# ============================================================

cat("\n========================================\n")
cat("STARTING PRISTINE BURN-IN\n")
cat("========================================\n")

# Record generation zero
trajectory <- data.frame(
  generation = 0L,
  richness = initial_richness
)

stable_windows_count <- 0L

baseline_found <- FALSE
baseline_generation <- NA_integer_

stability_history <- data.frame(
  generation = integer(),
  mean_difference = numeric(),
  slope = numeric(),
  stable = logical()
)

# Run one complete generation at a time.
# Each generation uses the original C++ dispersal engine.

for (generation in seq_len(max_pristine_iterations)) {

  community <- update_sd_torus_cpp(
    community = community,
    active_cells = active_cells,
    nrow = nrow,
    ncol = ncol,
    lambda = lambda_sd,
    window_radius = window_radius
  )

  # Record richness every 10 generations
  if (generation %% record_every == 0L) {

    current_richness <- calculate_richness(
      community,
      active_cells
    )

    trajectory <- rbind(
      trajectory,
      data.frame(
        generation = generation,
        richness = current_richness
      )
    )

    cat(
      "Generation:", generation,
      "| Species richness:", current_richness,
      "\n"
    )
  }

  # Assess stability every 50 generations
  if (
    generation >= stability_window &&
    generation %% stability_check_every == 0L
  ) {

    result <- assess_stability(
      trajectory = trajectory,
      current_generation = generation,
      window = stability_window,
      richness_tolerance = stability_tolerance,
      slope_limit = slope_tolerance
    )

    stability_history <- rbind(
      stability_history,
      data.frame(
        generation = generation,
        mean_difference = result$mean_difference,
        slope = result$slope,
        stable = result$stable
      )
    )

    if (result$stable) {

      stable_windows_count <-
        stable_windows_count + 1L

    } else {

      stable_windows_count <- 0L

    }

    cat(
      "Stability check:", generation,
      "| Relative mean difference:",
      round(result$mean_difference, 5),
      "| Slope:",
      round(result$slope, 5),
      "| Consecutive stable checks:",
      stable_windows_count,
      "\n"
    )

    # Stop only after consecutive successful assessments
    if (
      stable_windows_count >= required_stable_windows
    ) {

      baseline_found <- TRUE
      baseline_generation <- generation

      cat("\n========================================\n")
      cat("QUASI-STABLE BASELINE IDENTIFIED\n")
      cat("========================================\n")

      break
    }
  }
}


# ============================================================
# 8. FINAL RICHNESS RECORD
# ============================================================

# If the final generation was not a multiple of 10,
# record its richness as an additional final observation.

if (
  tail(trajectory$generation, 1) != generation
) {

  final_richness <- calculate_richness(
    community,
    active_cells
  )

  trajectory <- rbind(
    trajectory,
    data.frame(
      generation = generation,
      richness = final_richness
    )
  )
}


# ============================================================
# 9. SAVE TRAJECTORY AND DIAGNOSTICS
# ============================================================

write.csv(
  trajectory,
  output_csv,
  row.names = FALSE
)

saveRDS(
  list(
    trajectory = trajectory,
    stability_history = stability_history,
    baseline_found = baseline_found,
    baseline_generation = baseline_generation,
    parameters = list(
      nrow = nrow,
      ncol = ncol,
      n_species = n_species,
      lambda = lambda_sd,
      window_radius = window_radius,
      record_every = record_every,
      stability_window = stability_window,
      stability_tolerance = stability_tolerance,
      slope_tolerance = slope_tolerance,
      required_stable_windows = required_stable_windows,
      max_pristine_iterations = max_pristine_iterations
    )
  ),
  output_diagnostic
)


# ============================================================
# 10. PLOT SPECIES RICHNESS THROUGH TIME
# ============================================================

plot_burnin <- function() {

  y_limits <- range(
    trajectory$richness,
    na.rm = TRUE
  )

  y_padding <- max(
    1,
    diff(y_limits) * 0.08
  )

  y_limits <- c(
    max(0, y_limits[1] - y_padding),
    y_limits[2] + y_padding
  )

  plot(
    trajectory$generation,
    trajectory$richness,
    type = "l",
    lwd = 2,
    col = "steelblue4",
    xlim = c(0, max(trajectory$generation)),
    ylim = y_limits,
    xlab = "Generation",
    ylab = "Landscape species richness",
    main = "(a) Species richness through time",
    cex.lab = 1.5,
    cex.axis = 1.15,
    cex.main = 1.4,
    font.lab = 2
  )

  points(
    trajectory$generation,
    trajectory$richness,
    pch = 16,
    cex = 0.45,
    col = "steelblue4"
  )

  if (baseline_found) {

    abline(
      v = baseline_generation,
      col = "firebrick",
      lwd = 2,
      lty = 2
    )

    legend(
      "topright",
      legend = c(
        "Pristine richness",
        "Selected baseline"
      ),
      col = c("steelblue4", "firebrick"),
      lty = c(1, 2),
      lwd = c(2, 2),
      pch = c(16, NA),
      bty = "n",
      cex = 1
    )

  } else {

    legend(
      "topright",
      legend = "Pristine richness",
      col = "steelblue4",
      lty = 1,
      lwd = 2,
      pch = 16,
      bty = "n",
      cex = 1
    )
  }

  if (baseline_found) {

    mtext(
      paste(
        "Quasi-stable baseline:",
        baseline_generation,
        "generations"
      ),
      side = 3,
      line = 0.2,
      cex = 0.9,
      col = "firebrick"
    )

  } else {

    mtext(
      "Stability criterion not reached",
      side = 3,
      line = 0.2,
      cex = 0.9,
      col = "firebrick"
    )
  }
}


# PDF
pdf(
  output_pdf,
  width = 11.7,
  height = 8.3,
  pointsize = 12
)

par(
  mar = c(5, 5, 4, 2),
  family = "sans"
)

plot_burnin()

dev.off()


# High-resolution PNG
png(
  output_png,
  width = 3508,
  height = 2480,
  res = 300
)

par(
  mar = c(5, 5, 4, 2),
  family = "sans"
)

plot_burnin()

dev.off()


# ============================================================
# 11. SAVE BASELINE ONLY IF STABILITY CRITERION IS MET
# ============================================================

if (baseline_found) {

  baseline <- list(
    community = community,
    active_cells = active_cells,
    baseline_generation = baseline_generation,
    baseline_richness = calculate_richness(
      community,
      active_cells
    ),
    trajectory = trajectory,
    parameters = list(
      nrow = nrow,
      ncol = ncol,
      n_species = n_species,
      lambda = lambda_sd,
      window_radius = window_radius,
      random_seed = random_seed
    )
  )

  saveRDS(
    baseline,
    output_baseline
  )

  cat("\nBaseline saved successfully:\n")
  cat(output_baseline, "\n")

} else {

  cat("\nWARNING: Stability criterion was NOT reached.\n")
  cat("No pristine baseline was saved.\n")
  cat("Increase max_pristine_iterations and inspect the trajectory.\n")
}


# ============================================================
# 12. FINAL SUMMARY
# ============================================================

cat("\n========================================\n")
cat("PRISTINE BURN-IN SUMMARY\n")
cat("========================================\n")

cat("Initial richness:", initial_richness, "\n")

cat(
  "Final simulated generation:",
  generation,
  "\n"
)

cat(
  "Final observed richness:",
  tail(trajectory$richness, 1),
  "\n"
)

cat(
  "Stability criterion reached:",
  baseline_found,
  "\n"
)

if (baseline_found) {

  cat(
    "Baseline generation:",
    baseline_generation,
    "\n"
  )

  cat(
    "Baseline richness:",
    calculate_richness(community, active_cells),
    "\n"
  )
}

cat("\nFiles saved:\n")
cat(output_pdf, "\n")
cat(output_png, "\n")
cat(output_csv, "\n")
cat(output_diagnostic, "\n")

if (baseline_found) {
  cat(output_baseline, "\n")
}

cat("\n========================================\n")
cat("BURN-IN SCRIPT COMPLETED\n")
cat("========================================\n")
