# ============================================================
# Part 2: Neutral Model of an Ecological Community
#
# Panel A: Species richness through time
# Panel B: Average species abundance distribution (octaves)
#
# Two initial conditions:
# 1. Maximum initial richness (J unique species)
# 2. Minimum initial richness (1 species)
#
# ============================================================


# ============================================================
# 1. PARAMETERS
# ============================================================

rm(list = ls())

# Community parameters
J <- 100
T <- 200
nu <- 0.1

# Number of neutral steps per generation
steps_per_generation <- J

# Fraction of the simulation used as burn-in
burn_in_fraction <- 0.5

# Reproducibility
random_seed <- 123

set.seed(random_seed)


# ============================================================
# 2. OUTPUT DIRECTORY
# ============================================================

output_dir <- "results/part2"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

output_pdf <- file.path(
  output_dir,
  "Part2_Plots.pdf"
)
output_rda <- file.path(
  output_dir,
  "Part2.RData"
)

# ============================================================
# 3. CHECK PARAMETERS
# ============================================================

stopifnot(
  length(J) == 1,
  is.finite(J),
  J >= 2,
  J == as.integer(J),

  length(T) == 1,
  is.finite(T),
  T >= 1,
  T == as.integer(T),

  length(nu) == 1,
  is.finite(nu),
  nu >= 0,
  nu <= 1,

  burn_in_fraction >= 0,
  burn_in_fraction < 1
)

J <- as.integer(J)
T <- as.integer(T)

steps_per_generation <- J

burn_in <- floor(T * burn_in_fraction)


# ============================================================
# 4. INITIAL COMMUNITIES
# ============================================================

# Maximum possible initial species richness:
# Every individual belongs to a unique species.

initial_max <- seq_len(J)


# Minimum possible initial species richness:
# All individuals belong to the same species.

initial_min <- rep(1L, J)


# ============================================================
# 5. FUNCTION: ONE NEUTRAL STEP
# ============================================================

neutral_step <- function(community, nu, next_species_id) {

  J <- length(community)

  # Randomly select an individual to die
  dead <- sample.int(J, 1L)

  # Select a parent from the remaining J - 1 individuals
  # The dead individual cannot reproduce itself.

  parent <- sample.int(J - 1L, 1L)

  # Adjust parent index to exclude the dead individual
  if (parent >= dead) {
    parent <- parent + 1L
  }

  # Speciation or inheritance
  if (runif(1) < nu) {

    # A completely new species is introduced
    community[dead] <- next_species_id

    next_species_id <- next_species_id + 1L

  } else {

    # Offspring inherits parent's species identity
    community[dead] <- community[parent]

  }

  return(list(
    community = community,
    next_species_id = next_species_id
  ))
}


# ============================================================
# 6. FUNCTION: SPECIES ABUNDANCE OCTAVES
# ============================================================

calculate_octaves <- function(community) {

  # Count individuals belonging to each species
  abundances <- as.integer(table(community))

  # Number of octave categories
  max_octave <- floor(log2(length(community))) + 1L

  octaves <- integer(max_octave)

  # Octave 1: abundance = 1
  # Octave 2: abundance = 2-3
  # Octave 3: abundance = 4-7
  # Octave 4: abundance = 8-15
  # ...
  
  for (abundance in abundances) {

    if (abundance == 1L) {

      octave <- 1L

    } else {

      octave <- floor(log2(abundance)) + 1L

    }

    octaves[octave] <- octaves[octave] + 1L
  }

  return(octaves)
}


# ============================================================
# 7. FUNCTION: SIMULATE NEUTRAL COMMUNITY
# ============================================================

simulate_neutral <- function(
    initial_community,
    T,
    nu,
    burn_in,
    steps_per_generation
) {

  community <- initial_community

  J <- length(community)

  # The next available species identity
  next_species_id <- max(community) + 1L

  # Store species richness through time
  richness <- numeric(T + 1L)

  richness[1] <- length(unique(community))

  # Store octave distributions during equilibrium
  max_octave <- floor(log2(J)) + 1L

  octave_history <- matrix(
    0,
    nrow = max_octave,
    ncol = T - burn_in
  )

  # ----------------------------------------------------------
  # Run simulation
  # ----------------------------------------------------------

  for (generation in seq_len(T)) {

    for (step in seq_len(steps_per_generation)) {

      result <- neutral_step(
        community,
        nu,
        next_species_id
      )

      community <- result$community
      next_species_id <- result$next_species_id
    }

    # Record species richness
    richness[generation + 1L] <-
      length(unique(community))

    # Record octave distribution after burn-in
    if (generation > burn_in) {

      octave_history[
        ,
        generation - burn_in
      ] <- calculate_octaves(community)

    }
  }

  # Average community structure across equilibrium period
  mean_octaves <- rowMeans(octave_history)

  return(list(
    richness = richness,
    mean_octaves = mean_octaves,
    octave_history = octave_history
  ))
}


# ============================================================
# 8. RUN TWO SIMULATIONS
# ============================================================

cat("Running neutral community simulations...\n")

# Maximum initial richness
result_max <- simulate_neutral(
  initial_community = initial_max,
  T = T,
  nu = nu,
  burn_in = burn_in,
  steps_per_generation = steps_per_generation
)

# Minimum initial richness
result_min <- simulate_neutral(
  initial_community = initial_min,
  T = T,
  nu = nu,
  burn_in = burn_in,
  steps_per_generation = steps_per_generation
)

cat("Simulations completed.\n")

save(result_max, result_min, J, T, nu, burn_in, steps_per_generation,
     file = output_rda)
# ============================================================
# 9. PREPARE RESULTS
# ============================================================

# Time series
time <- 0:T

richness_max <- result_max$richness
richness_min <- result_min$richness

# Average octave distributions
octaves_max <- result_max$mean_octaves
octaves_min <- result_min$mean_octaves

# Octave labels
max_octave <- floor(log2(J)) + 1L

octave_labels <- sapply(seq_len(max_octave), function(i) {
  lo <- if (i == 1) 1 else 2^(i - 1)
  hi <- 2^i - 1
  if (lo == hi) as.character(lo) else paste0(lo, "-", hi)
})

# Maximum richness for plotting
max_richness <- max(
  richness_max,
  richness_min
)


# ============================================================
# 10. PLOT TWO-PANEL FIGURE
# ============================================================

pdf(
  output_pdf,
  width = 11.7,
  height = 8.3,
  pointsize = 11
)

# Two panels side by side
par(
  mfrow = c(1, 2),
  mar = c(5, 5, 4, 1),
  oma = c(1, 0, 1, 0),
  family = "sans"
)


# ------------------------------------------------------------
# PANEL A: Species richness through time
# ------------------------------------------------------------

plot(
  time,
  richness_max,
  type = "l",
  lwd = 2,
  col = "firebrick",
  ylim = c(0, J),
  xlim = c(0, T),
  xlab = "Generation",
  ylab = "Species richness",
  main = "(a) Species richness through time",
  cex.lab = 1.8,
  cex.axis = 1.05,
  cex.main = 1.5,
  font.lab = 2
)

lines(
  time,
  richness_min,
  lwd = 2,
  col = "steelblue",
  lty = 1
)

legend(
  "right",
  legend = c(
    "Maximum initial richness",
    "Minimum initial richness"
  ),
  col = c("firebrick", "steelblue"),
  lty = c(1, 1),
  lwd = 2,
  bty = "n",
  cex = 1
)


# ------------------------------------------------------------
# PANEL B: Average species abundance distribution
# ------------------------------------------------------------

octave_matrix <- rbind(
  "Maximum initial richness" = octaves_max,
  "Minimum initial richness" = octaves_min
)

barplot(
  octave_matrix,
  beside = TRUE,
  names.arg = octave_labels,
  col = c("firebrick", "steelblue"),
  border = NA,
  ylim = c(0, max(octave_matrix) * 1.2),
  xlab = "Abundance octave",
  ylab = "Mean number of species",
  main = "(b) Average species abundance distribution",
  cex.names = 0.85,
  cex.lab = 1.8,
  cex.axis = 1.05,
  cex.main = 1.5,
  font.lab = 2,
  las = 1
)

legend(
  "topright",
  legend = rownames(octave_matrix),
  fill = c("firebrick", "steelblue"),
  border = NA,
  bty = "n",
  cex = 1
)


# ------------------------------------------------------------
# CLOSE PDF
# ------------------------------------------------------------

dev.off()


# ============================================================
# 11. OUTPUT SUMMARY
# ============================================================

cat("\n========== SIMULATION SUMMARY ==========\n")

cat("Community size:", J, "\n")
cat("Generations:", T, "\n")
cat("Speciation rate:", nu, "\n")
cat("Neutral steps per generation:", steps_per_generation, "\n")
cat("Burn-in generations:", burn_in, "\n")
cat("Equilibrium averaging generations:", T - burn_in, "\n")

cat("\nFinal species richness:\n")

cat(
  "Maximum initial richness:",
  tail(richness_max, 1),
  "\n"
)

cat(
  "Minimum initial richness:",
  tail(richness_min, 1),
  "\n"
)

cat("\nMean octave distribution:\n")

print(
  data.frame(
    Octave = octave_labels,
    Maximum_initial = round(octaves_max, 3),
    Minimum_initial = round(octaves_min, 3)
  )
)

cat("\nFigure saved to:", output_pdf, "\n")
cat("\nSimulation data saved to:", output_rda, "\n")
