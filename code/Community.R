# ============================================================
# Community.R
# de Jager & Pos (2026): SD (same-dispersal) implementation
#
# Landscape: 20 x 20 toroidal lattice (400 subcommunities)
# Each pristine subcommunity: 1,000 individuals, one per species
# Species pool: 1,000 species
# Dispersal: 2-D exponential kernel, lambda = 0.8
# Dispersal neighbourhood: 11 x 11 (121 positions, including origin)
# Dynamics: each individual produces one offspring per iteration;
#           all replacement events are randomly ordered and applied
#           sequentially; each offspring replaces one random resident
#           in its destination subcommunity.
# ============================================================

if (!requireNamespace("Rcpp", quietly = TRUE)) {
  stop("Package 'Rcpp' is required. Install it with install.packages('Rcpp').")
}

# Compile the event engine once per R session.
Rcpp::sourceCpp(code = '
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <random>
#include <cmath>

using namespace Rcpp;

// [[Rcpp::export]]
IntegerMatrix update_sd_torus_cpp(
    IntegerMatrix community,
    IntegerVector active_cells,
    int nrow,
    int ncol,
    double lambda,
    int window_radius
) {

    // 在这里保留你原来的整个 C++ 函数内部代码
}
')

# Initialise pristine landscape: every cell starts with one individual
# of each of the 1,000 species. Individuals are randomly ordered within cells.
initialise_pristine_community <- function(nrow = 20, ncol = 20,
                                          n_species = 1000) {
  n_cells <- nrow * ncol
  community <- matrix(NA_integer_, nrow = n_cells, ncol = n_species)
  for (cell in seq_len(n_cells)) {
    community[cell, ] <- sample.int(n_species, n_species, replace = FALSE)
  }
  community
}

calculate_richness <- function(community, active_cells) {
  if (length(active_cells) == 0) return(0L)
  length(unique(as.vector(community[active_cells, , drop = FALSE])))
}

apply_habitat_loss <- function(community, habitat) {
  habitat_vec <- as.vector(habitat)
  if (length(habitat_vec) != nrow(community)) {
    stop("Habitat size does not match the number of subcommunities.")
  }
  if (any(!habitat_vec %in% c(0, 1))) stop("Habitat must contain only 0 and 1.")
  out <- community
  out[habitat_vec == 0, ] <- 0L
  out
}

simulate_community <- function(community, habitat,
                               n_generations = 1000,
                               lambda = 0.8,
                               window_radius = 5,
                               record_every = 10) {
  if (!is.matrix(community) || !is.matrix(habitat)) {
    stop("community and habitat must both be matrices.")
  }
  if (nrow(community) != length(habitat)) {
    stop("community rows must equal the number of landscape cells.")
  }
  if (n_generations < 0 || n_generations != as.integer(n_generations)) {
    stop("n_generations must be a non-negative integer.")
  }
  if (record_every < 1 || record_every != as.integer(record_every)) {
    stop("record_every must be a positive integer.")
  }

  nr <- nrow(habitat)
  nc <- ncol(habitat)
  active <- which(as.vector(habitat) == 1)
  if (length(active) == 0) stop("No suitable subcommunities remain.")
  if (any(community[active, , drop = FALSE] < 1)) {
    stop("Every individual in every active subcommunity must have a species ID.")
  }

  record_at <- sort(unique(c(0L, seq(record_every, n_generations, by = record_every),
                             n_generations)))
  richness <- integer(length(record_at))
  richness[1] <- calculate_richness(community, active)
  ri <- 2L

  for (g in seq_len(n_generations)) {
    community <- update_sd_torus_cpp(
      community = community,
      active_cells = as.integer(active),
      nrow = nr,
      ncol = nc,
      lambda = lambda,
      window_radius = window_radius
    )
    if (g %in% record_at) {
      richness[ri] <- calculate_richness(community, active)
      ri <- ri + 1L
    }
  }

  list(
    final_community = community,
    trajectory = data.frame(generation = record_at, richness = richness),
    initial_richness = richness[1],
    final_richness = calculate_richness(community, active),
    n_active_subcommunities = length(active),
    n_individuals = length(active) * ncol(community)
  )
}
