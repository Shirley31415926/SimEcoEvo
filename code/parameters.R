growth_matrix <- matrix(
  c(0.1, 0.0, 0.0, 0.0,
    0.5, 0.4, 0.0, 0.0,
    0.0, 0.4, 0.7, 0.0,
    0.0, 0.0, 0.25, 0.4),
  nrow = 4,
  ncol = 4,
  byrow = TRUE
)

reproduction_matrix <- matrix(
  c(0.0, 0.0, 0.0, 2.6,
    0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0, 0.0),
  nrow = 4,
  ncol = 4,
  byrow = TRUE
)

# Projection matrix for deterministic simulations
projection_matrix <- reproduction_matrix + growth_matrix

# Clutch size probability distribution
clutch_distribution <- c(
  0.06, 0.08, 0.13, 0.15, 0.16,
  0.18, 0.15, 0.06, 0.03
)
