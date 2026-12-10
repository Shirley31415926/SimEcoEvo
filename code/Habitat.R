# ============================================================
# Habitat.R
# Sequential habitat-loss orders inspired by de Jager & Pos (2026)
# Random: mu = 1; Clustered: mu = 5
# Toroidal distances are used on the 20 x 20 landscape.
# ============================================================
# torus boundary: continuous wrapping in both row and column directions.
torus_distance <- function(cell_a, cell_b, nrow = 20, ncol = 20) { 
  ra <- ((cell_a - 1) %% nrow) + 1
  ca <- ((cell_a - 1) %/% nrow) + 1
  rb <- ((cell_b - 1) %% nrow) + 1
  cb <- ((cell_b - 1) %/% nrow) + 1
  dr0 <- abs(ra - rb)
  dc0 <- abs(ca - cb)
  dr <- min(dr0, nrow - dr0)
  dc <- min(dc0, ncol - dc0)
  sqrt(dr^2 + dc^2)
}

# Generate one sequential ordering of cells to be destroyed.
# The first destroyed cell is selected uniformly. Later cells are selected
# with weights increasing with proximity to already-destroyed cells:
# weight(i) = sum_j distance(i,j)^(-mu), for 1 <= distance <= 50.
generate_loss_order <- function(nrow = 20, ncol = 20, mu = 1) {
  if (mu < 1 || !is.finite(mu)) stop("mu must be finite and >= 1.")
  n <- nrow * ncol
  order <- integer(n)
  order[1] <- sample.int(n, 1)
  lost <- rep(FALSE, n)
  lost[order[1]] <- TRUE

  for (k in 2:n) {
    candidates <- which(!lost)
    weights <- vapply(candidates, function(candidate) {
      d <- vapply(which(lost), function(existing) {
        torus_distance(candidate, existing, nrow, ncol)
      }, numeric(1))
      d <- d[d >= 1 & d <= 50]
      if (length(d) == 0) 0 else sum(d^(-mu))
    }, numeric(1))

    if (!all(is.finite(weights)) || sum(weights) <= 0) {
      selected <- candidates[sample.int(length(candidates), 1)]
    } else {
      selected <- candidates[sample.int(length(candidates), 1, prob = weights)]
    }
    order[k] <- selected
    lost[selected] <- TRUE
  }
  order
}

habitat_from_loss_order <- function(loss_order, loss_proportion,
                                    nrow = 20, ncol = 20) {
  if (loss_proportion < 0 || loss_proportion > 1) {
    stop("loss_proportion must be between 0 and 1.")
  }
  n <- nrow * ncol
  n_lost <- round(n * loss_proportion)
  habitat <- matrix(1L, nrow = nrow, ncol = ncol)
  if (n_lost > 0) habitat[loss_order[seq_len(n_lost)]] <- 0L
  habitat
}

plot_habitat <- function(habitat, main = "Habitat") {
  image(seq_len(ncol(habitat)), seq_len(nrow(habitat)),
        t(habitat[nrow(habitat):1, ]),
        col = c("grey25", "white"), breaks = c(-0.5, 0.5, 1.5),
        axes = FALSE, xlab = "Column", ylab = "Row", main = main, asp = 1)
  axis(1); axis(2); box()
}