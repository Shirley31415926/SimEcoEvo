# ============================================================
# Part 1: Final two-panel figure
# Panel A: deterministic and stochastic population trajectories
# Panel B: extinction probability from 20 HPC jobs
# ============================================================

rm(list = ls())

# ------------------------------------------------------------
# 1. File paths and settings
# ------------------------------------------------------------

local_file <- "results/part1/part1_local.RData"
hpc_dir <- "results/part1/hpc"

output_pdf <- "results/part1/Part1_HPC_plot.pdf"
output_png <- "results/part1/Part1_HPC_plot.png"

initial_sizes <- c(3, 10, 30, 100)
n <- 20
simulations <- 40

dir.create("results/part1", recursive = TRUE,
           showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load local simulation data for Panel A
# ------------------------------------------------------------

if (!file.exists(local_file)) {
  stop("Local RData file not found: ", local_file)
}

local_env <- new.env()
load(local_file, envir = local_env)

required_objects <- c(
  "det_100", "det_10",
  "stoch_100", "stoch_10"
)

missing_objects <- required_objects[
  !vapply(required_objects, exists,
          logical(1), envir = local_env,
          inherits = FALSE)
]

if (length(missing_objects) > 0) {
  stop("Missing objects in local RData: ",
       paste(missing_objects, collapse = ", "))
}

det_100 <- local_env$det_100
det_10 <- local_env$det_10
stoch_100 <- as.matrix(local_env$stoch_100)
stoch_10 <- as.matrix(local_env$stoch_10)

# 24 time steps plus the initial population at time 0
time <- seq_along(det_100) - 1

stopifnot(
  length(det_100) == 25,
  length(det_10) == 25,
  nrow(stoch_100) == 25,
  nrow(stoch_10) == 25
)

# Show five example stochastic trajectories
n_examples <- min(
  5,
  ncol(stoch_100),
  ncol(stoch_10)
)

# Zero populations cannot be displayed on a log axis.
# Replace zeros with NA so trajectories stop at extinction.
stoch_100_plot <- stoch_100[, seq_len(n_examples), drop = FALSE]
stoch_10_plot <- stoch_10[, seq_len(n_examples), drop = FALSE]

stoch_100_plot[stoch_100_plot <= 0] <- NA
stoch_10_plot[stoch_10_plot <= 0] <- NA

# ------------------------------------------------------------
# 3. Load and validate all 20 HPC result files for Panel B
# ------------------------------------------------------------

hpc_files <- file.path(
  hpc_dir,
  sprintf("part1_hpc_job_%02d.RData", 1:n)
)

missing_files <- hpc_files[!file.exists(hpc_files)]

if (length(missing_files) > 0) {
  stop(
    "Missing HPC files:\n",
    paste(missing_files, collapse = "\n")
  )
}

all_results <- do.call(rbind, lapply(hpc_files, function(f) {

  job_env <- new.env()
  load(f, envir = job_env)

  if (!exists("results", envir = job_env,
              inherits = FALSE)) {
    stop("Object 'results' missing from: ", f)
  }

  job_results <- job_env$results

  stopifnot(
    nrow(job_results) == 160,
    all(table(factor(
      job_results$initial_population,
      levels = initial_sizes
    )) == simulations)
  )

  job_results
}))

# Validate the complete dataset
stopifnot(nrow(all_results) == 3200)

stopifnot(
  all(table(factor(
    all_results$initial_population,
    levels = initial_sizes
  )) == 800)
)

stopifnot(length(unique(all_results$seed)) == 3200)

# Calculate extinction probability and 95% confidence interval
extinction_summary <- aggregate(
  extinct ~ initial_population,
  data = all_results,
  FUN = mean
)

extinction_summary <- extinction_summary[
  order(extinction_summary$initial_population),
]

names(extinction_summary) <- c(
  "initial_population",
  "extinction_probability"
)

n_per_size <- table(all_results$initial_population)
extinction_summary$n <- as.integer(
  n_per_size[as.character(extinction_summary$initial_population)]
)

extinction_summary$standard_error <- sqrt(
  extinction_summary$extinction_probability *
    (1 - extinction_summary$extinction_probability) /
    extinction_summary$n
)

extinction_summary$ci_lower <- pmax(
  0,
  extinction_summary$extinction_probability -
    1.96 * extinction_summary$standard_error
)
extinction_summary$ci_upper <- pmin(
  1,
  extinction_summary$extinction_probability +
    1.96 * extinction_summary$standard_error
)

print(extinction_summary)

# Save summary data for reproducibility
save(
  all_results,
  extinction_summary,
  file = "results/part1/Part1_HPC_summary.RData"
)

write.csv(
  extinction_summary,
  "results/part1/Part1_extinction_summary.csv",
  row.names = FALSE
)


# ------------------------------------------------------------
# 4. Function to draw the final two-panel figure
# ------------------------------------------------------------

draw_final_figure <- function() {

  # Stack Panel A, the shared legend, and Panel B vertically
  layout(
    matrix(c(1, 3, 2), ncol = 1),
    heights = c(3.2, 0.65, 2.7)
  )

  # Consistent typography and margins
  par(
    mar = c(5.8, 7.2, 4.5, 1.8),
    oma = c(1.0, 1.2, 1.0, 1.2),
    cex.axis = 1.65,
    cex.lab = 2.0,
    cex.main = 1.30,
    las = 1,
    mgp = c(3.8, 1.2, 0),
    tcl = -0.35
  )

  # ==========================================================
  # Panel A: Population trajectories
  # ==========================================================

  max_population <- max(
    det_100,
    det_10,
    stoch_100_plot,
    stoch_10_plot,
    na.rm = TRUE
  )

  plot(
    time,
    det_100,
    type = "l",
    col = "#C43C39",
    lwd = 2.5,
    log = "y",
    ylim = c(1, max_population * 1.35),
    xlim = c(-0.8, 24.8),
    xlab = "Time step",
    ylab = "Total population size (log scale)",
    main = "",
    cex.axis = 1.65,
    cex.lab = 2.0,
    tck = -0.020
  )

  # Stochastic trajectories: initial population = 100
  matlines(
    time,
    stoch_100_plot,
    col = adjustcolor("#C43C39", alpha.f = 0.45),
    lty = 2,
    lwd = 1.3
  )

  # Deterministic trajectory: initial population = 10
  lines(
    time,
    det_10,
    col = "#3569A8",
    lwd = 2.5
  )

  # Stochastic trajectories: initial population = 10
  matlines(
    time,
    stoch_10_plot,
    col = adjustcolor("#3569A8", alpha.f = 0.45),
    lty = 2,
    lwd = 1.7
  )

  mtext(
    "(a) Population trajectories",
    side = 3,
    adj = 0,
    line = 2.2,
    font = 2,
    cex = 1.45
  )
  box(lwd = 0.8)

# ==========================================================
# Panel B: Extinction probability
# ==========================================================

plot(
  extinction_summary$initial_population,
  extinction_summary$extinction_probability,
  type = "n",
  log = "x",
  xlim = c(2.2, 135),
  ylim = c(-0.015, 0.465),
  xaxt = "n",
  xlab = "Initial adult population size (log scale)",
  ylab = "Probability of extinction",
  main = "",
  cex.axis = 1.65,
  cex.lab = 2.0
)


# Horizontal reference grid
abline(
  h = seq(0, 0.4, by = 0.1),
  col = "grey85",
  lty = 3
)

# Log-scaled x-axis with the four actual population sizes
axis(
  1,
  at = initial_sizes,
  labels = initial_sizes
)

# Connect the four observations
lines(
  extinction_summary$initial_population,
  extinction_summary$extinction_probability,
  col = "darkgreen",
  lwd = 2
)

points(
  extinction_summary$initial_population,
  extinction_summary$extinction_probability,
  pch = 19,
  cex = 1.4,
  col = "darkgreen"
)

has_error_bar <- extinction_summary$ci_upper > extinction_summary$ci_lower
if (any(has_error_bar)) {
  arrows(
    x0 = extinction_summary$initial_population[has_error_bar],
    y0 = extinction_summary$ci_lower[has_error_bar],
    x1 = extinction_summary$initial_population[has_error_bar],
    y1 = extinction_summary$ci_upper[has_error_bar],
    angle = 90,
    code = 3,
    length = 0.09,
    col = "darkgreen",
    lwd = 1.8
  )
}

mtext(
  "(b) Extinction probability",
  side = 3,
  adj = 0,
  line = 2.2,
  font = 2,
  cex = 1.45
)

box()


# =========================================================
# Legend for Panel A
# =========================================================
par(mar = c(0, 0, 0, 0))

plot.new()

legend(
  "center",
  legend = c(
    "100 adults: deterministic",
    "100 adults: stochastic",
    "10 adults: deterministic",
    "10 adults: stochastic"
  ),
  col = c("#C43C39", "#C43C39", "#3569A8", "#3569A8"),
  lty = c(1, 2, 1, 2),
  lwd = c(3.0, 1.7, 3.0, 1.7),
  ncol = 2,
  bty = "n",
  cex = 1.45,
  x.intersp = 0.8,
  y.intersp = 1.3,
  seg.len = 2.5
)
}

# ------------------------------------------------------------
# 5. Export PDF and high-resolution PNG
# ------------------------------------------------------------
# A4 portrait dimensions in inches
a4_width <- 8.27
a4_height <- 11.69

pdf(
  output_pdf,
  width = a4_width,
  height = a4_height,
  pointsize = 12
)

draw_final_figure()
dev.off()

png(
  output_png,
  width = round(a4_width * 300),
  height = round(a4_height * 300),
  res = 300
)

draw_final_figure()
dev.off()

cat("\nFinal figure generated successfully.\n")
cat("PDF:", output_pdf, "\n")
cat("PNG:", output_png, "\n")
cat("Total simulations:", nrow(all_results), "\n")
