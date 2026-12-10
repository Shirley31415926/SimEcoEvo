# ============================================================
# Part3_summary.R
# Summarise replicate-level SD simulations and plot richness.
# Run after Part3.R has completed all replicate jobs.
# ============================================================

rm(list = ls())
results_dir <- "results/part3/hpc"
out_dir <- "results/part3"
files <- list.files(
  results_dir,
  pattern = "^part3_sd_rep_[0-9]+\\.csv$",
  full.names = TRUE
)
if (length(files) == 0) stop("No replicate CSV files found in results/part3.")

all_results <- do.call(rbind, lapply(files, read.csv))
all_results$extinction_depth <-
  all_results$immediate_species_richness -
  all_results$richness_after_1000_iterations

mean_table <- aggregate(
  cbind(immediate_species_richness, richness_after_1000_iterations) ~
    configuration + habitat_loss_percent,
  data = all_results,
  FUN = mean
)
sd_table <- aggregate(
  cbind(immediate_species_richness, richness_after_1000_iterations) ~
    configuration + habitat_loss_percent,
  data = all_results,
  FUN = sd
)
n_table <- aggregate(
  immediate_species_richness ~ configuration +
    habitat_loss_percent,
  data = all_results,
  FUN = length
)
extinction_table <- aggregate(
  extinction_depth ~ configuration + habitat_loss_percent,
  data = all_results,
  FUN = function(x) c(mean = mean(x), sd = sd(x), n = length(x))
)

names(mean_table)[3:4] <- c(
  "mean_immediate_richness",
  "mean_post_1000_richness"
)
names(sd_table)[3:4] <- c(
  "sd_immediate_richness",
  "sd_post_1000_richness"
)
names(n_table)[3] <- "n_replicates"
summary_table <- merge(
  mean_table,
  sd_table,
  by = c("configuration", "habitat_loss_percent")
)
summary_table <- merge(
  summary_table,
  n_table,
  by = c("configuration", "habitat_loss_percent")
)
summary_table$se_immediate <- summary_table$sd_immediate_richness /
  sqrt(summary_table$n_replicates)
summary_table$se_post_1000 <- summary_table$sd_post_1000_richness /
  sqrt(summary_table$n_replicates)
summary_table <- summary_table[order(summary_table$configuration,
                                     summary_table$habitat_loss_percent), ]

extinction_stats <- as.matrix(extinction_table$extinction_depth)
extinction_table$mean_extinction_depth <- extinction_stats[, "mean"]
extinction_table$se_extinction_depth <- extinction_stats[, "sd"] /
  sqrt(extinction_stats[, "n"])
extinction_table$extinction_depth <- NULL
extinction_table <- extinction_table[
  order(extinction_table$configuration,
        extinction_table$habitat_loss_percent),
]

write.csv(
  all_results,
  file.path(out_dir, "all_replicates.csv"),
  row.names = FALSE
)
write.csv(
  summary_table,
  file.path(out_dir, "spp_richness_summary.csv"),
  row.names = FALSE
)

# Panel A: original richness plot. Panel B: extinction depth.
# Arrange the two panels vertically and save on A4 paper (portrait).
pdf(file.path(out_dir, "Part3_Plot.pdf"), width = 8.27, height = 11.69)
oldpar <- par(no.readonly = TRUE)
par(mfrow = c(2, 1))
configs <- c("Random", "Clustered")
line_cols <- c("steelblue4", "firebrick3")
line_types <- c(1, 2)
phases <- c(
  "mean_immediate_richness",
  "mean_post_1000_richness"
)
phase_ses <- c("se_immediate", "se_post_1000")

all_mean <- c(summary_table$mean_immediate_richness,
              summary_table$mean_post_1000_richness)
all_se <- c(summary_table$se_immediate,
            summary_table$se_post_1000)
ylim <- range(c(all_mean - all_se, all_mean + all_se), na.rm = TRUE)

plot(NA, xlim = c(0, 100), ylim = c(0, ylim[2] * 1.2),
     xaxt = "n", yaxt = "n",
     xlab = "Habitat loss (%)", ylab = "Landscape species richness",
     main = "a) Species richness",
     las = 1, cex.lab = 1.15, cex.axis = 1.0, cex.main = 1.15)
axis(1, at = seq(0, 100, by = 25))
axis(2, at = seq(0, ceiling(ylim[2] * 1.2), by = 100), las = 1)

for (j in seq_along(phases)) {
  for (i in seq_along(configs)) {
    d <- summary_table[summary_table$configuration == configs[i], ]
    d <- d[order(d$habitat_loss_percent), ]
    lines(d$habitat_loss_percent, d[[phases[j]]], type = "b",
          pch = 16, lwd = 2, col = line_cols[i], lty = line_types[j])
    arrows(d$habitat_loss_percent,
           d[[phases[j]]] - d[[phase_ses[j]]],
           d$habitat_loss_percent,
           d[[phases[j]]] + d[[phase_ses[j]]],
           angle = 90, code = 3, length = 0.035,
           col = line_cols[i])
  }
}

legend("bottomleft", inset = c(0.02, 0.02),
       legend = c(paste(configs, "- Immediate", sep = ""),
                  paste(configs, "- After 1,000 iterations", sep = "")),
       col = rep(line_cols, times = 2),
       lty = rep(line_types, each = 2),
       pch = 16, lwd = 2, bty = "n")

extinction_range <- range(
  c(extinction_table$mean_extinction_depth -
      extinction_table$se_extinction_depth,
    extinction_table$mean_extinction_depth +
      extinction_table$se_extinction_depth),
  na.rm = TRUE
)
extinction_pad <- max(diff(extinction_range) * 0.1, 1)
plot(NA, xlim = c(0, 100),
     ylim = c(extinction_range[1] - extinction_pad,
              extinction_range[2] + extinction_pad),
     xaxt = "n", yaxt = "n",
     xlab = "Habitat loss (%)", ylab = "Extinction depth",
     main = "b) Extinction depth", las = 1,
     cex.lab = 1.15, cex.axis = 1.0, cex.main = 1.15)
axis(1, at = seq(0, 100, by = 25))
axis(2, las = 1)
for (i in seq_along(configs)) {
  d <- extinction_table[
    extinction_table$configuration == configs[i],
  ]
  d <- d[order(d$habitat_loss_percent), ]
  lines(d$habitat_loss_percent, d$mean_extinction_depth,
        type = "b", pch = 16, lwd = 2, col = line_cols[i])
  arrows(d$habitat_loss_percent,
         d$mean_extinction_depth - d$se_extinction_depth,
         d$habitat_loss_percent,
         d$mean_extinction_depth + d$se_extinction_depth,
         angle = 90, code = 3, length = 0.035, col = line_cols[i])
}
legend("topleft", legend = configs, col = line_cols,
       lty = 1, pch = 16, lwd = 2, bty = "n")
par(oldpar)
dev.off()

print(summary_table)
message("Summary table and figure saved in ", out_dir)
