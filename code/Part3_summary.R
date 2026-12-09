# ============================================================
# Part3_summary.R
# Summarise replicate-level SD simulations and plot richness.
# Run after Part3.R has completed all replicate jobs.
# ============================================================

rm(list = ls())
results_dir <- "results/part3/hpc"
out_dir <- "results/part3"
files <- list.files(results_dir, pattern = "^part3_sd_rep_[0-9]+\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No replicate CSV files found in results/part3.")

all_results <- do.call(rbind, lapply(files, read.csv))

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
  immediate_species_richness ~ configuration + habitat_loss_percent,
  data = all_results,
  FUN = length
)

names(mean_table)[3:4] <- c("mean_immediate_richness", "mean_post_1000_richness")
names(sd_table)[3:4] <- c("sd_immediate_richness", "sd_post_1000_richness")
names(n_table)[3] <- "n_replicates"
summary_table <- merge(mean_table, sd_table,
                       by = c("configuration", "habitat_loss_percent"))
summary_table <- merge(summary_table, n_table,
                       by = c("configuration", "habitat_loss_percent"))

summary_table$se_immediate <- summary_table$sd_immediate_richness / sqrt(summary_table$n_replicates)
summary_table$se_post_1000 <- summary_table$sd_post_1000_richness / sqrt(summary_table$n_replicates)
summary_table <- summary_table[order(summary_table$configuration,
                                     summary_table$habitat_loss_percent), ]

write.csv(all_results, file.path(out_dir, "all_replicates.csv"), row.names = FALSE)
write.csv(summary_table, file.path(out_dir, "spp_richness_summary.csv"), row.names = FALSE)

# Two-panel figure: immediate richness and richness after 1,000 iterations.
pdf(file.path(out_dir, "Part3_Plot.pdf"), width = 9, height = 8)
oldpar <- par(no.readonly = TRUE)
par(mfrow = c(2, 1), mar = c(4.5, 5, 3, 2), oma = c(0, 0, 1, 0))
configs <- c("Random", "Clustered")
line_cols <- c("steelblue4", "firebrick3")

plot_panel <- function(mean_col, se_col, panel_title,
                       x_axis_ticks = seq(0, 100, by = 10)) {
  y <- summary_table[[mean_col]]
  se <- summary_table[[se_col]]
  x_grid_ticks <- seq(0, 100, by = 5)
  y_range <- range(c(y - se, y + se), na.rm = TRUE)
  y_ticks <- seq(floor(y_range[1] / 5) * 5,
                 ceiling(y_range[2] / 5) * 5,
                 by = 5)
  plot(NA, xlim = c(0, 100), ylim = range(y_ticks), xaxt = "n", yaxt = "n",
       xlab = "Habitat loss (%)", ylab = "Landscape species richness",
       main = panel_title, las = 1, cex.lab = 1.15, cex.axis = 1.0,
       cex.main = 1.15)
  abline(v = x_grid_ticks, h = y_ticks, col = "grey85", lty = 1)
  axis(1, at = x_axis_ticks)
  axis(2, at = y_ticks, las = 1)
  for (i in seq_along(configs)) {
    d <- summary_table[summary_table$configuration == configs[i], ]
    d$habitat_loss_percent <- as.numeric(d$habitat_loss_percent)
    d <- d[order(d$habitat_loss_percent), ]
    lines(d$habitat_loss_percent, d[[mean_col]], type = "b",
          pch = 16, lwd = 2, col = line_cols[i])
    arrows(d$habitat_loss_percent,
           d[[mean_col]] - d[[se_col]],
           d$habitat_loss_percent,
           d[[mean_col]] + d[[se_col]],
           angle = 90, code = 3, length = 0.035,
           col = line_cols[i])
  }
  legend("topright", legend = configs, col = line_cols,
         lty = 1, pch = 16, lwd = 2, bty = "n")
}

plot_panel("mean_immediate_richness", "se_immediate",
           "A. Immediate species richness after habitat loss")
plot_panel("mean_post_1000_richness", "se_post_1000",
           "B. Species richness after 1,000 post-loss iterations",
           x_axis_ticks = seq(0, 100, by = 10))
par(oldpar)
dev.off()

print(summary_table)
message("Summary table and figure saved in ", out_dir)
