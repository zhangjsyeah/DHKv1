#!/usr/bin/env Rscript
# Dahekou cemetery-level Monte Carlo simulation (Supplementary Fig. S22)
# Reconstructed from Supplementary Note 6 and Comment7_MonteCarlo_results.xlsx.
# This is not the recovered original script. The original seed is unavailable.
# The last simulated family is truncated to fill each fixed-size population;
# this is an explicit reconstruction choice, not documented in Note 6.
# Requires readxl for reading the original Excel files; simulation/plotting use base R.
# Run: Rscript S22_from_original_Excel.R [output_directory] [metadata.xlsx] [kinship.xlsx]

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) > 0L) args[1L] else "S22_results"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(outdir))
start <- proc.time()[["elapsed"]]

# 1. Read the original Excel input files, not a hand-entered summary.
if (!requireNamespace("readxl", quietly = TRUE)) {
  stop("Install readxl first: install.packages('readxl')")
}
meta_path <- if (length(args) >= 2L) args[2L] else "Table1-MC.xlsx"
kin_path <- if (length(args) >= 3L) args[3L] else "DHK-kinship_MID.xlsx"
meta <- as.data.frame(readxl::read_excel(meta_path))
kin <- as.data.frame(readxl::read_excel(kin_path))
stopifnot(all(c("ID", "Status", "DNA_sampled") %in% names(meta)),
          all(c("ID1", "ID2", "Relationship") %in% names(kin)))
meta$ID <- trimws(as.character(meta$ID))
meta$Status <- tolower(trimws(as.character(meta$Status)))
stopifnot(!anyNA(meta$ID), !anyDuplicated(meta$ID),
          all(meta$Status %in% c("noble", "commoner")),
          all(meta$DNA_sampled %in% c(0, 1)))
sampled <- meta[meta$DNA_sampled == 1, , drop = FALSE]
kin$ID1 <- trimws(as.character(kin$ID1))
kin$ID2 <- trimws(as.character(kin$ID2))
kin$Relationship <- trimws(as.character(kin$Relationship))
stopifnot(all(kin$Relationship %in% c("1st degree", "2nd degree", "3rd degree")),
          all(kin$ID1 %in% sampled$ID), all(kin$ID2 %in% sampled$ID),
          all(kin$ID1 != kin$ID2),
          !anyDuplicated(paste(pmin(kin$ID1, kin$ID2), pmax(kin$ID1, kin$ID2), sep = "|")))
N_noble <- sum(meta$Status == "noble")
N_commoner <- sum(meta$Status == "commoner")
n_noble <- sum(sampled$Status == "noble")
n_commoner <- sum(sampled$Status == "commoner")
# Count both endpoints of every unordered kinship edge. Keep zero-degree individuals.
sampled$Connectedness <- tabulate(match(c(kin$ID1, kin$ID2), sampled$ID), nbins = nrow(sampled))
status1 <- sampled$Status[match(kin$ID1, sampled$ID)]
status2 <- sampled$Status[match(kin$ID2, sampled$ID)]
NN <- sum(status1 == "noble" & status2 == "noble")
NC <- sum(status1 != status2)
CC <- sum(status1 == "commoner" & status2 == "commoner")
obs_noble <- mean(sampled$Connectedness[sampled$Status == "noble"])
obs_commoner <- mean(sampled$Connectedness[sampled$Status == "commoner"])
obs_delta <- obs_noble - obs_commoner
stopifnot(sum(sampled$Connectedness) == 2 * nrow(kin), NN + NC + CC == nrow(kin))
write.csv(sampled[, c("ID", "Status", "Connectedness")],
          file.path(outdir, "observed_individual_connectedness.csv"), row.names = FALSE)
write.csv(data.frame(NN = NN, NC = NC, CC = CC, total = nrow(kin)),
          file.path(outdir, "observed_pair_counts.csv"), row.names = FALSE)

# 2. Simulation settings. New seed; not the unknown historical seed.
seed <- 20261215L
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion",
        sample.kind = "Rejection")
set.seed(seed)
reference_mean <- 26L
B_primary <- 100000L
B_sensitivity <- 10000L
family_means <- 2:40

# Generate disjoint families from S = 1 + Poisson(mu - 1).
# Draw sequentially until the population is filled; truncate the last draw.
# Pre-generating N sizes is unnecessary; blocks improve efficiency at low mu.
family_sizes <- function(N, mu) {
  stopifnot(N > 0L, mu >= 1)
  remaining <- N
  sizes <- integer(0L)
  while (remaining > 0L) {
    k <- max(1L, ceiling(remaining / mu))
    proposed <- 1L + rpois(k, lambda = mu - 1)
    cs <- cumsum(proposed)
    if (cs[k] >= remaining) {
      j <- which(cs >= remaining)[1L]
      proposed <- proposed[seq_len(j)]
      proposed[j] <- remaining - sum(proposed[-j])
      sizes <- c(sizes, proposed)
      remaining <- 0L
    } else {
      sizes <- c(sizes, proposed)
      remaining <- remaining - cs[k]
    }
  }
  sizes
}

# Simple random sampling without replacement within a status group.
# If m_j sampled people belong to family j, each has m_j - 1 links.
# Sum of individual degrees is therefore sum_j m_j * (m_j - 1).
mean_connectedness <- function(N, n, mu) {
  sizes <- family_sizes(N, mu)
  sampled <- sample.int(N, n, replace = FALSE)
  family_id <- findInterval(sampled - 1L, c(0, cumsum(sizes)))
  m <- tabulate(family_id, nbins = length(sizes))
  sum(m * (m - 1)) / n
}

simulate_delta <- function(mu, B) {
  replicate(B, mean_connectedness(N_noble, n_noble, mu) -
                mean_connectedness(N_commoner, n_commoner, mu))
}

# Count ties as exceedances. The tiny numerical tolerance only guards against
# floating-point error: Delta lies on a discrete grid of width >= 1/270.
summarize_null <- function(x, mu) {
  b <- sum(x >= obs_delta - 1e-10)
  q <- quantile(x, c(0.95, 0.975), names = FALSE, type = 7)
  data.frame(mean_family_size = mu, replicates = length(x),
             observed_delta = obs_delta, null_mean = mean(x),
             null_q95 = q[1L], null_q975 = q[2L], exceedances = b,
             p_one_sided = (b + 1) / (length(x) + 1))
}

# Check the sampling/degree formula using a toy population with known families.
stopifnot(sum(c(2, 1, 0) * (c(2, 1, 0) - 1)) / 3 == 2/3)
set.seed(seed)

# 3. Reference model (panel A).
message("Running reference simulation: ", B_primary, " replicates")
null_primary <- simulate_delta(reference_mean, B_primary)
primary <- summarize_null(null_primary, reference_mean)
write.csv(data.frame(delta = null_primary),
          file.path(outdir, "primary_null_distribution.csv"), row.names = FALSE)
write.csv(primary, file.path(outdir, "primary_summary.csv"), row.names = FALSE)

# 4. Sensitivity analysis (panel B).
# Independent runs at every mean, including 26 (10,000, not 100,000 draws).
sensitivity <- do.call(rbind, lapply(family_means, function(mu) {
  message("Sensitivity: mean family size ", mu)
  summarize_null(simulate_delta(mu, B_sensitivity), mu)
}))
write.csv(sensitivity, file.path(outdir, "sensitivity_summary.csv"), row.names = FALSE)

# Historical reference values, kept separate from newly generated results.
archived <- data.frame(mean_family_size = 26L, replicates = 100000L,
                       observed_delta = 12.948148148148148,
                       null_mean = 6.809864592592593,
                       null_q95 = 9.918518518518518,
                       null_q975 = 11.066666666666666,
                       exceedances = 799L,
                       p_one_sided = 800 / 100001)
write.csv(archived, file.path(outdir, "archived_primary_summary.csv"), row.names = FALSE)
write.csv(data.frame(group = c("Noble", "Commoner"),
                     population = c(N_noble, N_commoner),
                     sampled = c(n_noble, n_commoner),
                     observed_mean_connectedness = c(obs_noble, obs_commoner)),
          file.path(outdir, "observed_summary.csv"), row.names = FALSE)

# 5. Recreate both panels from the NEW simulation, not archived target values.
# Histogram and density bandwidth are presentation choices; they may differ
# from the original figure. All plotted statistics are computed above.
plot_s22 <- function() {
  oldpar <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.0, 0.8),
                mgp = c(2.6, 0.8, 0), las = 1, bty = "l", cex = 0.85)
  on.exit(par(oldpar))
  blue <- "#1F77B4"
  orange <- "#FF7F0E"
  h <- hist(null_primary, breaks = 75, plot = FALSE)
  d <- density(null_primary)
  plot(h, freq = FALSE, col = "#C6DAE9", border = NA,
       xlim = range(h$breaks, obs_delta),
       ylim = c(0, 1.20 * max(h$density, d$y)),
       xlab = "Difference in mean connectedness (noble - commoner)",
       ylab = "Probability density", main = "")
  lines(d, col = orange, lwd = 1.6)
  abline(v = primary$null_q95, lty = 2, col = blue, lwd = 1.5)
  abline(v = obs_delta, col = blue, lwd = 1.8)
  legend("topleft", bty = "n", cex = 0.76,
         legend = c(sprintf("95th percentile = %.2f", primary$null_q95),
                    sprintf("Observed difference = %.2f", obs_delta),
                    sprintf("Null mean = %.2f", primary$null_mean),
                    sprintf("Monte Carlo P = %.4f", primary$p_one_sided),
                    sprintf("B = %s", format(B_primary, big.mark = ","))))
  mtext("A", side = 3, adj = 0, font = 2, line = 0.5)

  plot(sensitivity$mean_family_size, sensitivity$p_one_sided,
       type = "o", pch = 16, cex = 0.65, col = blue, lwd = 1.5,
       ylim = c(0, 1.15 * max(0.05, sensitivity$p_one_sided)),
       xlab = "Assumed mean family size", ylab = "One-sided Monte Carlo P")
  abline(h = 0.05, lty = 2, col = blue)
  abline(v = reference_mean, lty = 3, col = blue)
  legend("topleft", legend = "Reference mean = 26", bty = "n", cex = 0.8)
  mtext("B", side = 3, adj = 0, font = 2, line = 0.5)
}
pdf(file.path(outdir, "Fig_S22_rerun.pdf"), width = 8.5, height = 3.5,
    useDingbats = FALSE)
plot_s22()
invisible(dev.off())

# 6. Reproducibility metadata and console report.
writeLines(c(sprintf("Seed: %d (new seed)", seed), capture.output(sessionInfo())),
           file.path(outdir, "sessionInfo.txt"))
write.csv(data.frame(elapsed_seconds = proc.time()[["elapsed"]] - start),
          file.path(outdir, "runtime.csv"), row.names = FALSE)
print(primary, digits = 10)
print(sensitivity, row.names = FALSE)
message("Results written to: ", normalizePath(outdir))
