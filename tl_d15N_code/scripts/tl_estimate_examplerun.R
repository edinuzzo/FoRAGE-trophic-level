setwd("/Users/jdyeakel/Dropbox/PostDoc/2026_DelongNitro")
source("src/tl_estimation.R")

# -----------------------------------------------------------------------------
# Example
# -----------------------------------------------------------------------------
r <- trophic_level(
       mu_c   = 15.17, sd_c = 5,     # consumer delta-15N
       mu_b   = 6.50,  sd_b = 0.50,     # primary-consumer baseline
       mu_D   = 3.40,  sd_D = 1.0,      # Post (2002) defaults
       lambda = 2.0,                    # baseline trophic level
       N      = 1e5)

# Quick summary:
with(r, cat(sprintf(
  "MC:           mean = %.2f,  SD = %.2f  (95%% CI %.2f - %.2f)\nDelta-method: mean = %.2f,  SD = %.2f, SD_O2 = %.2f\n",
  mean, sd, q025, q975, delta_mean, delta_sd, delta_sd_O2)))

# Histogram:
samp_plot  <- r$samples
hist(samp_plot, breaks = 50, main = "TL distribution",
     xlab = "Trophic level", col = "grey80", border = "white", xlim = c(0,10))

