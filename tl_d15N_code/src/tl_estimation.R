# trophic_level.R
# -----------------------------------------------------------------------------
# Estimate a trophic-level distribution by Monte Carlo from summary statistics.
#
# Model:
#   TL = lambda + (X_c - X_b) / D
#   X_c ~ Normal(mu_c, sd_c)        consumer  delta-15N
#   X_b ~ Normal(mu_b, sd_b)        baseline  delta-15N
#   D   ~ LogNormal(mu_D, sd_D)      trophic enrichment factor (Delta_n)
#           [parameterised by desired mean and SD on the natural scale]
#
# Defaults:
#   - D is sampled from a log-normal moment-matched to (mu_D, sd_D). This
#     ensures D > 0 and avoids the pathological thin tail near zero that a
#     truncated Normal produces (small D → extreme TL outliers). When cv_D
#     is small (cv_D = sd_D/mu_D << 1, typical for TDF), the log-normal is
#     nearly symmetric and its mean/SD closely track the Normal approximation
#     used by the delta method, so the two remain directly comparable.
#   - X_c and X_b are sampled independently. Set sd_b = 0 for a fixed baseline.
#
# Returns a named list:
#   $mean, $sd, $median       MC summaries
#   $q025, $q975              MC 95% interval
#   $delta_mean               delta-method mean (2nd-order bias correction)
#   $delta_sd                 delta-method SD (1st-order)
#   $delta_sd_O2              delta-method SD (2nd-order)
#   $cv_D                     sd_D / mu_D  (normal-approx diagnostic)
#   $samples                  raw vector of TL draws
#   $n                        number of MC draws
#
# Dependencies: base R only.
# -----------------------------------------------------------------------------

trophic_level <- function(mu_c, sd_c,
                          mu_b, sd_b,
                          mu_D, sd_D,
                          lambda,
                          N = 1e5,
                          seed = NULL) {

  # ---- input validation --------------------------------------------------
  stopifnot(
    is.numeric(mu_c),  is.numeric(sd_c),  sd_c  >= 0,
    is.numeric(mu_b),  is.numeric(sd_b),  sd_b  >= 0,
    is.numeric(mu_D),  is.numeric(sd_D),  sd_D  >= 0, mu_D > 0,
    is.numeric(lambda),
    N >= 1000
  )
  if (!is.null(seed)) set.seed(seed)

  # ---- Monte Carlo sampling ---------------------------------------------
  Xc <- rnorm(N, mean = mu_c, sd = sd_c)
  Xb <- rnorm(N, mean = mu_b, sd = sd_b)

  # Log-normal moment-matched to (mu_D, sd_D) on the natural scale.
  D <- if (sd_D == 0) {
         rep(mu_D, N)
       } else {
         sd_ln <- sqrt(log(1 + (sd_D / mu_D)^2))
         mu_ln <- log(mu_D) - sd_ln^2 / 2
         rlnorm(N, meanlog = mu_ln, sdlog = sd_ln)
       }

  TL <- lambda + (Xc - Xb) / D

  # ---- closed-form delta-method cross-check -----------------------------
  # mean:        2nd-order bias correction  lambda + g*(1 + cv_D^2)
  # delta_sd:    1st-order variance
  # delta_sd_O2: 2nd-order variance
  g       <- (mu_c - mu_b) / mu_D
  cv_D    <- sd_D / mu_D
  dm_mean <- lambda + g * (1 + cv_D^2)
  dm_sd   <- sqrt((sd_c^2 + sd_b^2 + g^2 * sd_D^2) / mu_D^2)
  dm_sd_order2 <- sqrt(((sd_c^2 + sd_b^2)*(1 + 3*(sd_D/mu_D)^2) + g^2*sd_D^2*(1 + 8*(sd_D/mu_D)^2))/mu_D^2)

  # ---- output ------------------------------------------------------------
  list(
    mean       = mean(TL),
    sd         = sd(TL),
    median     = median(TL),
    q025       = unname(quantile(TL, 0.025)),
    q975       = unname(quantile(TL, 0.975)),
    delta_mean = dm_mean,
    delta_sd    = dm_sd,
    delta_sd_O2 = dm_sd_order2,
    cv_D       = cv_D,
    samples    = TL,
    n          = N
  )
}
