workingdirectory <- getwd()
setwd(workingdirectory)
source("src/tl_estimation.R")

# TDF: Post (2002) defaults, applied uniformly
MU_D <- 3.40
SD_D <- 1.00

# Baseline d15N standard deviation, applied uniformly
SD_B <- 1.0

# ── Load ───────────────────────────────────────────────────────────────────────
dat <- read.csv(
  "data/extracted_data2_audited - cleaned data.csv",
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "N/A")
)

# ── Parse reported_n: "3-5" → midpoint 4, integers pass through ───────────────
parse_n <- function(x) {
  x <- trimws(as.character(x))
  if (is.na(x) || x == "") return(NA_real_)
  if (grepl("^[0-9]+(\\.[0-9]+)?$", x)) return(as.numeric(x))
  if (grepl("^([0-9]+)-([0-9]+)$", x)) {
    return(mean(as.numeric(strsplit(x, "-")[[1]])))
  }
  NA_real_
}
dat$n_numeric <- sapply(dat$reported_n, parse_n)

# ── Resolve consumer SD ────────────────────────────────────────────────────────
# Some sources report SD directly (d15N_sd); others report SE (d15N_se) with a
# sample size (reported_n). When only SE and n are available we recover SD via
# SD = SE * sqrt(n). If neither is available the row gets NA and only the
# analytical mean (not the SD or MC) will be computed for that row.
dat$sd_resolved <- with(dat, {
  sd_v <- suppressWarnings(as.numeric(d15N_sd))
  se_v <- suppressWarnings(as.numeric(d15N_se))
  ifelse(!is.na(sd_v), sd_v,
    ifelse(!is.na(se_v) & !is.na(n_numeric), se_v * sqrt(n_numeric), NA_real_))
})

# ── Lambda: trophic level of the baseline organism ────────────────────────────
# TL = lambda + (d15N_consumer - d15N_baseline) / TDF
# lambda is 1 for basal resources (plants, detritus) and 2 for primary consumers
# (invertebrates used as the reference). Rows with an uncertain base_type get
# lambda = NA and TL cannot be computed.
dat$lambda <- sapply(dat$base_type, function(bt) {
  bt <- tolower(trimws(as.character(bt)))
  if (grepl("basal", bt))   return(1.0)
  if (grepl("primary", bt)) return(2.0)
  NA_real_
})

# ── Effective baseline mu_b ────────────────────────────────────────────────────
# mu_b is the d15N value of the baseline organism used in the TL formula.
# Two cases:
#   source_baseline_corrected = "yes"  → the source already subtracted the
#     baseline from d15N before reporting, so d15N = consumer - baseline and
#     mu_b = 0 (no further subtraction needed). d15N_base is "N/A" for these rows.
#   source_baseline_corrected = "no" / "unknown"  → use d15N_base as reported.
# Guard !is.na() before the string compare: trimws(NA) == "yes" returns NA, not FALSE.
dat$mu_b_eff <- with(dat, ifelse(
  !is.na(source_baseline_corrected) & trimws(source_baseline_corrected) == "yes",
  0,
  suppressWarnings(as.numeric(d15N_base))
))

# ── Core helper: one TL estimate ───────────────────────────────────────────────
# Returns named vector (tl_mean_mc, tl_sd_mc, tl_mean_analyt, tl_sd_analyt).
# Analytical mean requires mu_c, mu_b, lambda; MC additionally requires sd_c.
# Any missing required input → NA for that output.
tl_row <- function(mu_c, sd_c, mu_b, lambda, sd_b = SD_B, N = 1e5) {
  
  # Define cases where TL cannot be estimated
  NA_out <- c(tl_mean_mc = NA_real_, tl_sd_mc = NA_real_,
              tl_mean_analyt = NA_real_, tl_sd_analyt = NA_real_)
  
  if (any(is.na(c(mu_c, mu_b, lambda)))) return(NA_out)

  # Analytical mean: 2nd-order bias correction, independent of sd_c
  # This can be used even if sd_c is not given
  g            <- (mu_c - mu_b) / MU_D
  cv_D         <- SD_D / MU_D
  tl_mean_analy <- lambda + g * (1 + cv_D^2)

  if (is.na(sd_c)) {
    return(c(tl_mean_mc    = NA_real_,
             tl_sd_mc      = NA_real_,
             tl_mean_analyt = tl_mean_analy,
             tl_sd_analyt  = NA_real_))
  }
  
  # If we have all of the elements, we can calculate the full TL properties
  r <- trophic_level(mu_c = mu_c, sd_c = sd_c,
                     mu_b = mu_b, sd_b = sd_b,
                     mu_D = MU_D, sd_D = SD_D,
                     lambda = lambda, N = N)
  c(tl_mean_mc    = r$mean,
    tl_sd_mc      = r$sd,
    tl_mean_analyt = r$delta_mean,
    tl_sd_analyt  = r$delta_sd)
}

# ── Process Individual rows ────────────────────────────────────────────────────
# Individual measurements are grouped by (source_file, species). Within each
# group we compute the mean and SD of d15N directly from the raw values, then
# pass those summary statistics into tl_row as a single TL estimate.
# A group with only one individual gets sd_c = NA (can't estimate spread from
# n = 1), so only the analytical mean is returned for that group.
ind_dat <- subset(dat, measurement_level == "Individual")

ind_rows <- lapply(split(ind_dat, list(ind_dat$source_file, ind_dat$species),
                         drop = TRUE), function(grp) {
  d15N_vals <- suppressWarnings(as.numeric(grp$d15N))
  valid     <- !is.na(d15N_vals)
  if (sum(valid) == 0) return(NULL)

  mu_c  <- mean(d15N_vals[valid])
  sd_c  <- if (sum(valid) > 1) sd(d15N_vals[valid]) else NA_real_
  n_obs <- sum(valid)

  # d15N_base is expected to be constant within a source+species group
  # (one baseline value per study). Take the first non-NA occurrence.
  # lambda likewise comes from base_type, which should be consistent within group.
  mu_b <- grp$mu_b_eff[!is.na(grp$mu_b_eff)][1]
  lam  <- grp$lambda[!is.na(grp$lambda)][1]

  tl <- tl_row(mu_c = mu_c, sd_c = sd_c, mu_b = mu_b, lambda = lam, sd_b = SD_B)

  data.frame(
    source_file               = grp$source_file[1],
    species                   = grp$species[1],
    measurement_level         = "Individual",
    d15N                      = mu_c,
    d15N_sd                   = sd_c,
    d15N_base                 = grp$d15N_base[1],
    base_type                 = grp$base_type[1],
    source_baseline_corrected = grp$source_baseline_corrected[1],
    lambda                    = lam,
    reported_n                = n_obs,
    tl_mean_mc                = tl["tl_mean_mc"],
    tl_sd_mc                  = tl["tl_sd_mc"],
    tl_mean_analyt            = tl["tl_mean_analyt"],
    tl_sd_analyt              = tl["tl_sd_analyt"],
    stringsAsFactors = FALSE, row.names = NULL
  )
})
ind_out <- do.call(rbind, ind_rows)

# ── Process Site mean and Study mean rows ──────────────────────────────────────
# Unlike Individual rows, these rows already carry summary statistics (mean ±
# SD or SE). Each row is passed directly to tl_row without further aggregation,
# using the site- or study-specific d15N, baseline, and lambda.
#
# sd_c comes from sd_resolved (SD preferred; SE * sqrt(n) as fallback).
# Rows without any spread information get tl_sd and tl_mc = NA but still
# receive an analytical mean.
#
# mapply applies tl_row element-wise across all rows. It returns a 4 x n
# matrix (rows = output names, columns = input rows), which we then unpack
# into individual columns below. N is passed via MoreArgs so it is not
# recycled as a per-row argument.
nonind_dat <- subset(dat, measurement_level != "Individual")

tl_mat <- mapply(tl_row,
  mu_c   = suppressWarnings(as.numeric(nonind_dat$d15N)),
  sd_c   = nonind_dat$sd_resolved,
  mu_b   = nonind_dat$mu_b_eff,
  lambda = nonind_dat$lambda,
  MoreArgs = list(sd_b = SD_B, N = 1e5)
)

nonind_out <- data.frame(
  source_file               = nonind_dat$source_file,
  species                   = nonind_dat$species,
  measurement_level         = nonind_dat$measurement_level,
  d15N                      = suppressWarnings(as.numeric(nonind_dat$d15N)),
  d15N_sd                   = nonind_dat$sd_resolved,
  d15N_base                 = nonind_dat$d15N_base,
  base_type                 = nonind_dat$base_type,
  source_baseline_corrected = nonind_dat$source_baseline_corrected,
  reported_n                = nonind_dat$n_numeric,
  lambda                    = nonind_dat$lambda,
  tl_mean_mc                = as.numeric(tl_mat["tl_mean_mc", ]),
  tl_sd_mc                  = as.numeric(tl_mat["tl_sd_mc", ]),
  tl_mean_analyt            = as.numeric(tl_mat["tl_mean_analyt", ]),
  tl_sd_analyt              = as.numeric(tl_mat["tl_sd_analyt", ]),
  stringsAsFactors = FALSE, row.names = NULL
)

# ── Combine and export ─────────────────────────────────────────────────────────
out <- rbind(ind_out, nonind_out)
out <- out[order(out$source_file, out$species, out$measurement_level), ]

write.csv(out, "data/potapov_data_trophicest.csv", row.names = FALSE)
cat(sprintf("Written %d rows to data/potapov_data_trophicest.csv\n", nrow(out)))

# ── Quick diagnostic ───────────────────────────────────────────────────────────
n_mc      <- sum(!is.na(out$tl_mean_mc))
n_analyt  <- sum(!is.na(out$tl_mean_analyt))
n_neither <- sum(is.na(out$tl_mean_analyt))
cat(sprintf("  MC computed:         %d rows\n", n_mc))
cat(sprintf("  Analytical only:     %d rows\n", n_analyt - n_mc))
cat(sprintf("  TL not computable:   %d rows\n", n_neither))

# ── Gut-check plots ────────────────────────────────────────────────────────────
# Use MC mean where available, fall back to analytical mean
plot_dat <- out[!is.na(out$tl_mean_analyt), ]
plot_dat$tl_best <- ifelse(!is.na(plot_dat$tl_mean_mc),
                           plot_dat$tl_mean_mc,
                           plot_dat$tl_mean_analyt)
plot_dat$has_mc <- !is.na(plot_dat$tl_mean_mc)

col_map <- c("Individual" = "#E69F00", "Site mean" = "#56B4E9", "Study mean" = "#009E73")
pcols   <- col_map[plot_dat$measurement_level]

par(mfrow = c(2, 2))

# Baseline-shifted d15N: subtract each row's own d15N_base so all systems
# share a common zero point in d15N space. For already-corrected rows
# (source_baseline_corrected = "yes") mu_b_plot = 0, so d15N is unchanged.
plot_dat$mu_b_plot <- ifelse(
  !is.na(plot_dat$source_baseline_corrected) &
    trimws(plot_dat$source_baseline_corrected) == "yes",
  0,
  suppressWarnings(as.numeric(plot_dat$d15N_base))
)
plot_dat$d15N_shifted <- plot_dat$d15N - plot_dat$mu_b_plot

# Panel 1 (top-left): raw d15N vs estimated TL
plot(plot_dat$d15N, plot_dat$tl_best,
     pch  = ifelse(plot_dat$has_mc, 16, 1),
     col  = pcols,
     xlab = expression(delta^{15}*N ~ "(raw)"),
     ylab = "Estimated TL",
     main = "Raw d15N vs TL")
legend("topleft",
       legend = c(names(col_map), "MC", "Analyt. only"),
       col    = c(col_map, "black", "black"),
       pch    = c(15, 15, 15, 16, 1),
       pt.cex = c(1.2, 1.2, 1.2, 1, 1),
       cex    = 0.7, bty = "n")

# Panel 2 (top-right): baseline-shifted d15N vs estimated TL.
# Reference lines show expected TL = lambda + x/MU_D for lambda = 1 and 2.
norm_ok <- !is.na(plot_dat$d15N_shifted)
plot(plot_dat$d15N_shifted[norm_ok], plot_dat$tl_best[norm_ok],
     pch  = ifelse(plot_dat$has_mc[norm_ok], 16, 1),
     col  = pcols[norm_ok],
     xlab = expression(delta^{15}*N - delta^{15}*N[base]),
     ylab = "Estimated TL",
     main = "Baseline-shifted d15N vs TL")
abline(a = 1, b = 1 / MU_D, lty = 2, col = "grey40")   # lambda = 1
abline(a = 2, b = 1 / MU_D, lty = 3, col = "grey40")   # lambda = 2
legend("topleft", legend = c("lambda=1", "lambda=2"),
       lty = c(2, 3), col = "grey40", cex = 0.75, bty = "n")

# Rows where both MC and analytical estimates exist (used for panels 3 & 4)
both <- out[!is.na(out$tl_mean_mc) & !is.na(out$tl_mean_analyt) &
            !is.na(out$tl_sd_mc)   & !is.na(out$tl_sd_analyt), ]

# Panel 3 (bottom-left): analytical vs MC mean
lims_mean <- range(c(both$tl_mean_mc, both$tl_mean_analyt), na.rm = TRUE)
plot(both$tl_mean_analyt, both$tl_mean_mc,
     pch  = 16, col = col_map[both$measurement_level],
     xlim = lims_mean, ylim = lims_mean,
     xlab = "Analytical mean TL",
     ylab = "MC mean TL",
     main = "Mean: analytical vs MC")
abline(0, 1, lty = 2)

# Panel 4 (bottom-right): analytical vs MC SD
lims_sd <- range(c(both$tl_sd_mc, both$tl_sd_analyt), na.rm = TRUE)
plot(both$tl_sd_analyt, both$tl_sd_mc,
     pch  = 16, col = col_map[both$measurement_level],
     xlim = lims_sd, ylim = lims_sd,
     xlab = "Analytical SD of TL",
     ylab = "MC SD of TL",
     main = "SD: analytical vs MC")
abline(0, 1, lty = 2)

par(mfrow = c(1, 1))



plot(both$tl_mean_mc,both$tl_sd_mc,pch=16,log="xy")

mean(both$tl_sd_mc)