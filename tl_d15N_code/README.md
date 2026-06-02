# 2026_DelongNitro — Trophic Level Estimation from δ¹⁵N

Estimates consumer trophic levels (TL) from stable nitrogen isotope data (δ¹⁵N) compiled from the Potapov et al. literature corpus. Each estimate is produced both by Monte Carlo simulation (propagating uncertainty through all three stochastic terms in the TL equation) and by closed-form delta-method approximations, allowing direct comparison of the two approaches.

---

## Repository layout

```
2026_DelongNitro/
├── data/
│   ├── extracted_data2_audited - cleaned data.csv   # primary input
│   ├── potapov_data_trophicest.csv                  # pipeline output
├── math/
│   └── Taylor_expansion_elements.nb                 # Mathematica derivation notebook
├── scripts/
│   ├── tl_est_potapov.R                             # main analysis pipeline
│   └── tl_estimate_examplerun.R                     # standalone usage example
└── src/
    └── tl_estimation.R                              # core trophic_level() function
```

---

## Model

Trophic level is estimated from:

```
TL = λ + (X_c − X_b) / D
```

where:

| Symbol | Meaning | Distribution |
|--------|---------|--------------|
| X_c | Consumer δ¹⁵N | Normal(μ_c, σ_c) |
| X_b | Baseline δ¹⁵N | Normal(μ_b, σ_b) |
| D | Trophic discrimination factor (TDF) | LogNormal moment-matched to (μ_D, σ_D) |
| λ | Trophic level of the baseline organism | 1 (basal resource) or 2 (primary consumer) |

The TDF is sampled from a log-normal rather than a normal distribution to guarantee D > 0 and avoid the extreme-TL outliers that arise from a truncated normal with small D values. At typical CV values (σ_D / μ_D ≈ 0.3) the log-normal and normal are nearly indistinguishable, so MC and delta-method results remain directly comparable.

### Delta-method analytical estimates

In addition to the Monte Carlo distribution, closed-form approximations are derived via a Taylor expansion of the TL function around the parameter means. Define the ratio

$$g = \frac{\mu_c - \mu_b}{\mu_D}$$

and the coefficient of variation of the TDF

$$\mathrm{CV}_D = \frac{\sigma_D}{\mu_D}.$$

**Mean (2nd-order bias correction):**

$$\overline{TL} = \lambda + g\!\left(1 + \mathrm{CV}_D^2\right)$$

The extra $g \cdot \mathrm{CV}_D^2$ term corrects for the non-linearity introduced by dividing by the uncertain quantity $D$; it vanishes when $\sigma_D = 0$.

**Standard deviation (1st-order):**

$$\mathrm{SD}(TL) = \sqrt{\frac{\sigma_c^2 + \sigma_b^2 + g^2\,\sigma_D^2}{\mu_D^2}}$$

Each source of uncertainty contributes additively to the variance of TL under the assumption that $X_c$, $X_b$, and $D$ are independent. The $\sigma_b$ term uses the globally set `SD_B` parameter. The partial derivatives that generate these expressions are verified symbolically in `math/Taylor_expansion_elements.nb`.

**When `tl_mean_analyt` substitutes for `tl_mean_mc`:** The Taylor-expanded mean depends only on μ_c, μ_b, λ, μ_D, and σ_D — not σ_c — so it is computed for every row regardless of whether a consumer SD is available. Rows that lack σ_c receive `tl_mean_mc = NA` (Monte Carlo simulation requires a distribution for $X_c$) but still carry a valid `tl_mean_analyt`. For those rows `tl_mean_analyt` is the sole point estimate of mean TL. All SD estimates (`tl_sd_mc` and `tl_sd_analyt`) require σ_c and remain NA when it is absent.

---

## Data files

### `data/extracted_data2_audited - cleaned data.csv` — primary input

Each row is one δ¹⁵N observation extracted from the primary literature.

| Column | Description |
|--------|-------------|
| `source_file` | Filename of the originating source (maps to entries in `orig_data_files/`). |
| `species` | Consumer species name as reported in the source. |
| `measurement_level` | Granularity of the reported value: `Individual` (single measurement), `Site mean` (mean across individuals at one site), or `Study mean` (mean across an entire study). |
| `d15N` | Consumer δ¹⁵N value (‰). For `Individual` rows this is a single measurement; for summary rows it is the reported mean. |
| `d15N_sd` | Standard deviation of δ¹⁵N as reported by the source, if given. |
| `d15N_se` | Standard error of δ¹⁵N as reported by the source, if given. SD is preferred; SE is converted to SD via SD = SE × √n when only SE and n are available. |
| `d15N_base` | δ¹⁵N of the baseline organism used by the source (‰). `N/A` for rows where the baseline correction was already applied by the original authors. |
| `source_baseline_corrected` | `yes` if the source already subtracted the baseline before reporting δ¹⁵N (so μ_b = 0 is used internally); `no` or `unknown` otherwise. |
| `base_type` | Type of baseline organism: `basal resource` (sets λ = 1) or `primary consumers` (sets λ = 2). Rows with other or ambiguous strings receive λ = NA and cannot be assigned a TL. |
| `reported_n` | Sample size as reported. May be an integer, a decimal, or a range string (e.g. `3-5`); ranges are converted to their midpoint. |
| `notes` | Free-text notes recorded during data extraction, describing the provenance of each value. |
| `sample_context` | Additional contextual information about the sample (habitat, tissue type, etc.) when recorded. |
| `site_no` | Site identifier within a multi-site study, where applicable. |
| `site_name` | Name of the sampling site, where applicable. |
| `value_type` | Describes the nature of the reported value when the source used non-standard summary statistics. |
| `reported_overall_mean` | Overall study-level mean δ¹⁵N reported by the source (used for cross-checking; not used in TL computation). |
| `reported_overall_sd` | Overall study-level SD reported by the source (used for cross-checking only). |
| `reported_n_sites` | Number of sites pooled in a study-level summary, where reported. |
| `checked_by` | Initials of the auditor who verified the extracted values against the source. |
| `check_notes` | Free-text notes from the audit, documenting any corrections made during review. |

### `data/potapov_data_trophicest.csv` — pipeline output

One row per unique (source × species × measurement_level) group. For `Individual`-level data, multiple raw measurements are first aggregated to their group mean and SD before TL estimation; `Site mean` and `Study mean` rows are passed through directly.

| Column | Description |
|--------|-------------|
| `source_file` | As in the input. |
| `species` | As in the input. |
| `measurement_level` | `Individual`, `Site mean`, or `Study mean`. |
| `d15N` | Consumer δ¹⁵N mean used for TL estimation (group mean for Individual rows; reported mean for summary rows). |
| `d15N_sd` | Consumer δ¹⁵N SD used for TL estimation (σ_c). For Individual rows this is computed directly from the raw measurements; for Site/Study mean rows it is the resolved SD from the input (raw `d15N_sd` preferred; `d15N_se × √n` as fallback). NA when unavailable. |
| `d15N_base` | Baseline δ¹⁵N (μ_b). Carried from input; 0 for pre-corrected rows. |
| `base_type` | As in the input. |
| `source_baseline_corrected` | As in the input. |
| `lambda` | Trophic level assigned to the baseline organism (1 or 2). |
| `reported_n` | Effective sample size (count of valid Individual measurements, or reported n for summary rows). |
| `tl_mean_mc` | MC estimate of mean TL. NA when σ_c is unavailable. |
| `tl_sd_mc` | MC estimate of the standard deviation of TL. NA when σ_c is unavailable. |
| `tl_mean_analyt` | Delta-method estimate of mean TL (2nd-order bias correction). Computed even when σ_c is absent because it requires only μ_c, μ_b, λ, μ_D, and σ_D — not σ_c. |
| `tl_sd_analyt` | Delta-method estimate of the SD of TL (1st-order). NA when σ_c is unavailable. |

---

## Source files

### `src/tl_estimation.R` — `trophic_level()`

Core function. Takes summary statistics for one consumer and returns a named list with MC and delta-method summaries.

**Signature:**
```r
trophic_level(mu_c, sd_c, mu_b, sd_b, mu_D, sd_D, lambda,
              N = 1e5, seed = NULL)
```

**Arguments:**

| Argument | Meaning |
|----------|---------|
| `mu_c`, `sd_c` | Mean and SD of consumer δ¹⁵N (‰). |
| `mu_b`, `sd_b` | Mean and SD of baseline δ¹⁵N (‰). Set `sd_b = 0` for a fixed baseline. |
| `mu_D`, `sd_D` | Mean and SD of the trophic discrimination factor on the natural scale. Defaults in the pipeline: μ_D = 3.40, σ_D = 1.00 (Post 2002). |
| `lambda` | Trophic level of the baseline organism (1 or 2). |
| `N` | Number of Monte Carlo draws (default 10⁵). |
| `seed` | Optional RNG seed for reproducibility. |

**Returns** a named list:

| Element | Meaning |
|---------|---------|
| `mean`, `sd`, `median` | MC mean, SD, and median of TL. |
| `q025`, `q975` | MC 2.5th and 97.5th percentiles (95% interval). |
| `delta_mean` | Delta-method mean with 2nd-order bias correction: λ + g(1 + CV_D²), where g = (μ_c − μ_b)/μ_D and CV_D = σ_D/μ_D. |
| `delta_sd` | Delta-method SD (1st-order): √[(σ_c² + σ_b² + g²σ_D²) / μ_D²]. |
| `delta_sd_O2` | Delta-method SD (2nd-order). |
| `cv_D` | σ_D / μ_D (diagnostic for how closely log-normal and normal approximations agree). |
| `samples` | Raw vector of N TL draws. |
| `n` | Number of MC draws used. |

---

### `scripts/tl_est_potapov.R` — main analysis pipeline

Reads the audited input CSV, estimates TL for every species × source × measurement-level combination, and writes `data/potapov_data_trophicest.csv`.

**Global parameters** (set at the top of the script):

| Variable | Default | Meaning |
|----------|---------|---------|
| `MU_D` | 3.40 | Mean TDF (Post 2002). |
| `SD_D` | 1.00 | SD of TDF (Post 2002). |
| `SD_B` | 1.0 | Baseline δ¹⁵N SD applied uniformly to all rows (σ_b). Not measured from data; represents assumed baseline measurement uncertainty. Change this value to propagate different baseline uncertainty assumptions through the MC. |

**Pipeline steps:**

1. **Load** — reads the cleaned CSV.
2. **Parse `reported_n`** — handles integer, decimal, and range strings (e.g. `"3-5"` → 4).
3. **Resolve σ_c** (`sd_resolved`) — uses `d15N_sd` directly when available; reconstructs from `d15N_se × √n` otherwise. Rows with neither receive σ_c = NA.
4. **Assign λ** — `basal resource` → λ = 1; `primary consumers` → λ = 2; ambiguous → λ = NA.
5. **Compute μ_b** — `source_baseline_corrected = "yes"` rows use μ_b = 0; all others use the reported `d15N_base`.
6. **`tl_row()` helper** — wraps `trophic_level()` with the global TDF and baseline parameters. Returns a named vector of four estimates (MC mean/SD, analytical mean/SD). Rows missing μ_c, μ_b, or λ return all NA; rows missing σ_c return MC estimates of NA but still compute the analytical mean.
7. **Individual rows** — raw measurements are grouped by (source × species); group mean and SD are computed and passed to `tl_row()`. Groups of n = 1 cannot estimate σ_c and receive MC = NA.
8. **Site mean / Study mean rows** — passed directly to `tl_row()` via `mapply`, using `sd_resolved` as σ_c.
9. **Export and diagnostics** — combined output written to CSV; row counts for MC-computed, analytical-only, and uncomputable rows are printed.
10. **Gut-check plots** — four panels in a 2×2 grid: (i) raw δ¹⁵N vs TL; (ii) baseline-shifted δ¹⁵N vs TL with theoretical reference lines for λ = 1 and λ = 2; (iii) analytical vs MC mean; (iv) analytical vs MC SD. A fifth standalone plot follows: MC mean TL vs MC SD of TL on log-log axes.

---

### `scripts/tl_estimate_examplerun.R` — standalone example

Demonstrates direct use of `trophic_level()` for a single consumer with known summary statistics. Shows how to print the MC/delta-method summary table and plot the TL posterior histogram.

---

## `math/Taylor_expansion_elements.nb` — delta method derivation

A Mathematica notebook (Wolfram 14.3) that symbolically derives the partial derivatives of the TL estimator function f(μ_c, μ_b, μ_D) = (μ_c − μ_b) / μ_D needed for the Taylor expansion used in the delta method.

Computed derivatives and their roles:

| Derivative | Value | Role |
|------------|-------|------|
| ∂f/∂μ_c | 1/μ_D | 1st-order variance term for σ_c |
| ∂f/∂μ_b | −1/μ_D | 1st-order variance term for σ_b |
| ∂f/∂μ_D | −(μ_c − μ_b)/μ_D² | 1st-order variance term for σ_D |
| ∂²f/∂μ_c∂μ_D = ∂²f/∂μ_D∂μ_c | −1/μ_D² | 2nd-order bias correction for mean |
| ∂²f/∂μ_b∂μ_D = ∂²f/∂μ_D∂μ_b | 1/μ_D² | 2nd-order bias correction for mean |
| ∂²f/∂μ_D² | 2(μ_c − μ_b)/μ_D³ | 2nd-order bias correction for mean |
| ∂³f/∂μ_D²∂μ_c | 2/μ_D³ | 2nd-order variance correction |
| ∂³f/∂μ_D²∂μ_b | −2/μ_D³ | 2nd-order variance correction |

These feed into the closed-form expressions for `delta_mean`, `delta_sd`, and `delta_sd_O2` implemented in `src/tl_estimation.R`.

---

## Running the pipeline

```r
# From the project root:
setwd("/path/to/2026_DelongNitro")
source("scripts/tl_est_potapov.R")
```

Output is written to `data/potapov_data_trophicest.csv`. To change the baseline uncertainty assumption, edit `SD_B` at the top of `tl_est_potapov.R` before sourcing.
