# classydms: parametric synthetic GC-DMS data generation
# Estimates peak distributions from real data (label-agnostic) and generates
# synthetic images statistically matched to the real cohort.

#' Estimate peak parameter distributions from real GC-DMS samples
#'
#' Pools all samples (cases and controls together; no labels used) and
#' extracts empirical distributions of: number of peaks per sample, peak
#' locations (as fractions of image dimensions), peak widths (sigma_RT,
#' sigma_CV) measured at `frac_height` height and converted to Gaussian
#' sigmas, peak intensities, and the background noise. Widths are
#' fitted to log-normal distributions.
#'
#' **Peaks** are the local maxima found by [pick_peak_centers()]:
#' non-maximum suppression within `min_sep_rt` rows and `min_sep_cv`
#' columns, strongest `top_k` kept. `peak_detection = "greedy"` restores
#' the pre-0.1.0 detector, which also accepted non-maximum pixels on the
#' flanks of broad peaks.
#'
#' **Widths** are interpolated `frac_height` crossings either side of the
#' apex ([peak_width_at()]), searched up to `max_radius_rt` rows and
#' `max_radius_cv` columns, and converted to a Gaussian sigma for that
#' height (`width / (2 sqrt(2 log(1 / frac_height)))`). A peak with no
#' crossing on an axis (search radius or image edge reached, or the
#' profile rises into a taller peak) gets `NA` on that axis; it stays in
#' the per-peak vectors, and catalog building and the generators skip
#' its widths. The verbose output reports the NA rate. If
#' `Z_pretrim_list` is provided (pre-dust-threshold matrices), widths are
#' measured on it, so flanks the dust threshold zeroed out still count.
#'
#' **Noise** is measured on the background: every pixel outside 1.5x
#' each peak's width either side of its apex (the search radius when the
#' width is `NA`). After baseline clipping and the dust floor most of it
#' is exactly zero, so `noise` records the share of background pixels
#' that are non-zero (`p_nonzero`) and the quantiles of the non-zero
#' values (`quantiles` at `probs`), in the units of `Z_list`. Estimate on
#' the matrices the generators should resemble before normalization
#' (floored, unnormalized).
#'
#' @param Z_list List of trimmed intensity matrices (real data), in the
#'   units synthetic images should have before normalization (floored,
#'   unnormalized; see Details on noise).
#' @param time_axes,cv_axes Optional per-sample RT (seconds) and CV (volts)
#'   axes; supplied by `grid` when given.
#' @param Z_pretrim_list Optional list of pre-dust-threshold matrices.
#' @param top_k Maximum peaks to detect per sample (default 150).
#' @param frac_height Fraction of peak height defining the width (default 0.25;
#'   0.5 corresponds to FWHM).
#' @param min_sep_rt,min_sep_cv Minimum pixel separation between peaks.
#' @param grid Optional [dms_grid()] every matrix in `Z_list` was
#'   resampled onto ([resample_to_grid()]). Supplies `time_axes` /
#'   `cv_axes` for every sample, requires each matrix to be exactly
#'   `grid$H x grid$W`, and is recorded on the result so catalogs and
#'   generators place peaks from seconds / volts through it.
#' @param max_radius_rt,max_radius_cv Furthest a half-height crossing is
#'   searched for either side of the apex (default 30 rows, 10 columns;
#'   real GC-DMS peaks are about sigma 8 rows, FWHM 19).
#' @param peak_detection `"nms"` (default) or `"greedy"` (pre-0.1.0
#'   behaviour, for reproducing old peak tables only); see
#'   [pick_peak_centers()].
#' @param verbose Whether to print diagnostic messages (default TRUE).
#' @return A list of fitted distributions and raw observation vectors,
#'   suitable for passing to [generate_one_synthetic()] or
#'   [generate_synthetic_dataset()]. Fields `rt_loc_raw`, `cv_loc_raw`,
#'   `sigma_rt_raw`, `sigma_cv_raw`, and `intensity_raw` are parallel
#'   per-peak vectors; `sample_idx_raw` gives the 1-based index of the
#'   source sample for each peak (parallel to the other `*_raw` vectors),
#'   and `sample_names` is `names(Z_list)` for lookup. `data_dims` is an
#'   `n_samples x 2` matrix (`rows`, `cols`) of each sample's matrix
#'   dims, which the generators use to place fraction positions on a
#'   centre-padded canvas. These enable
#'   per-sample analyses (e.g. sample-level shift/clustering) without
#'   changing existing callers. `sigma_rt_raw` / `sigma_cv_raw` may be
#'   `NA` (width not measurable). `noise` is a list with `model =
#'   "zero_inflated"`, `p_nonzero`, `probs`, `quantiles`, `n_background`,
#'   `n_nonzero`, and the legacy `mean` / `sd` of the non-zero
#'   background values.
#' @export
estimate_peak_params <- function(Z_list,
                                  Z_pretrim_list = NULL,
                                  time_axes = NULL,
                                  cv_axes   = NULL,
                                  top_k = 150,
                                  frac_height = 0.25,
                                  min_sep_rt = 8,
                                  min_sep_cv = 2,
                                  grid = NULL,
                                  max_radius_rt = 30L,
                                  max_radius_cv = 10L,
                                  peak_detection = c("nms", "greedy"),
                                  verbose = TRUE) {
  peak_detection <- match.arg(peak_detection)
  stopifnot(length(Z_list) > 0)
  if (!is.null(grid)) {
    stopifnot(inherits(grid, "dms_grid"))
    bad <- which(vapply(Z_list, function(Z)
      NROW(Z) != grid$H || NCOL(Z) != grid$W, logical(1)))
    if (length(bad))
      stop("estimate_peak_params: Z_list[[", bad[1], "]] is ",
           NROW(Z_list[[bad[1]]]), "x", NCOL(Z_list[[bad[1]]]),
           " but grid is ", grid$H, "x", grid$W,
           ". Resample samples with resample_to_grid() first.")
    time_axes <- rep(list(grid$time), length(Z_list))
    cv_axes   <- rep(list(grid$cv),   length(Z_list))
  }
  use_pretrim <- !is.null(Z_pretrim_list) &&
    length(Z_pretrim_list) == length(Z_list)

  # Physical-units path: when time/cv axes are supplied, we ALSO store
  # peak positions as RT seconds and CV volts alongside the fraction
  # coordinates. This is essential for cross-sample alignment when
  # samples have different truncation lengths or non-uniform sampling
  # rates — same physical time maps to the same numerical value across
  # every sample regardless of row index.
  use_physical <- !is.null(time_axes) && !is.null(cv_axes)
  if (use_physical) {
    stopifnot(length(time_axes) == length(Z_list),
              length(cv_axes)   == length(Z_list))
    for (i in seq_along(Z_list)) {
      if (length(time_axes[[i]]) < nrow(Z_list[[i]])) {
        stop("time_axes[[", i, "]] has ", length(time_axes[[i]]),
             " entries but Z_list[[", i, "]] has ", nrow(Z_list[[i]]),
             " rows. Axes must be at least as long as their matrices.")
      }
      if (length(cv_axes[[i]]) < ncol(Z_list[[i]])) {
        stop("cv_axes[[", i, "]] has ", length(cv_axes[[i]]),
             " entries but Z_list[[", i, "]] has ", ncol(Z_list[[i]]),
             " columns.")
      }
    }
  }

  all_rt_loc <- list(); all_cv_loc <- list()
  all_rt_seconds <- list(); all_cv_volts <- list()
  all_sigma_rt <- list(); all_sigma_cv <- list()
  all_intensity <- list(); all_n_peaks <- integer(0)
  all_sample_idx <- list()
  all_noise_mean <- c(); all_noise_sd <- c()
  bg_values <- list(); n_bg_total <- 0
  n_width_na_rt <- 0L; n_width_na_cv <- 0L

  for (i in seq_along(Z_list)) {
    Z <- as.matrix(Z_list[[i]]); storage.mode(Z) <- "numeric"
    R <- nrow(Z); C <- ncol(Z)
    eps_i <- robust_eps(Z)
    if (use_pretrim) {
      Z_width <- as.matrix(Z_pretrim_list[[i]])
      storage.mode(Z_width) <- "numeric"
      Rw <- min(nrow(Z_width), R); Cw <- min(ncol(Z_width), C)
      Z_width <- Z_width[seq_len(Rw), seq_len(Cw), drop = FALSE]
    } else {
      Z_width <- Z
    }
    if (verbose && i == 1) {
      zpos <- Z[Z > 0]
      message("  [estimate_peak_params] sample 1: dim=", R, "x", C,
              ", eps=", signif(eps_i, 3),
              ", n_positive=", length(zpos),
              ", Q95=", signif(stats::quantile(zpos, 0.95), 3),
              ", max=", signif(max(zpos), 3),
              ", using_pretrim=", use_pretrim)
    }
    centers <- pick_peak_centers(Z, top_k = top_k, eps = eps_i,
                                  min_sep_rt = min_sep_rt,
                                  min_sep_cv = min_sep_cv,
                                  method = peak_detection)
    # Apexes must be positive in Z (pick_peak_centers only returns pixels
    # above eps >= 0, but keep the guard for eps = 0 on all-zero input).
    centers <- centers[Z[centers] > 0, , drop = FALSE]
    n_c <- nrow(centers)
    all_n_peaks <- c(all_n_peaks, n_c)
    w_rt <- w_cv <- rep(NA_real_, n_c)
    for (j in seq_len(n_c)) {
      r0 <- centers[j, 1]; c0 <- centers[j, 2]
      # Measure on the pre-dust-threshold matrix when given (flanks
      # intact); its apex is the same pixel.
      Zw <- if (r0 <= nrow(Z_width) && c0 <= ncol(Z_width)) Z_width else Z
      w <- peak_width_at(Zw, r0, c0, frac_height = frac_height, eps = 0,
                         max_radius_rt = max_radius_rt,
                         max_radius_cv = max_radius_cv)
      w_rt[j] <- w[["rt"]]; w_cv[j] <- w[["cv"]]
    }
    n_width_na_rt <- n_width_na_rt + sum(is.na(w_rt))
    n_width_na_cv <- n_width_na_cv + sum(is.na(w_cv))
    if (n_c > 0) {
      all_rt_loc[[i]]     <- centers[, 1] / R
      all_cv_loc[[i]]     <- centers[, 2] / C
      all_sigma_rt[[i]]   <- .width_to_sigma(w_rt, frac_height)
      all_sigma_cv[[i]]   <- .width_to_sigma(w_cv, frac_height)
      all_intensity[[i]]  <- Z[centers]
      all_sample_idx[[i]] <- rep(i, n_c)
      if (use_physical) {
        all_rt_seconds[[i]] <- time_axes[[i]][centers[, 1]]
        all_cv_volts[[i]]   <- cv_axes[[i]][centers[, 2]]
      }
    }
    # Background noise. Mask each detected peak out to 1.5x its measured
    # width either side (~3.5 sigma, where a Gaussian is 0.2% of its
    # apex), or the full search radius when the width is NA (ridges,
    # peaks merged with a neighbour). What is left is background. After
    # baseline clipping and the dust floor most background pixels are
    # exactly zero, so the noise is described by the share of background
    # pixels that are non-zero and the distribution of the non-zero
    # values, in the units of Z_list (the generators add it before
    # normalization).
    peak_mask <- matrix(FALSE, nrow = R, ncol = C)
    half_rt <- ifelse(is.na(w_rt), max_radius_rt, ceiling(1.5 * w_rt))
    half_cv <- ifelse(is.na(w_cv), max_radius_cv, ceiling(1.5 * w_cv))
    for (j in seq_len(n_c)) {
      r0 <- centers[j, 1]; c0 <- centers[j, 2]
      peak_mask[max(1L, r0 - half_rt[j]):min(R, r0 + half_rt[j]),
                max(1L, c0 - half_cv[j]):min(C, c0 + half_cv[j])] <- TRUE
    }
    bg_all <- Z[!peak_mask & is.finite(Z)]
    n_bg_total <- n_bg_total + length(bg_all)
    bg <- bg_all[bg_all > 0]
    bg_values[[i]] <- bg
    if (length(bg) > 50) {
      all_noise_mean <- c(all_noise_mean, mean(bg))
      all_noise_sd <- c(all_noise_sd, stats::sd(bg))
    }
  }
  all_rt_loc     <- unlist(all_rt_loc,     use.names = FALSE)
  all_cv_loc     <- unlist(all_cv_loc,     use.names = FALSE)
  all_rt_seconds <- unlist(all_rt_seconds, use.names = FALSE)
  all_cv_volts   <- unlist(all_cv_volts,   use.names = FALSE)
  all_sigma_rt   <- unlist(all_sigma_rt,   use.names = FALSE)
  all_sigma_cv   <- unlist(all_sigma_cv,   use.names = FALSE)
  all_intensity  <- unlist(all_intensity,  use.names = FALSE)
  all_sample_idx <- unlist(all_sample_idx, use.names = FALSE)
  bg_values      <- unlist(bg_values,      use.names = FALSE)

  if (verbose) {
    n_pk <- length(all_intensity)
    message("  [estimate_peak_params] ", n_pk, " peaks (", peak_detection,
            "); width not measurable (NA, no half-height crossing within ",
            max_radius_rt, " rows / ", max_radius_cv, " cols): RT ",
            n_width_na_rt, " (", round(100 * n_width_na_rt / max(1, n_pk), 1),
            "%), CV ", n_width_na_cv, " (",
            round(100 * n_width_na_cv / max(1, n_pk), 1), "%)")
    if (any(is.finite(all_sigma_rt)) && any(is.finite(all_sigma_cv))) {
      rng <- function(x) paste0(signif(min(x, na.rm = TRUE), 3), " - ",
                                signif(max(x, na.rm = TRUE), 3), " (median ",
                                signif(stats::median(x, na.rm = TRUE), 3), ")")
      message("  [estimate_peak_params] sigma_rt range: ", rng(all_sigma_rt))
      message("  [estimate_peak_params] sigma_cv range: ", rng(all_sigma_cv))
    }
  }

  fit_lognormal <- function(x) {
    x <- x[is.finite(x) & x > 0]
    if (length(x) < 10) return(list(meanlog = 0, sdlog = 1))
    list(meanlog = mean(log(x)), sdlog = stats::sd(log(x)))
  }
  safe_mean <- function(x) if (length(x) == 0) NA_real_ else mean(x)
  safe_sd   <- function(x) if (length(x) < 2) 0 else stats::sd(x)

  # Robust default for noise stats when no background pixels were
  # collected (e.g., aggressive dust thresholding zeros out the
  # sub-eps range). Use 0.1% of the median peak intensity as a small
  # but non-trivial fallback so synthetic generation does not produce
  # NaNs downstream.
  noise_mean_est <- safe_mean(all_noise_mean)
  noise_sd_est   <- safe_mean(all_noise_sd)
  if (!is.finite(noise_mean_est) || !is.finite(noise_sd_est)) {
    fallback <- if (length(all_intensity) > 0)
      stats::median(all_intensity) * 0.001 else 1e-4
    if (!is.finite(noise_mean_est)) noise_mean_est <- fallback
    if (!is.finite(noise_sd_est))   noise_sd_est   <- fallback / 2
    if (verbose) message("  [estimate_peak_params] fewer than 50 non-zero ",
                          "background pixels per sample; legacy noise ",
                          "mean / sd use fallback mean=",
                          signif(noise_mean_est, 3), ", sd=",
                          signif(noise_sd_est, 3))
  }
  noise <- .noise_model(bg_values, n_bg_total,
                        legacy_mean = noise_mean_est, legacy_sd = noise_sd_est)
  if (verbose)
    message("  [estimate_peak_params] noise: ",
            round(100 * noise$p_nonzero, 2), "% of ", noise$n_background,
            " background pixels non-zero; non-zero median ",
            signif(noise$quantiles[51], 3), ", 95th pct ",
            signif(noise$quantiles[96], 3))

  result <- list(
    n_peaks = list(values = all_n_peaks, mean = safe_mean(all_n_peaks),
                   sd = safe_sd(all_n_peaks)),
    rt_loc = list(values = all_rt_loc, mean = safe_mean(all_rt_loc),
                  sd = safe_sd(all_rt_loc)),
    cv_loc = list(values = all_cv_loc, mean = safe_mean(all_cv_loc),
                  sd = safe_sd(all_cv_loc)),
    sigma_rt = fit_lognormal(all_sigma_rt),
    sigma_cv = fit_lognormal(all_sigma_cv),
    intensity = fit_lognormal(all_intensity),
    noise = noise,
    n_samples = length(Z_list),
    n_peaks_detected = length(all_intensity),
    sigma_rt_raw = all_sigma_rt,
    sigma_cv_raw = all_sigma_cv,
    intensity_raw = all_intensity,
    rt_loc_raw = all_rt_loc,
    cv_loc_raw = all_cv_loc,
    sample_idx_raw = all_sample_idx,
    sample_names   = names(Z_list),
    # Unpadded data dims per sample: fractions above are r0 / rows and
    # c0 / cols, so placement on a padded canvas needs these.
    data_dims = cbind(rows = vapply(Z_list, NROW, integer(1), USE.NAMES = FALSE),
                      cols = vapply(Z_list, NCOL, integer(1), USE.NAMES = FALSE))
  )
  if (use_physical) {
    result$rt_seconds_raw <- all_rt_seconds
    result$cv_volts_raw   <- all_cv_volts
    result$coord_mode     <- "physical"
    # Also record the RT/CV axis ranges per sample so downstream tools
    # can convert physical -> row/col for generation.
    result$time_ranges <- do.call(rbind, lapply(time_axes, function(t) {
      c(min = min(t), max = max(t), n = length(t))
    }))
    result$cv_ranges <- do.call(rbind, lapply(cv_axes, function(c) {
      c(min = min(c), max = max(c), n = length(c))
    }))
  }
  if (!is.null(grid)) result$grid <- grid
  if (verbose && result$n_peaks_detected == 0) {
    warning("estimate_peak_params: 0 peaks detected.")
  }
  result
}

#' Generate one synthetic GC-DMS image
#'
#' Generates a single synthetic image as a sum of 2-D Gaussian peaks
#' (sampled from the empirical peak distributions in `params`) plus
#' optional background noise.
#'
#' @param params Output of [estimate_peak_params()].
#' @param H,W Output image dimensions.
#' @param add_noise If TRUE, add background noise drawn from
#'   `params$noise` (see [estimate_peak_params()]).
#' @param noise_scale Multiplier on the background noise values at
#'   generation time: the non-zero values of the zero-inflated noise
#'   model (not the share of pixels that are non-zero), or the SD for
#'   legacy `params` that carry only `noise$mean` / `noise$sd`.
#'   Default `1.0` uses the estimated real-cohort noise level. Larger values corrupt the input more aggressively,
#'   which is a useful regularization knob for the denoising
#'   autoencoder (Vincent et al. 2008): too little corruption lets
#'   the encoder pass the input through with minimal compression;
#'   too much destroys the signal. A typical sweep is
#'   `noise_scale = c(1, 3, 5, 10)`, looking at real-validation MSE
#'   for the sweet spot.
#' @param size_jitter Per-peak random log-normal scale factor SD for size
#'   diversity. Default `0.15` (multiplicative variation of roughly
#'   x1.16 / :1.16), which matches typical GC-DMS peak-size variability
#'   and is the value used by the getting-started vignette. Larger
#'   values regularize more but produce peaks noticeably larger or
#'   smaller than any observed peak, which is not biologically
#'   plausible; use only if pretraining stability requires it.
#' @param location_mode How to sample peak (RT, CV) locations. `"empirical"`
#'   (default, recommended) draws each peak's location by picking a random
#'   observed peak location from the real cohort (from `params$rt_loc_raw`
#'   / `params$cv_loc_raw`) and adding small per-peak jitter. This produces
#'   synthetic images whose peaks cluster at cohort-typical hotspots
#'   rather than scattering uniformly. `"marginal"` uses independent
#'   Normal draws on each axis with mean/SD from `params$rt_loc$mean`/`sd`
#'   — the previous behavior, kept for backward compatibility.
#' @param location_jitter_rt,location_jitter_cv SD of per-peak location
#'   jitter (in pixels) added on top of the empirical draw. Represents
#'   instrument reproducibility. Default 2 pixels RT, 1 pixel CV.
#' @param attribute_mode How to sample per-peak morphology
#'   (sigma_rt, sigma_cv, intensity). `"joint"` (default, recommended)
#'   draws an index `j` into `params$rt_loc_raw` and reuses the observed
#'   `(sigma_rt_raw[j], sigma_cv_raw[j], intensity_raw[j])` triple.
#'   This preserves the empirical joint distribution: wider peaks are
#'   drawn with correspondingly higher intensity, matching the physical
#'   coupling in real GC-DMS data. When `location_mode == "empirical"`
#'   the same `j` is used for location and morphology; otherwise an
#'   independent index is drawn. `"marginal"` reverts to independent
#'   log-normal draws for each attribute (the pre-`attribute_mode`
#'   behavior; wider peaks and higher intensity are uncorrelated).
#' @return List with `clean` and `noisy` matrices (`clean == noisy` if
#'   `add_noise = FALSE`).
#' @inheritParams pretrain_denoising_online
#' @export
generate_one_synthetic <- function(params, H, W, add_noise = TRUE,
                                    size_jitter = 0.15,
                                    location_mode = c("empirical", "marginal"),
                                    location_jitter_rt = 2,
                                    location_jitter_cv = 1,
                                    attribute_mode = c("joint", "marginal"),
                                    noise_scale = 1.0,
                                    peak_shape = c("gaussian", "emg", "mix"),
                                    emg_tau_range = c(0.2, 0.8),
                                    emg_mix_prob = 0.3) {
  location_mode  <- match.arg(location_mode)
  attribute_mode <- match.arg(attribute_mode)
  peak_shape     <- match.arg(peak_shape)

  if (params$n_peaks_detected == 0) {
    stop("generate_one_synthetic: params contain 0 detected peaks.")
  }

  # Empirical location mode requires stored raw observations.
  if (location_mode == "empirical") {
    if (is.null(params$rt_loc_raw) || is.null(params$cv_loc_raw) ||
        length(params$rt_loc_raw) == 0L) {
      warning("location_mode = 'empirical' requested but params lacks ",
              "rt_loc_raw / cv_loc_raw; falling back to 'marginal'.")
      location_mode <- "marginal"
    }
  }
  # Joint attribute mode requires all three per-peak raw vectors.
  if (attribute_mode == "joint") {
    need <- c("sigma_rt_raw", "sigma_cv_raw", "intensity_raw")
    have <- vapply(need, function(nm) {
      !is.null(params[[nm]]) && length(params[[nm]]) > 0L
    }, logical(1))
    if (!all(have)) {
      warning("attribute_mode = 'joint' requested but params lacks ",
              paste(need[!have], collapse = " / "),
              "; falling back to 'marginal'.")
      attribute_mode <- "marginal"
    }
  }

  n_peaks <- max(1L, round(stats::rnorm(1,
    mean = params$n_peaks$mean,
    sd = max(params$n_peaks$sd, params$n_peaks$mean * 0.3))))
  clean <- matrix(0, nrow = H, ncol = W)
  rows <- seq_len(H); cols <- seq_len(W)

  # Pre-sample peak-location and attribute indices (with replacement).
  #   - Empirical location: draw a location index once per peak.
  #   - Joint attributes: reuse the location index if empirical location
  #     mode is on (same real peak provides location + morphology), or
  #     draw an independent attribute index otherwise.
  n_obs <- if (!is.null(params$rt_loc_raw)) length(params$rt_loc_raw) else 0L
  # Joint mode reuses a real peak's widths, so draw only peaks whose
  # widths were measurable (estimate_peak_params() records NA when a peak
  # has no half-height crossing). With no NA widths this draws exactly as
  # before.
  draw_idx <- function(k) sample.int(n_obs, size = k, replace = TRUE)
  if (attribute_mode == "joint") {
    ok <- which(is.finite(params$sigma_rt_raw) & params$sigma_rt_raw > 0 &
                is.finite(params$sigma_cv_raw) & params$sigma_cv_raw > 0 &
                is.finite(params$intensity_raw) & params$intensity_raw > 0)
    if (!length(ok))
      stop("generate_one_synthetic: no peak in params has finite, positive ",
           "sigma_rt_raw, sigma_cv_raw and intensity_raw.")
    if (length(ok) < n_obs)
      draw_idx <- function(k) ok[sample.int(length(ok), size = k, replace = TRUE)]
  }
  loc_idx <- if (location_mode == "empirical") draw_idx(n_peaks) else NULL
  attr_idx <- if (attribute_mode == "joint") {
    if (!is.null(loc_idx)) loc_idx else draw_idx(n_peaks)
  } else NULL

  # Map fraction positions onto the centre-padded canvas using each
  # peak's sample data dims (see R/placement.R).
  if (location_mode == "empirical") {
    loc_px <- .place_pp_peaks(params, loc_idx, H, W)
  } else {
    ref_r <- if (is.null(params$data_dims)) NA_real_
             else stats::median(params$data_dims[, 1])
    ref_c <- if (is.null(params$data_dims)) NA_real_
             else stats::median(params$data_dims[, 2])
    if (is.null(params$data_dims)) .warn_scaled_placement("generate_one_synthetic")
    mean_rt_px <- .pad_frac_to_px(params$rt_loc$mean, ref_r, H)
    mean_cv_px <- .pad_frac_to_px(params$cv_loc$mean, ref_c, W)
    sd_rt_px <- params$rt_loc$sd * (if (is.na(ref_r) || H < ref_r) H else ref_r)
    sd_cv_px <- params$cv_loc$sd * (if (is.na(ref_c) || W < ref_c) W else ref_c)
  }
  for (k in seq_len(n_peaks)) {
    if (location_mode == "empirical") {
      mu_rt <- loc_px[k, 1] +
                 stats::rnorm(1, mean = 0, sd = location_jitter_rt)
      mu_cv <- loc_px[k, 2] +
                 stats::rnorm(1, mean = 0, sd = location_jitter_cv)
    } else {
      mu_rt <- stats::rnorm(1, mean = mean_rt_px, sd = sd_rt_px)
      mu_cv <- stats::rnorm(1, mean = mean_cv_px, sd = sd_cv_px)
    }
    mu_rt <- max(1, min(H, mu_rt))
    mu_cv <- max(1, min(W, mu_cv))
    if (attribute_mode == "joint") {
      ja <- attr_idx[k]
      sig_rt <- params$sigma_rt_raw[ja]
      sig_cv <- params$sigma_cv_raw[ja]
      base_amp <- params$intensity_raw[ja]
    } else {
      sig_rt <- stats::rlnorm(1, meanlog = params$sigma_rt$meanlog,
                                sdlog = params$sigma_rt$sdlog)
      sig_cv <- stats::rlnorm(1, meanlog = params$sigma_cv$meanlog,
                                sdlog = params$sigma_cv$sdlog)
      base_amp <- stats::rlnorm(1, meanlog = params$intensity$meanlog,
                                   sdlog = params$intensity$sdlog)
    }
    scale_factor <- exp(stats::rnorm(1, mean = 0, sd = size_jitter))
    sig_rt <- max(sig_rt * scale_factor, 0.8)
    sig_cv <- max(sig_cv * scale_factor, 0.8)
    amp <- base_amp * (0.5 + 0.5 * scale_factor)
    # Per-peak shape draw + local-window render (delegates to
    # .peak_patch for the actual pixel math; added in place).
    shp <- draw_peak_shape(peak_shape, emg_tau_range, emg_mix_prob)
    p <- .peak_patch(H, W, mu_rt, mu_cv, sig_rt, sig_cv, amp,
                     shape = shp$shape, tau = shp$tau)
    clean[p$rr, p$cc] <- clean[p$rr, p$cc] + p$patch
  }
  if (!add_noise) return(list(clean = clean, noisy = clean))
  # Belt-and-suspenders: .draw_noise() returns NULL if the noise stats are
  # somehow still non-finite; skip noise rather than produce NaN samples
  # that would crash training.
  noise <- .draw_noise(params$noise, H, W, noise_scale)
  if (is.null(noise)) return(list(clean = clean, noisy = clean))
  list(clean = clean, noisy = clean + noise)
}

#' Generate N synthetic pairs as torch tensors
#'
#' Calls [generate_one_synthetic()] N times, applies per-sample
#' log-quantile normalization, and stacks the result as torch tensors
#' of shape `(N, 1, H, W)`.
#'
#' @inheritParams generate_one_synthetic
#' @param N Number of synthetic samples to generate.
#' @param normalize Whether to apply [normalize_sample()] (default TRUE).
#' @param dust_threshold If > 0, zero out pixels below this value in both
#'   the clean and noisy synthetic images BEFORE normalization. This
#'   matches the dust-thresholding step applied to real data via
#'   [baseline_basement()] and produces synthetic samples whose sparsity
#'   profile matches real samples. Default 0 (no dust thresholding,
#'   backward-compatible). To match real-data preprocessing, set this
#'   to the same `basement_thr` you passed to [baseline_basement()].
#' @return List with `clean` and `noisy` 4-D torch tensors.
#' @export
generate_synthetic_dataset <- function(params, N, H, W, add_noise = TRUE,
                                        size_jitter = 0.15,
                                        normalize = TRUE,
                                        dust_threshold = 0,
                                        location_mode = c("empirical",
                                                          "marginal"),
                                        location_jitter_rt = 2,
                                        location_jitter_cv = 1,
                                        attribute_mode = c("joint",
                                                           "marginal"),
                                        noise_scale = 1.0) {
  location_mode  <- match.arg(location_mode)
  attribute_mode <- match.arg(attribute_mode)
  clean_arr <- array(0, dim = c(N, 1L, H, W))
  noisy_arr <- array(0, dim = c(N, 1L, H, W))
  for (i in seq_len(N)) {
    pair <- generate_one_synthetic(params, H, W,
                                    add_noise = add_noise,
                                    size_jitter = size_jitter,
                                    location_mode = location_mode,
                                    location_jitter_rt = location_jitter_rt,
                                    location_jitter_cv = location_jitter_cv,
                                    attribute_mode = attribute_mode,
                                    noise_scale = noise_scale)
    # Match real-data preprocessing: zero pixels below dust threshold
    # before normalization. Real data goes through baseline_basement at
    # this same point in the pipeline.
    if (dust_threshold > 0) {
      pair$clean[pair$clean < dust_threshold] <- 0
      pair$noisy[pair$noisy < dust_threshold] <- 0
    }
    if (normalize) {
      pair$clean <- normalize_sample(pair$clean)
      pair$noisy <- normalize_sample(pair$noisy)
    }
    clean_arr[i, 1, , ] <- pair$clean
    noisy_arr[i, 1, , ] <- pair$noisy
  }
  list(
    clean = torch::torch_tensor(clean_arr, dtype = torch::torch_float()),
    noisy = torch::torch_tensor(noisy_arr, dtype = torch::torch_float())
  )
}

#' Quantitative comparison of synthetic vs real GC-DMS samples
#'
#' Generates a batch of synthetic samples from `peak_params` and
#' compares their distributional summary statistics to those of real
#' samples. Use this to verify the synthetic generator's output
#' resembles real spectra before committing to a long pretraining run.
#'
#' Five comparisons are reported, each with a Kolmogorov-Smirnov D
#' statistic and p-value (small p-value indicates the real and
#' synthetic distributions differ):
#'
#' \enumerate{
#'   \item \strong{pixel_intensity_pooled}: distribution of all positive
#'     pixel values, pooled across samples. Tests whether the intensity
#'     dynamic range matches.
#'   \item \strong{total_signal}: per-sample sum of all pixels. Tests
#'     overall signal magnitude.
#'   \item \strong{mean_positive}: per-sample mean of positive pixels.
#'     Tests typical peak amplitude scale.
#'   \item \strong{sparsity}: per-sample fraction of zero pixels. Tests
#'     whether the proportion of background-vs-signal region matches.
#'   \item \strong{n_peaks}: number of detected peaks per sample (via
#'     [pick_peak_centers()]). Tests whether the peak density matches.
#' }
#'
#' @param Z_real_list List of real preprocessed Z matrices. Typically
#'   the same `Z_raw` you would pass to [estimate_peak_params()].
#' @param peak_params Output of [estimate_peak_params()].
#' @param H,W Dimensions for synthetic generation. Default uses the
#'   dimensions of the first real sample.
#' @param n_synthetic Number of synthetic samples to generate.
#' @param size_jitter Same as in [generate_one_synthetic()].
#' @param normalize If TRUE, apply [normalize_sample()] to both real
#'   and synthetic matrices before comparing. Default FALSE compares
#'   on the raw (post-baseline-correction, pre-normalization) scale.
#' @param top_k Maximum peaks counted per sample for the n_peaks
#'   comparison via [pick_peak_centers()]. Set high enough to NOT cap
#'   detected peak counts (e.g., 10000) so the comparison reflects
#'   actual peak density rather than the cap. Default 10000.
#' @param dust_threshold If > 0, apply the same dust threshold to
#'   synthetic samples that was applied to real data. Pass the same
#'   value used in [baseline_basement()] so synthetic and real are
#'   compared on the same preprocessed sparsity profile.
#' @param location_mode Passed through to [generate_one_synthetic()].
#'   Default `"empirical"` samples peak locations from the real
#'   cohort's observed hotspots.
#' @param location_jitter_rt,location_jitter_cv Passed through to
#'   [generate_one_synthetic()].
#' @param attribute_mode Passed through to [generate_one_synthetic()].
#'   Default `"joint"` couples per-peak sigma_rt / sigma_cv / intensity
#'   by resampling the observed triple.
#' @param seed Optional RNG seed for reproducibility.
#' @return A list with:
#'   \item{summary}{data.frame of comparison metrics, one row per
#'     statistic.}
#'   \item{intensity_real}{pooled positive pixel intensities from real
#'     samples (numeric vector).}
#'   \item{intensity_synth}{same for synthetic samples.}
#'   \item{per_sample}{data.frame of per-sample stats for both groups,
#'     useful for plotting.}
#' @seealso [plot_synthetic_quality()] for a visual companion.
#' @inheritParams generate_one_synthetic
#' @export
synthetic_quality_check <- function(Z_real_list, peak_params,
                                      H = NULL, W = NULL,
                                      n_synthetic = 50L,
                                      size_jitter = 0.15,
                                      normalize = FALSE,
                                      top_k = 10000L,
                                      dust_threshold = 0,
                                      location_mode = c("empirical",
                                                        "marginal"),
                                      location_jitter_rt = 2,
                                      location_jitter_cv = 1,
                                      attribute_mode = c("joint",
                                                         "marginal"),
                                      noise_scale = 1.0,
                                      seed = NULL) {
  location_mode  <- match.arg(location_mode)
  attribute_mode <- match.arg(attribute_mode)
  stopifnot(length(Z_real_list) > 0)
  if (is.null(H)) H <- nrow(as.matrix(Z_real_list[[1]]))
  if (is.null(W)) W <- ncol(as.matrix(Z_real_list[[1]]))
  if (!is.null(seed)) set.seed(seed)

  # Generate synthetic samples (noisy version, matching what pretraining sees)
  Z_synth_list <- vector("list", n_synthetic)
  for (i in seq_len(n_synthetic)) {
    pair <- generate_one_synthetic(peak_params, H, W,
                                    add_noise = TRUE,
                                    size_jitter = size_jitter,
                                    location_mode = location_mode,
                                    location_jitter_rt = location_jitter_rt,
                                    location_jitter_cv = location_jitter_cv,
                                    attribute_mode = attribute_mode,
                                    noise_scale = noise_scale)
    z <- pair$noisy
    if (dust_threshold > 0) z[z < dust_threshold] <- 0
    Z_synth_list[[i]] <- z
  }

  # Optional normalization to compare on the encoder-input scale
  if (normalize) {
    Z_real_use  <- lapply(Z_real_list,  normalize_sample)
    Z_synth_use <- lapply(Z_synth_list, normalize_sample)
  } else {
    Z_real_use  <- lapply(Z_real_list,  as.matrix)
    Z_synth_use <- Z_synth_list
  }

  # Per-sample summary stats
  summarize_sample <- function(Z) {
    pos <- Z[Z > 0]
    data.frame(
      total_signal  = sum(Z),
      mean_positive = if (length(pos) > 0) mean(pos) else 0,
      sparsity      = mean(Z == 0),
      n_peaks       = nrow(pick_peak_centers(Z, top_k = top_k))
    )
  }
  real_stats  <- do.call(rbind, lapply(Z_real_use,  summarize_sample))
  synth_stats <- do.call(rbind, lapply(Z_synth_use, summarize_sample))
  real_stats$group  <- "real"
  synth_stats$group <- "synthetic"
  per_sample <- rbind(real_stats, synth_stats)

  # Pooled positive-pixel intensities
  intensity_real  <- unlist(lapply(Z_real_use,  function(Z) Z[Z > 0]))
  intensity_synth <- unlist(lapply(Z_synth_use, function(Z) Z[Z > 0]))

  # KS test helper (returns NA's for too-small samples)
  ks_for <- function(x, y) {
    if (length(x) < 5 || length(y) < 5) return(list(D = NA_real_, p = NA_real_))
    res <- suppressWarnings(stats::ks.test(x, y))
    list(D = as.numeric(res$statistic), p = res$p.value)
  }

  # Build summary table
  stat_cols <- c("total_signal", "mean_positive", "sparsity", "n_peaks")
  rows <- lapply(stat_cols, function(s) {
    r <- real_stats[[s]]; sy <- synth_stats[[s]]
    ks <- ks_for(r, sy)
    data.frame(
      statistic   = s,
      real_mean   = mean(r),   real_sd  = stats::sd(r),
      synth_mean  = mean(sy),  synth_sd = stats::sd(sy),
      ks_D        = ks$D,      ks_p     = ks$p,
      stringsAsFactors = FALSE
    )
  })
  # Pooled-pixel-intensity comparison: subsample large vectors to keep
  # ks.test fast and avoid numerical issues with ties.
  ip_r <- if (length(intensity_real)  > 1e5) sample(intensity_real,  1e5) else intensity_real
  ip_s <- if (length(intensity_synth) > 1e5) sample(intensity_synth, 1e5) else intensity_synth
  ks_int <- ks_for(ip_r, ip_s)
  rows[[length(rows) + 1L]] <- data.frame(
    statistic = "pixel_intensity_pooled",
    real_mean = mean(intensity_real), real_sd = stats::sd(intensity_real),
    synth_mean = mean(intensity_synth), synth_sd = stats::sd(intensity_synth),
    ks_D = ks_int$D, ks_p = ks_int$p,
    stringsAsFactors = FALSE
  )

  list(
    summary         = do.call(rbind, rows),
    intensity_real  = intensity_real,
    intensity_synth = intensity_synth,
    per_sample      = per_sample
  )
}

#' Plot real vs synthetic per-sample summary statistics
#'
#' Faceted ggplot showing the distribution of each per-sample summary
#' statistic (total signal, mean positive intensity, sparsity, peak
#' count) for real and synthetic samples side-by-side. Use as a
#' visual companion to [synthetic_quality_check()].
#'
#' @param qc_result Output of [synthetic_quality_check()].
#' @return A ggplot object.
#' @export
plot_synthetic_quality <- function(qc_result) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.")
  }
  if (!requireNamespace("tidyr", quietly = TRUE)) {
    stop("Package 'tidyr' is required (for pivoting per-sample stats).")
  }
  ps <- qc_result$per_sample
  long <- tidyr::pivot_longer(ps,
    cols = c("total_signal", "mean_positive", "sparsity", "n_peaks"),
    names_to = "statistic", values_to = "value")
  ggplot2::ggplot(long, ggplot2::aes(x = .data$value,
                                       fill = .data$group)) +
    ggplot2::geom_density(alpha = 0.45) +
    ggplot2::facet_wrap(~ statistic, scales = "free", ncol = 2) +
    ggplot2::scale_fill_manual(values = c("real"      = "steelblue",
                                            "synthetic" = "coral")) +
    ggplot2::labs(
      title = "Per-sample summary statistics: real vs synthetic",
      x = NULL, y = "density", fill = NULL
    ) +
    ggplot2::theme_minimal()
}
