# classydms: background noise model
# Estimation (estimate_peak_params), pooling (merge_peak_params) and
# drawing (every generator) of the background noise added to synthetic
# images.
#
# After AsLS baseline clipping and the dust floor, most background pixels
# of a real sample are exactly zero. The noise is therefore zero-inflated:
# a share `p_nonzero` of background pixels is non-zero, with values drawn
# from the empirical distribution of the non-zero background values
# (`quantiles` at `probs`). Both are in the units of the matrices the
# model was estimated from (floored, before normalization), and the
# generators add the noise before normalizing.
#
# Catalogs and peak_params built before classydms 0.1.0 only carry
# `noise$mean` / `noise$sd` of the positive background values. They still
# generate, with the old abs(rnorm(mean, sd)) noise on every pixel and a
# once-per-session warning.

.noise_probs <- seq(0, 1, by = 0.01)

# Noise model from the pooled background pixels of a cohort.
#   values:       the non-zero background values
#   n_background: number of background pixels they came from (zeros
#                 included)
#   legacy_mean, legacy_sd: kept as `mean` / `sd` so code that reads only
#                 those fields keeps working.
.noise_model <- function(values, n_background, legacy_mean, legacy_sd) {
  values <- values[is.finite(values) & values > 0]
  q <- if (length(values))
         as.numeric(stats::quantile(values, .noise_probs, names = FALSE))
       else rep(legacy_mean, length(.noise_probs))
  list(model        = "zero_inflated",
       p_nonzero    = if (n_background > 0) length(values) / n_background else 0,
       probs        = .noise_probs,
       quantiles    = q,
       n_background = n_background,
       n_nonzero    = length(values),
       mean         = legacy_mean,
       sd           = legacy_sd)
}

.has_noise_model <- function(noise) {
  !is.null(noise$p_nonzero) && length(noise$quantiles) >= 2L &&
    is.finite(noise$p_nonzero) && all(is.finite(noise$quantiles))
}

# Pool per-cohort noise models: p_nonzero = all non-zero background
# pixels / all background pixels; the value distribution is the mixture
# of the cohorts' distributions, weighted by their non-zero counts.
.pool_noise <- function(noise_list) {
  noise_list <- Filter(Negate(is.null), noise_list)
  if (!length(noise_list)) return(NULL)
  if (length(noise_list) == 1L) return(noise_list[[1]])
  if (!all(vapply(noise_list, .has_noise_model, logical(1)))) {
    warning("Some inputs carry only the legacy noise mean / sd (estimated ",
            "before classydms 0.1.0); keeping the first input's noise. ",
            "Re-run estimate_peak_params() on every cohort to pool the ",
            "noise model.", call. = FALSE)
    return(noise_list[[1]])
  }
  n_bg <- vapply(noise_list, function(n) as.numeric(n$n_background), numeric(1))
  n_nz <- vapply(noise_list, function(n) as.numeric(n$n_nonzero), numeric(1))
  probs <- .noise_probs
  if (sum(n_nz) > 0) {
    w <- n_nz / sum(n_nz)
    x <- sort(unique(unlist(lapply(noise_list, `[[`, "quantiles"))))
    cdf <- Reduce(`+`, Map(function(n, wk) {
      wk * stats::approx(n$quantiles, n$probs, xout = x, ties = max,
                         rule = 2)$y
    }, noise_list, w))
    q <- stats::approx(cdf, x, xout = probs, ties = min, rule = 2)$y
    q[1] <- x[1]; q[length(q)] <- x[length(x)]
    mu <- sum(w * vapply(noise_list, `[[`, numeric(1), "mean"))
    sds <- vapply(noise_list, `[[`, numeric(1), "sd")
    mus <- vapply(noise_list, `[[`, numeric(1), "mean")
    sdv <- sqrt(sum(w * (sds^2 + (mus - mu)^2)))
  } else {
    q <- noise_list[[1]]$quantiles
    mu <- noise_list[[1]]$mean; sdv <- noise_list[[1]]$sd
  }
  list(model        = "zero_inflated",
       p_nonzero    = if (sum(n_bg) > 0) sum(n_nz) / sum(n_bg) else 0,
       probs        = probs,
       quantiles    = q,
       n_background = sum(n_bg),
       n_nonzero    = sum(n_nz),
       mean         = mu,
       sd           = sdv)
}

.noise_state <- new.env(parent = emptyenv())

# One H x W noise matrix, or NULL when `noise` can't produce finite
# values (callers then skip noise rather than emit NaN pixels).
#
# Zero-inflated model: Binomial(H * W, p_nonzero) pixels at random
# positions get a value from the empirical distribution of non-zero
# background values, times `noise_scale`. `noise_scale` scales the noise
# values, not how many pixels are non-zero.
#
# Legacy noise (mean / sd only): abs(rnorm(H * W, mean, sd * noise_scale))
# on every pixel, exactly as before 0.1.0, with a once-per-session warning.
.draw_noise <- function(noise, H, W, noise_scale = 1) {
  if (is.null(noise)) return(NULL)
  if (.has_noise_model(noise)) {
    n <- H * W
    out <- numeric(n)
    k <- stats::rbinom(1L, n, min(1, max(0, noise$p_nonzero)))
    if (k > 0L) {
      pos <- sample.int(n, k)
      out[pos] <- noise_scale *
        stats::approx(noise$probs, noise$quantiles, xout = stats::runif(k),
                      ties = mean, rule = 2)$y
    }
    return(matrix(out, nrow = H, ncol = W))
  }
  if (!is.finite(noise$mean %||% NA_real_) || !is.finite(noise$sd %||% NA_real_))
    return(NULL)
  if (!isTRUE(.noise_state$warned_legacy)) {
    .noise_state$warned_legacy <- TRUE
    warning("Noise was estimated before classydms 0.1.0 (no ",
            "`noise$p_nonzero`): using the legacy noise, abs(rnorm(mean, ",
            "sd)) on every pixel, which leaves far more pixels non-zero ",
            "than real samples have. Re-run estimate_peak_params() and ",
            "rebuild the catalog to use the zero-inflated noise model. ",
            "(Shown once per session.)", call. = FALSE)
  }
  noise_sd <- max(1e-8, noise$sd * noise_scale)
  matrix(abs(stats::rnorm(H * W, mean = noise$mean, sd = noise_sd)),
         nrow = H, ncol = W)
}
