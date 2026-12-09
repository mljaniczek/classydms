# Peak detection, width measurement and the background noise model used by
# estimate_peak_params() (R/utils.R, R/noise.R).

gauss2d <- function(H, W, mu_rt, mu_cv, sig_rt, sig_cv, amp = 1) {
  amp * outer(exp(-0.5 * ((seq_len(H) - mu_rt) / sig_rt)^2),
              exp(-0.5 * ((seq_len(W) - mu_cv) / sig_cv)^2))
}

test_that("NMS returns exactly the apexes of well-separated peaks", {
  apex <- cbind(r = c(60L, 150L, 240L), c = c(10L, 30L, 18L))
  Z <- gauss2d(300, 40, 60, 10, 8, 2, 1.0) +
       gauss2d(300, 40, 150, 30, 8, 2, 0.6) +
       gauss2d(300, 40, 240, 18, 8, 2, 0.3)
  for (k in c(3L, 10L, 2500L)) {
    ctr <- pick_peak_centers(Z, top_k = k, eps = 1e-3)
    expect_equal(unname(ctr), unname(apex), info = paste("top_k =", k))
  }
  # top_k stays a cap, strongest first
  expect_equal(unname(pick_peak_centers(Z, top_k = 2, eps = 1e-3)),
               unname(apex[1:2, ]))
  # the legacy detector tiles the same three peaks
  expect_gt(nrow(pick_peak_centers(Z, top_k = 2500, eps = 1e-3,
                                   method = "greedy")), 20)
})

test_that("a ridge returns its maxima only, not a tile every min_sep_rt rows", {
  # one ridge along RT at CV column 20, FWHM ~94 rows
  Z <- gauss2d(400, 40, 200, 20, 40, 2)
  expect_equal(unname(pick_peak_centers(Z, top_k = 2500, eps = 1e-3)),
               matrix(c(200L, 20L), 1))
  expect_gt(nrow(pick_peak_centers(Z, top_k = 2500, eps = 1e-3,
                                   method = "greedy")), 10)
  # a ridge with two maxima 80 rows apart
  Z <- gauss2d(400, 40, 160, 20, 25, 2) + gauss2d(400, 40, 240, 20, 25, 2, 0.9)
  ctr <- pick_peak_centers(Z, top_k = 2500, eps = 1e-3)
  v <- Z[, 20]
  expect_equal(sort(ctr[, "r"]), which(diff(sign(diff(v))) == -2) + 1L)
  expect_equal(nrow(ctr), 2L)
  expect_true(all(ctr[, "c"] == 20L))
})

test_that("isolated non-zero pixels are not peaks", {
  Z <- gauss2d(200, 30, 100, 15, 6, 2)
  Z[Z < 0.01] <- 0
  Z[20, 5] <- 0.5; Z[180, 25] <- 0.3
  ctr <- pick_peak_centers(Z, top_k = 100, eps = 1e-3)
  expect_equal(unname(ctr), matrix(c(100L, 15L), 1))
})

test_that("half-height widths recover Gaussian sigmas within 10%", {
  for (s_rt in c(0.8, 1.5, 3, 5, 8, 12)) for (s_cv in c(0.8, 1.5, 2.5, 5)) {
    for (off in c(0, 0.3, 0.5)) {
      Z <- gauss2d(200, 60, 100 + off, 30 + off, s_rt, s_cv)
      w <- peak_width_at(Z, 100L, 30L, frac_height = 0.5)
      est <- .width_to_sigma(w, 0.5)
      expect_lt(abs(est[["rt"]] / s_rt - 1), 0.10,
                label = sprintf("sigma_rt %.1f (offset %.1f)", s_rt, off))
      expect_lt(abs(est[["cv"]] / s_cv - 1), 0.10,
                label = sprintf("sigma_cv %.1f (offset %.1f)", s_cv, off))
    }
  }
  # other heights convert with their own factor
  Z <- gauss2d(200, 60, 100, 30, 6, 2)
  est <- .width_to_sigma(peak_width_at(Z, 100L, 30L, frac_height = 0.25), 0.25)
  expect_equal(unname(est), c(6, 2), tolerance = 0.05)
  # names of the apex indices don't leak into the result
  w <- peak_width_at(Z, c(r = 100L), c(c = 30L))
  expect_named(w, c("rt", "cv"))
})

test_that("widths are NA when there is no half-height crossing", {
  Z <- gauss2d(400, 60, 200, 30, 30, 2)      # FWHM 71 rows > 2 x 30
  w <- peak_width_at(Z, 200L, 30L, max_radius_rt = 30L)
  expect_true(is.na(w[["rt"]]))
  expect_false(is.na(w[["cv"]]))
  expect_false(is.na(peak_width_at(Z, 200L, 30L, max_radius_rt = 60L)[["rt"]]))
  # apex at the image edge
  Z <- gauss2d(200, 60, 1, 30, 5, 2)
  expect_true(is.na(peak_width_at(Z, 1L, 30L)[["rt"]]))
  # shoulder peak of a taller one: towards it, the profile rises above
  # the apex before it ever drops to half height
  Z <- gauss2d(200, 60, 100, 30, 5, 2, 1) + gauss2d(200, 60, 112, 30, 5, 2, 0.8)
  v <- Z[, 30]
  maxima <- which(diff(sign(diff(v))) == -2) + 1L
  expect_length(maxima, 2L)
  r_sh <- maxima[2]
  expect_true(is.na(peak_width_at(Z, r_sh, 30L)[["rt"]]))
})

test_that("estimate_peak_params measures widths, reports NAs, and generators skip them", {
  shared <- gauss2d(300, 40, 60, 10, 8, 2) + gauss2d(300, 40, 200, 30, 4, 1.5, 0.5)
  Z2 <- shared + gauss2d(300, 40, 130, 22, 40, 2, 0.8)   # FWHM 94 > 2 x 30
  Zs <- lapply(list(a = shared, b = Z2, c = shared), function(Z) {
    Z[Z < 0.01] <- 0; Z })
  expect_message(
    pp <- estimate_peak_params(Zs, top_k = 50, frac_height = 0.5),
    "RT 1 \\(14.3%\\)")
  ok <- !is.na(pp$sigma_rt_raw)
  expect_equal(sum(!ok), 1L)
  expect_equal(pp$intensity_raw[!ok], 0.8, tolerance = 0.01)
  expect_equal(sort(pp$sigma_rt_raw[ok]), rep(c(4, 8), each = 3), tolerance = 0.05)
  expect_equal(pp$n_peaks$values, c(2L, 3L, 2L))
  validate_peak_params(pp)

  set.seed(1)
  for (k in 1:5) {
    g <- generate_one_synthetic(pp, 300, 40, size_jitter = 0)
    expect_true(all(is.finite(g$noisy)))
  }
  cat <- suppressMessages(build_peak_catalog(pp, eps_rt = 0.02, eps_cv = 0.05))
  expect_equal(nrow(cat$compounds), 2L)
  obs <- unlist(cat$compounds$sigma_rt_obs)
  expect_length(obs, 6L)
  expect_true(all(is.finite(obs)))
})

test_that("noise model recovers a known non-zero share and value distribution", {
  set.seed(42)
  H <- 600; W <- 80; p <- 0.005
  make_bg <- function() {
    Z <- matrix(0, H, W)
    k <- stats::rbinom(1, H * W, p)
    Z[sample.int(H * W, k)] <- 0.01 + stats::rlnorm(k, log(0.01), 0.5)
    Z
  }
  # peaks floored at 0.01 like real samples, then sparse background noise
  peaks <- gauss2d(H, W, 150, 20, 8, 2) + gauss2d(H, W, 420, 60, 6, 2.5, 0.5)
  peaks[peaks < 0.01] <- 0
  Zs <- lapply(1:8, function(i) pmax(peaks, make_bg()))
  pp <- suppressMessages(estimate_peak_params(Zs, top_k = 200, frac_height = 0.5))
  nz <- pp$noise
  expect_equal(nz$model, "zero_inflated")
  expect_equal(nz$p_nonzero, p, tolerance = 0.15)
  truth <- 0.01 + stats::qlnorm(c(0.1, 0.5, 0.9), log(0.01), 0.5)
  expect_equal(nz$quantiles[c(11, 51, 91)], truth, tolerance = 0.1)
  # peaks were masked out: the background is ~all of the image minus them
  expect_gt(nz$n_background, 0.8 * 8 * H * W)

  # a generated noise image has the same share above the floor
  g <- replicate(5, .draw_noise(nz, H, W), simplify = FALSE)
  share <- mean(vapply(g, function(x) mean(x >= 0.01), numeric(1)))
  expect_equal(share, nz$p_nonzero, tolerance = 0.1)
  # noise_scale scales values, not the share of non-zero pixels
  set.seed(3); a <- .draw_noise(nz, H, W, 1)
  set.seed(3); b <- .draw_noise(nz, H, W, 3)
  expect_identical(a > 0, b > 0)
  expect_equal(b, 3 * a)
})

test_that("noise is pooled across cohorts", {
  mk <- function(p, n_bg, q) list(model = "zero_inflated", p_nonzero = p,
                                  probs = .noise_probs, quantiles = q,
                                  n_background = n_bg, n_nonzero = p * n_bg,
                                  mean = mean(q), sd = stats::sd(q))
  a <- mk(0.01, 1e5, seq(0.01, 0.02, length.out = 101))
  b <- mk(0.03, 3e5, seq(0.03, 0.04, length.out = 101))
  pooled <- .pool_noise(list(a, b))
  expect_equal(pooled$p_nonzero, (1e3 + 9e3) / 4e5)
  expect_equal(pooled$n_background, 4e5)
  # 10% of non-zero values come from a: its range holds the lowest 10%
  expect_equal(pooled$quantiles[11], 0.02, tolerance = 1e-6)
  expect_equal(pooled$quantiles[c(1, 101)], c(0.01, 0.04))

  # merge_peak_params pools instead of keeping the first cohort's noise
  pp1 <- make_toy_peak_params(6L, toy_compounds()); pp1$noise <- a
  pp2 <- make_toy_peak_params(6L, toy_compounds()); pp2$noise <- b
  merged <- merge_peak_params(list(x = pp1, y = pp2))
  expect_equal(merged$noise$p_nonzero, pooled$p_nonzero)
})

test_that("legacy noise (mean / sd only) still generates, with a warning", {
  cat <- make_toy_catalog()
  cat$noise <- list(mean = 0.005, sd = 0.005)
  .noise_state$warned_legacy <- NULL
  on.exit(.noise_state$warned_legacy <- TRUE, add = TRUE)
  set.seed(1)
  expect_warning(g <- generate_one_synthetic_from_catalog(cat, 128L, 32L),
                 "before classydms 0.1.0")
  expect_true(all(is.finite(g$noisy)))
  expect_true(mean(g$noisy - g$clean > 0) > 0.99)   # every pixel, as before
  # once per session
  expect_no_warning(generate_one_synthetic_from_catalog(cat, 128L, 32L))
})
