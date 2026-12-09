# classydms: utility functions
# Low-level helpers used across preprocessing, synthetic generation, and
# classification. Most are not exported; users typically interact with the
# higher-level wrappers in preprocess.R, pretrain.R, classify.R, etc.

#' Compute a per-sample relative "dust" threshold
#'
#' Returns 1% of the q-th quantile of positive values, used to identify
#' near-zero pixels that are likely numerical noise rather than real signal.
#' Returns 0 for samples with fewer than 50 positive values (treated as junk).
#'
#' @param Z A numeric matrix.
#' @param q Quantile to base the threshold on (default 0.95).
#' @param frac Fraction of the quantile to use (default 0.01).
#' @return A scalar threshold value.
#' @export
robust_eps <- function(Z, q = 0.95, frac = 0.01) {
  zpos <- Z[Z > 0]
  if (length(zpos) < 50) return(0)
  as.numeric(stats::quantile(zpos, q)) * frac
}

#' Measure peak width at a fraction of peak height (FWHM-style)
#'
#' Walks outward from a peak apex along its row and column until the
#' intensity first drops below `frac_height` times the apex value, and
#' interpolates the crossing between the last pixel at or above that
#' level and the first one below it (in log intensity, which is exact
#' for a Gaussian flank; linearly when the outer pixel is zero). The width along each axis is
#' the distance between its two crossings, in (fractional) pixels.
#'
#' A side has no crossing, and the width on that axis is `NA`, when the
#' walk reaches the image edge or `max_radius_*` pixels first, or meets a
#' pixel taller than the apex (the profile runs into a taller peak). `NA`
#' means "not measurable", never a substitute width.
#'
#' @param Z Intensity matrix.
#' @param r0,c0 Peak apex indices (1-based).
#' @param frac_height Fraction of peak height defining the width boundary
#'   (default 0.5, i.e., FWHM).
#' @param eps Apex floor: apexes at or below it give `NA` widths.
#' @param max_radius_rt,max_radius_cv Furthest a crossing is searched for
#'   on each side of the apex, in pixels (defaults 30 rows, 10 columns).
#' @return Named numeric vector `c(rt = , cv = )` of widths in pixels.
#' @keywords internal
peak_width_at <- function(Z, r0, c0, frac_height = 0.5, eps = 0,
                          max_radius_rt = 30L, max_radius_cv = 10L) {
  r0 <- as.integer(r0); c0 <- as.integer(c0)   # drop names (e.g. "r", "c")
  h0 <- Z[r0, c0]
  if (!is.finite(h0) || h0 <= max(eps, 0)) return(c(rt = NA_real_, cv = NA_real_))
  thr <- frac_height * h0
  side <- function(v, i0, step, max_r) {
    n <- length(v)
    for (k in seq_len(max_r)) {
      i <- i0 + step * k
      if (i < 1L || i > n) return(NA_real_)
      vi <- v[i]
      if (!is.finite(vi) || vi > h0) return(NA_real_)
      if (vi < thr) {
        prev <- v[i - step]
        # Interpolate in log space (exact for a Gaussian between two
        # pixels on the same side of its apex); linearly when the outer
        # pixel is zero (dust-floored).
        t <- if (vi > 0) log(prev / thr) / log(prev / vi)
             else (prev - thr) / (prev - vi)
        return(k - 1 + t)
      }
    }
    NA_real_
  }
  col <- Z[, c0]; row <- Z[r0, ]
  c(rt = side(col, r0, -1L, max_radius_rt) + side(col, r0, 1L, max_radius_rt),
    cv = side(row, c0, -1L, max_radius_cv) + side(row, c0, 1L, max_radius_cv))
}

# Gaussian sigma from a width measured at a fraction of peak height. A
# Gaussian is `frac_height` of its apex at sigma * sqrt(2 log(1/f)) either
# side, so the width there is 2 sigma sqrt(2 log(1/f)) (2.3548 sigma at
# half height).
.width_to_sigma <- function(width, frac_height) {
  width / (2 * sqrt(2 * log(1 / frac_height)))
}

# Running maximum over a (2 hr + 1) x (2 hc + 1) window centred on each
# pixel (separable: rows, then columns). Off-image pixels are ignored.
.window_max <- function(Z, hr, hc) {
  shift_max <- function(M, h, along_rows) {
    out <- M
    n <- if (along_rows) nrow(M) else ncol(M)
    for (d in seq_len(min(h, n - 1L))) {
      a <- seq_len(n - d); b <- a + d
      if (along_rows) {
        out[a, ] <- pmax(out[a, ], M[b, ]); out[b, ] <- pmax(out[b, ], M[a, ])
      } else {
        out[, a] <- pmax(out[, a], M[, b]); out[, b] <- pmax(out[, b], M[, a])
      }
    }
    out
  }
  shift_max(shift_max(Z, hr, TRUE), hc, FALSE)
}

# TRUE where at least one of a pixel's 8 neighbours is positive.
.has_nonzero_neighbour <- function(Z) {
  R <- nrow(Z); C <- ncol(Z)
  P <- matrix(FALSE, R + 2L, C + 2L)
  P[2:(R + 1L), 2:(C + 1L)] <- Z > 0
  out <- matrix(FALSE, R, C)
  for (dr in -1:1) for (dc in -1:1) {
    if (dr == 0L && dc == 0L) next
    out <- out | P[(2:(R + 1L)) + dr, (2:(C + 1L)) + dc]
  }
  out
}

#' Select peak apexes by non-maximum suppression
#'
#' A pixel is a candidate peak center when it is above `eps` and is the
#' maximum of the window of pixels closer than `min_sep_rt` rows *and*
#' `min_sep_cv` columns to it (non-maximum suppression). Candidates are
#' then accepted greedily by intensity under the same separation rule,
#' which only matters for ties (flat-topped peaks), and the strongest
#' `top_k` are returned. Every returned center is therefore a local
#' maximum, and no two are closer than the separation window. An
#' isolated non-zero pixel (all 8 neighbours zero, as dust-floored noise
#' speckles are) is noise, not a peak, and is never a center.
#'
#' `method = "greedy"` reproduces the pre-0.1.0 behaviour: every pixel
#' above `eps`, strongest first, is accepted when it is far enough from
#' the centers already accepted, whether or not it is a local maximum.
#' On broad peaks and ridges that places a "center" every `min_sep_rt`
#' rows along the peak and on its flanks. Kept only to reproduce old
#' peak tables.
#'
#' @param Z Intensity matrix.
#' @param top_k Maximum number of peaks to return.
#' @param eps Threshold below which pixels are not considered peak candidates.
#'   If `NULL`, uses [robust_eps()].
#' @param min_sep_rt,min_sep_cv Minimum pixel separation between peaks: two
#'   centers are allowed only if they are at least `min_sep_rt` rows *or*
#'   `min_sep_cv` columns apart.
#' @param method `"nms"` (default) or `"greedy"` (legacy), see Details.
#' @return Integer matrix with two columns (`r`, `c`) giving peak indices,
#'   strongest first.
#' @keywords internal
pick_peak_centers <- function(Z, top_k = 30, eps = NULL,
                               min_sep_rt = 8, min_sep_cv = 2,
                               method = c("nms", "greedy")) {
  method <- match.arg(method)
  R <- nrow(Z); C <- ncol(Z)
  if (is.null(eps)) eps <- robust_eps(Z)
  empty <- matrix(integer(0), ncol = 2, dimnames = list(NULL, c("r", "c")))

  if (method == "nms") {
    Zf <- Z
    Zf[!is.finite(Zf)] <- -Inf
    wmax <- .window_max(Zf, max(0L, ceiling(min_sep_rt) - 1L),
                        max(0L, ceiling(min_sep_cv) - 1L))
    idx <- which(Zf > eps & Zf >= wmax & .has_nonzero_neighbour(Zf))
  } else {
    idx <- which(Z > eps)
  }
  if (length(idx) == 0) return(empty)
  ord <- idx[order(Z[idx], decreasing = TRUE)]
  rc_all <- arrayInd(ord, .dim = c(R, C))

  keep_r <- integer(min(top_k, length(ord)))
  keep_c <- keep_r
  n <- 0L
  for (k in seq_along(ord)) {
    if (n >= top_k) break
    r0 <- rc_all[k, 1]; c0 <- rc_all[k, 2]
    if (n > 0L) {
      dr <- abs(keep_r[seq_len(n)] - r0)
      dc <- abs(keep_c[seq_len(n)] - c0)
      if (!all(dr >= min_sep_rt | dc >= min_sep_cv)) next
    }
    n <- n + 1L
    keep_r[n] <- r0; keep_c[n] <- c0
  }
  centers <- cbind(r = keep_r[seq_len(n)], c = keep_c[seq_len(n)])
  storage.mode(centers) <- "integer"
  centers
}

#' Log-quantile normalize a single sample
#'
#' Applies `log(1 + x) / Q_q(log(1 + x))`, where `Q_q` is the q-th quantile
#' of the log-transformed image. Falls back to dividing by 1 if the quantile
#' is below `eps` or non-finite. Per-sample normalization makes intensity
#' comparisons robust to instrument/subject-level absolute level differences.
#'
#' @param Z A non-negative numeric matrix.
#' @param q Quantile used as the normalization denominator (default 0.95).
#' @param eps Numerical floor on the denominator (default 1e-8).
#' @return A normalized matrix of the same shape as `Z`.
#' @export
normalize_sample <- function(Z, q = 0.95, eps = 1e-8) {
  # Coerce non-finite pixels to 0 so downstream training doesn't inherit
  # upstream NaN/Inf artifacts. This is a defensive layer — generators
  # SHOULD not produce non-finite images (see stopifnot in the training
  # loop), but this catches silent leaks so a single bad synthetic
  # doesn't crash the entire pretraining run.
  Z[!is.finite(Z)] <- 0
  Z <- log1p(Z)
  scale <- as.numeric(stats::quantile(Z, q, na.rm = TRUE))
  if (!is.finite(scale) || scale < eps) scale <- 1
  Z / scale
}

# ---- torch dataset helpers ----------------------------------------------

normalize_1based_indices <- function(idx, N, name = "indices") {
  idx <- as.integer(idx)
  if (length(idx) == 0) stop(name, " is empty.")
  if (anyNA(idx)) stop(name, " contains NA.")
  if (min(idx) == 0L && max(idx) <= (N - 1L)) idx <- idx + 1L
  if (min(idx) < 1L || max(idx) > N) {
    stop(name, " out of bounds. Range = [", min(idx), ", ", max(idx),
         "], expected within [1, ", N, "].")
  }
  idx
}

#' Build a torch dataset from a list of intensity matrices and labels
#'
#' Coerces matrices to a common (H, W) layout, stacks into a 4-D tensor of
#' shape `(N, 1, H, W)`, and returns a torch dataset whose items are
#' `list(x, y)` with one-channel images and integer labels.
#'
#' @param Z_list List of 2-D numeric matrices, all of the same dimensions
#'   (or transposes that will be auto-corrected).
#' @param y_vec Integer or factor labels.
#' @return An instantiated torch dataset.
#' @keywords internal
build_tensor_dataset <- function(Z_list, y_vec) {
  stopifnot(length(Z_list) == length(y_vec))
  if (length(Z_list) == 0) stop("Z_list is empty.")
  Z0 <- Z_list[[1]]
  if (is.data.frame(Z0)) Z0 <- as.matrix(Z0)
  if (!is.matrix(Z0)) Z0 <- as.matrix(Z0)
  storage.mode(Z0) <- "numeric"
  H <- nrow(Z0); W <- ncol(Z0)

  ensure_matrix_hw <- function(Z, H, W) {
    if (is.data.frame(Z)) Z <- as.matrix(Z)
    if (!is.matrix(Z)) Z <- as.matrix(Z)
    storage.mode(Z) <- "numeric"
    d <- dim(Z)
    if (all(d == c(H, W))) return(Z)
    if (all(d == c(W, H))) return(t(Z))
    stop("Matrix has dim ", paste(d, collapse = "x"),
         " but expected ", H, "x", W, " (or transposed).")
  }

  Z_list2 <- lapply(Z_list, ensure_matrix_hw, H = H, W = W)
  N <- length(Z_list2)
  X <- array(0, dim = c(N, 1, H, W))
  storage.mode(X) <- "double"
  for (i in seq_len(N)) X[i, 1, , ] <- Z_list2[[i]]

  X <- torch::torch_tensor(X, dtype = torch::torch_float())
  y <- torch::torch_tensor(as.integer(y_vec), dtype = torch::torch_long())

  ds_class <- torch::dataset(
    name = "dms_dataset",
    initialize = function() {},
    .getitem = function(i) list(x = X[i,..], y = y[i]),
    .length = function() X$size()[1]
  )
  ds_class()
}

#' View a subset of a torch dataset
#' @keywords internal
subset_dataset_view <- function(ds, indices) {
  N <- ds$.length()
  indices <- normalize_1based_indices(indices, N, name = "subset indices")
  ds_class <- torch::dataset(
    name = "subset_dataset_view",
    initialize = function() {},
    .getitem = function(i) ds$.getitem(indices[i]),
    .length = function() length(indices)
  )
  ds_class()
}

#' Stratified K-fold partition of binary labels
#'
#' Always pass `seed` when folds must be reproducible. torch's lazy
#' first-use initialisation (e.g. the first `torch_load()` or tensor
#' creation in a session) consumes draws from R's RNG, so calling
#' `set.seed()` before torch work does not pin folds drawn afterwards
#' from the global stream.
#' @keywords internal
make_stratified_folds <- function(y, k = 5, seed = NULL) {
  y <- as.integer(y)
  if (!is.null(seed)) set.seed(seed)
  cls <- sort(unique(y))
  if (length(cls) != 2) stop("Expected binary y with 2 unique values.")
  idx_a <- which(y == cls[1]); idx_b <- which(y == cls[2])
  fold_a <- sample(rep(1:k, length.out = length(idx_a)))
  fold_b <- sample(rep(1:k, length.out = length(idx_b)))
  folds <- vector("list", k)
  for (j in 1:k) {
    test_idx  <- c(idx_a[fold_a == j], idx_b[fold_b == j])
    train_idx <- setdiff(seq_along(y), test_idx)
    folds[[j]] <- list(train = train_idx, test = test_idx)
  }
  folds
}

#' AUC from binary labels and predicted probabilities
#' @keywords internal
auc_from_probs <- function(y_true, p_hat) {
  roc_obj <- pROC::roc(y_true, p_hat, quiet = TRUE, direction = "<")
  as.numeric(pROC::auc(roc_obj))
}

#' Per-batch on-the-fly augmentation (RT/CV shifts + intensity scaling + noise)
#' @keywords internal
augment_batch <- function(x,
                          rt_shift = 5,
                          cv_shift = 2,
                          intensity_scale = c(0.9, 1.1),
                          noise_sd = 0.0,
                          device = x$device) {
  sz <- x$size()
  B <- sz[[1]]; H <- sz[[3]]; W <- sz[[4]]

  if (!is.null(intensity_scale)) {
    a <- intensity_scale[1]; b <- intensity_scale[2]
    s <- torch::torch_rand(c(B, 1, 1, 1), device = device) * (b - a) + a
    x <- x * s
  }
  if (noise_sd > 0) {
    x <- x + torch::torch_randn_like(x) * noise_sd
    x <- x$clamp(min = 0)
  }
  if (rt_shift > 0 || cv_shift > 0) {
    dr <- if (rt_shift > 0) as.integer(sample(-rt_shift:rt_shift, B, replace = TRUE)) else rep(0L, B)
    dc <- if (cv_shift > 0) as.integer(sample(-cv_shift:cv_shift, B, replace = TRUE)) else rep(0L, B)
    x_aug <- torch::torch_zeros_like(x)
    for (i in 1:B) {
      r <- dr[i]; c <- dc[i]
      r_src1 <- max(1L, 1L - r); r_src2 <- min(H, H - r)
      r_dst1 <- max(1L, 1L + r); r_dst2 <- min(H, H + r)
      c_src1 <- max(1L, 1L - c); c_src2 <- min(W, W - c)
      c_dst1 <- max(1L, 1L + c); c_dst2 <- min(W, W + c)
      if (r_src1 <= r_src2 && c_src1 <= c_src2) {
        x_aug[i, 1, r_dst1:r_dst2, c_dst1:c_dst2] <-
          x[i, 1, r_src1:r_src2, c_src1:c_src2]
      }
    }
    x <- x_aug
  }
  x
}

#' Residual block used by encoder and tiny ResNet variants
#'
#' Two 3x3 convs with batch norm and a skip connection; optionally
#' downsamples via a 1x1 conv when `stride != 1` or channel counts differ.
#'
#' @keywords internal
#' @export
res_block <- torch::nn_module(
  initialize = function(in_ch, out_ch, stride = 1) {
    self$conv1 <- torch::nn_conv2d(in_ch, out_ch, kernel_size = 3, stride = stride,
                                    padding = 1, bias = FALSE)
    self$bn1   <- torch::nn_batch_norm2d(out_ch)
    self$conv2 <- torch::nn_conv2d(out_ch, out_ch, kernel_size = 3, stride = 1,
                                    padding = 1, bias = FALSE)
    self$bn2   <- torch::nn_batch_norm2d(out_ch)
    if (stride != 1 || in_ch != out_ch) {
      self$down <- torch::nn_sequential(
        torch::nn_conv2d(in_ch, out_ch, kernel_size = 1, stride = stride, bias = FALSE),
        torch::nn_batch_norm2d(out_ch)
      )
    } else {
      self$down <- NULL
    }
  },
  forward = function(x) {
    identity <- x
    out <- self$conv1(x) |> self$bn1() |> torch::nnf_relu()
    out <- self$conv2(out) |> self$bn2()
    if (!is.null(self$down)) identity <- self$down(identity)
    torch::nnf_relu(out + identity)
  }
)
