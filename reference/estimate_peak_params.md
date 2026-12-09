# Estimate peak parameter distributions from real GC-DMS samples

Pools all samples (cases and controls together; no labels used) and
extracts empirical distributions of: number of peaks per sample, peak
locations (as fractions of image dimensions), peak widths (sigma_RT,
sigma_CV) measured at `frac_height` height and converted to Gaussian
sigmas, peak intensities, and the background noise. Widths are fitted to
log-normal distributions.

## Usage

``` r
estimate_peak_params(
  Z_list,
  Z_pretrim_list = NULL,
  time_axes = NULL,
  cv_axes = NULL,
  top_k = 150,
  frac_height = 0.25,
  min_sep_rt = 8,
  min_sep_cv = 2,
  grid = NULL,
  max_radius_rt = 30L,
  max_radius_cv = 10L,
  peak_detection = c("nms", "greedy"),
  verbose = TRUE
)
```

## Arguments

- Z_list:

  List of trimmed intensity matrices (real data), in the units synthetic
  images should have before normalization (floored, unnormalized; see
  Details on noise).

- Z_pretrim_list:

  Optional list of pre-dust-threshold matrices.

- time_axes, cv_axes:

  Optional per-sample RT (seconds) and CV (volts) axes; supplied by
  `grid` when given.

- top_k:

  Maximum peaks to detect per sample (default 150).

- frac_height:

  Fraction of peak height defining the width (default 0.25; 0.5
  corresponds to FWHM).

- min_sep_rt, min_sep_cv:

  Minimum pixel separation between peaks.

- grid:

  Optional
  [`dms_grid()`](https://mljaniczek.github.io/classydms/reference/dms_grid.md)
  every matrix in `Z_list` was resampled onto
  ([`resample_to_grid()`](https://mljaniczek.github.io/classydms/reference/resample_to_grid.md)).
  Supplies `time_axes` / `cv_axes` for every sample, requires each
  matrix to be exactly `grid$H x grid$W`, and is recorded on the result
  so catalogs and generators place peaks from seconds / volts through
  it.

- max_radius_rt, max_radius_cv:

  Furthest a half-height crossing is searched for either side of the
  apex (default 30 rows, 10 columns; real GC-DMS peaks are about sigma 8
  rows, FWHM 19).

- peak_detection:

  `"nms"` (default) or `"greedy"` (pre-0.1.0 behaviour, for reproducing
  old peak tables only); see
  [`pick_peak_centers()`](https://mljaniczek.github.io/classydms/reference/pick_peak_centers.md).

- verbose:

  Whether to print diagnostic messages (default TRUE).

## Value

A list of fitted distributions and raw observation vectors, suitable for
passing to
[`generate_one_synthetic()`](https://mljaniczek.github.io/classydms/reference/generate_one_synthetic.md)
or
[`generate_synthetic_dataset()`](https://mljaniczek.github.io/classydms/reference/generate_synthetic_dataset.md).
Fields `rt_loc_raw`, `cv_loc_raw`, `sigma_rt_raw`, `sigma_cv_raw`, and
`intensity_raw` are parallel per-peak vectors; `sample_idx_raw` gives
the 1-based index of the source sample for each peak (parallel to the
other `*_raw` vectors), and `sample_names` is `names(Z_list)` for
lookup. `data_dims` is an `n_samples x 2` matrix (`rows`, `cols`) of
each sample's matrix dims, which the generators use to place fraction
positions on a centre-padded canvas. These enable per-sample analyses
(e.g. sample-level shift/clustering) without changing existing callers.
`sigma_rt_raw` / `sigma_cv_raw` may be `NA` (width not measurable).
`noise` is a list with `model = "zero_inflated"`, `p_nonzero`, `probs`,
`quantiles`, `n_background`, `n_nonzero`, and the legacy `mean` / `sd`
of the non-zero background values.

## Details

**Peaks** are the local maxima found by
[`pick_peak_centers()`](https://mljaniczek.github.io/classydms/reference/pick_peak_centers.md):
non-maximum suppression within `min_sep_rt` rows and `min_sep_cv`
columns, strongest `top_k` kept. `peak_detection = "greedy"` restores
the pre-0.1.0 detector, which also accepted non-maximum pixels on the
flanks of broad peaks.

**Widths** are interpolated `frac_height` crossings either side of the
apex
([`peak_width_at()`](https://mljaniczek.github.io/classydms/reference/peak_width_at.md)),
searched up to `max_radius_rt` rows and `max_radius_cv` columns, and
converted to a Gaussian sigma for that height
(`width / (2 sqrt(2 log(1 / frac_height)))`). A peak with no crossing on
an axis (search radius or image edge reached, or the profile rises into
a taller peak) gets `NA` on that axis; it stays in the per-peak vectors,
and catalog building and the generators skip its widths. The verbose
output reports the NA rate. If `Z_pretrim_list` is provided
(pre-dust-threshold matrices), widths are measured on it, so flanks the
dust threshold zeroed out still count.

**Noise** is measured on the background: every pixel outside 1.5x each
peak's width either side of its apex (the search radius when the width
is `NA`). After baseline clipping and the dust floor most of it is
exactly zero, so `noise` records the share of background pixels that are
non-zero (`p_nonzero`) and the quantiles of the non-zero values
(`quantiles` at `probs`), in the units of `Z_list`. Estimate on the
matrices the generators should resemble before normalization (floored,
unnormalized).
