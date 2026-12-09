# Generate one synthetic sample from a peak catalog

For each compound in the catalog, a `Bernoulli(prevalence)` draw decides
whether the compound "fires" in this sample. If it fires, a 2-D Gaussian
peak is placed at `compound$rt_loc, compound$cv_loc` with morphology
bootstrapped from the compound's observed
`(sigma_rt, sigma_cv, intensity)` triples. Per-peak location and size
jitter apply on top. Folded-Normal noise is added at the end when
`add_noise = TRUE`.

## Usage

``` r
generate_one_synthetic_from_catalog(
  catalog,
  H,
  W,
  add_noise = TRUE,
  size_jitter = 0.15,
  location_jitter_rt = 2,
  location_jitter_cv = 1,
  noise_scale = 1,
  prevalence_override = NULL,
  intensity_mult = NULL,
  compound_ids = NULL,
  peak_shape = c("gaussian", "emg", "mix"),
  emg_tau_range = c(0.2, 0.8),
  emg_mix_prob = 0.3
)
```

## Arguments

- catalog:

  A `peak_catalog` object from
  [`build_peak_catalog()`](https://mljaniczek.github.io/classydms/reference/build_peak_catalog.md).

- H, W:

  Output image dimensions in pixels.

- add_noise:

  Whether to add background noise (see `noise_scale`).

- size_jitter:

  Per-peak log-Normal size scale factor SD.

- location_jitter_rt, location_jitter_cv:

  Per-peak location jitter SD (pixels).

- noise_scale:

  Multiplier on the background noise values. With the zero-inflated
  noise model (catalogs built with classydms \>= 0.1.0) it scales the
  non-zero values, not the share of pixels that are non-zero; with
  legacy noise (`noise$mean` / `noise$sd` only) it scales the SD.
  Default `1.0`.

- prevalence_override:

  Optional named numeric vector mapping `compound_id` (as character) to
  a replacement prevalence. Not present compounds use the catalog's own
  prevalence.

- intensity_mult:

  Optional named numeric vector mapping `compound_id` (as character) to
  an amplitude multiplier applied when the compound fires. Defaults to
  `1.0` for unlisted compounds.

- compound_ids:

  Optional integer vector of compound_ids to include; `NULL` (default)
  uses every catalog compound.

- peak_shape:

  One of `"gaussian"` (default), `"emg"`, or `"mix"`. Selects the
  per-peak shape family:

  - `"gaussian"` – symmetric Gaussian on both axes. Preserves previous
    behavior exactly.

  - `"emg"` – bi-Gaussian along RT (symmetric on the left of the peak
    center, tail-stretched on the right). CV stays symmetric.
    Approximates the asymmetric shape of real GC peaks (sharp leading
    edge, gentle trailing edge). Tau (right-side widening factor) drawn
    per peak from `emg_tau_range`.

  - `"mix"` – per peak, Bernoulli(`emg_mix_prob`) picks EMG; otherwise
    Gaussian. Gives a natural mix of symmetric and asymmetric peaks per
    sample. Recommended when transitioning from pure-Gaussian to EMG
    since real cohorts have both.

- emg_tau_range:

  Length-2 numeric range for the EMG tau parameter (right-side sigma
  widening factor). Default `c(0.2, 0.8)` corresponds to right side
  20-80% wider than left. Drawn per peak uniformly.

- emg_mix_prob:

  Probability of EMG shape per peak in `"mix"` mode. Default `0.3`.

## Value

List with `clean` (H x W), `noisy` (H x W, `= clean` when
`add_noise = FALSE`), and `fired` (logical vector of length
`nrow(catalog$compounds)` indicating which compounds actually appeared
in this sample).

## Details

Compared to
[`generate_one_synthetic()`](https://mljaniczek.github.io/classydms/reference/generate_one_synthetic.md),
the catalog version reflects the real-data property that the same
compound positions appear across many samples. Which specific compounds
appear per sample is random (via Bernoulli), but the compound
*identities* and positions are shared across all synthetic samples.
