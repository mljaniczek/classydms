# Changelog

## classydms 0.1.0

Peak and noise estimation now match what real samples look like. Rebuild
peak params and catalogs
([`estimate_peak_params()`](https://mljaniczek.github.io/classydms/reference/estimate_peak_params.md),
then
[`build_universal_catalog()`](https://mljaniczek.github.io/classydms/reference/build_universal_catalog.md)
/
[`build_peak_catalog()`](https://mljaniczek.github.io/classydms/reference/build_peak_catalog.md))
to pick this up; require it with
`packageVersion("classydms") >= "0.1.0"`.

### Breaking changes to estimated peak params and catalogs

- **Peak detection**
  ([`pick_peak_centers()`](https://mljaniczek.github.io/classydms/reference/pick_peak_centers.md),
  used by
  [`estimate_peak_params()`](https://mljaniczek.github.io/classydms/reference/estimate_peak_params.md)
  and
  [`qc_features()`](https://mljaniczek.github.io/classydms/reference/qc_features.md))
  now returns local maxima only: non-maximum suppression within
  `min_sep_rt` rows and `min_sep_cv` columns, strongest `top_k` kept.
  Isolated single non-zero pixels (dust-floored noise speckles) are not
  peaks. The old detector accepted any pixel far enough from the centers
  already accepted, so on broad peaks and ridges it placed a “center”
  every `min_sep_rt` rows and on the flanks: on six asthma samples with
  `top_k = 2500` it found 658-1066 centers per sample, 15-20% of them
  local maxima; now 108-150, all local maxima.
  `estimate_peak_params(peak_detection = "greedy")` and
  `pick_peak_centers(method = "greedy")` keep the old detector for
  reproducing old peak tables only.
- **Peak widths** are interpolated `frac_height` crossings either side
  of the apex, searched up to `max_radius_rt = 30` rows and
  `max_radius_cv = 10` columns (new
  [`estimate_peak_params()`](https://mljaniczek.github.io/classydms/reference/estimate_peak_params.md)
  arguments), and converted to sigma with the factor for that height. A
  peak with no crossing on an axis gets `NA` there instead of a
  substitute width; the verbose output reports the NA rate, catalog
  building drops NA widths from `sigma_*_obs`, and
  [`generate_one_synthetic()`](https://mljaniczek.github.io/classydms/reference/generate_one_synthetic.md)
  /
  [`holdout_biomarkers()`](https://mljaniczek.github.io/classydms/reference/holdout_biomarkers.md)
  draw only peaks with measurable widths. Before, widths were
  whole-pixel counts capped at 7 rows x 3 columns, and in practice never
  even that:
  [`peak_width_at()`](https://mljaniczek.github.io/classydms/reference/peak_width_at.md)
  returned names `rt.r` / `cv.c` (inherited from the apex indices), so
  `w["rt"]` was `NA` and every width came from a monotone-descent
  fallback capped at 4 rows / 2 columns either side. That gave the
  pile-ups at 5 and 9 rows (one or both sides walked to the cap) and 3
  and 5 columns.
- `frac_height` other than 0.5 now converts with its own factor
  (`width / (2 sqrt(2 log(1 / frac_height)))`). The default 0.25 used
  the half-height factor, which overstated sigma by 41%.
- **Noise** is a zero-inflated model of the background after peaks are
  masked out: `noise$p_nonzero` (share of background pixels that are
  non-zero) and `noise$quantiles` at `noise$probs` (distribution of the
  non-zero values), plus `n_background`, `n_nonzero`,
  `model = "zero_inflated"`, and `mean` / `sd` of the non-zero values.
  Before, only `mean` / `sd` of the positive background were stored
  (zeros dropped) and every generator added `abs(rnorm(mean, sd))` to
  every pixel: with the 606-sample universal catalog’s noise that made
  ~63% of pixels clear a 0.01 floor, against 13-14% of real pixels,
  peaks included. Generators now draw the non-zero pixels first, then
  their values. `noise_scale` scales the non-zero values, not the share
  of non-zero pixels.
- [`merge_peak_params()`](https://mljaniczek.github.io/classydms/reference/merge_peak_params.md)
  (and so
  [`build_universal_catalog()`](https://mljaniczek.github.io/classydms/reference/build_universal_catalog.md))
  pools the noise over all cohorts instead of keeping the first
  cohort’s.
- Catalogs and peak params without `noise$p_nonzero` still generate,
  with the old noise and a once-per-session warning.

### New features

- [`generate_noisy_pretrain_sample()`](https://mljaniczek.github.io/classydms/reference/generate_noisy_pretrain_sample.md)
  and
  [`pretrain_denoising_online()`](https://mljaniczek.github.io/classydms/reference/pretrain_denoising_online.md)
  gain a prevalence-weighted draw for the variable layer:
  `variable_config$draw = "prevalence"` fires each eligible compound
  independently with probability `min(1, prevalence * prevalence_scale)`
  (`prevalence_scale` defaults to 1), so per-compound frequencies and
  the expected count per image follow the catalog. In this mode
  `n_per_sample` is an optional per-sample cap (default: no cap). The
  default `draw = "uniform"` reproduces earlier output exactly for the
  same seed.
- New `anchor_draw = "prevalence"` argument fires each anchor with
  probability `prevalence * (1 - anchor_dropout)` instead of always
  (default `anchor_draw = "all"`, unchanged behaviour).
- [`pretrain_denoising_online()`](https://mljaniczek.github.io/classydms/reference/pretrain_denoising_online.md)
  checks the draw settings at entry and records `anchor_draw`,
  `variable_draw` and `variable_prevalence_scale` in the manifest
  `hyperparams`.

### Performance

- `pretrain_denoising_online(num_workers > 1)` no longer re-sends its
  state to the workers every batch. Each batch used to export closures
  defined inside the function, which serialise the whole function frame
  (catalog, `val_real`, model, optimiser; under
  [`do.call()`](https://rdrr.io/r/base/do.call.html) the catalog and
  `val_real` twice). That came to ~0.2 GiB per future with 2 `val_real`
  samples and ~0.5 GiB with 30, above future’s default 500 MiB
  `future.globals.maxSize`. Workers are now persistent PSOCK processes
  that receive the catalog and layer settings once per run; each batch
  sends only the per-sample augmentation specs and seeds (KB to a few
  MB). On the 1734-compound universal catalog (1504 x 96, batch 32, 4
  workers, MPS) peak resident memory of main + workers fell from 7.2 GB
  to 4.2 GB and worker memory no longer saw-tooths.
- Peak rendering in
  [`generate_one_synthetic_from_catalog()`](https://mljaniczek.github.io/classydms/reference/generate_one_synthetic_from_catalog.md)
  and
  [`generate_one_synthetic()`](https://mljaniczek.github.io/classydms/reference/generate_one_synthetic.md)
  adds each peak in place instead of copying the whole H x W canvas per
  peak: ~4x faster per image (0.43 s to 0.10 s on the realistic recipe)
  with identical output.
- Together: 6 steps of the realistic recipe at batch 32 with 4 workers
  went from 75 s to 19 s.

### Behaviour changes

- `pretrain_denoising_online(num_workers > 1)` no longer sets (or
  restores) the global
  [`future::plan()`](https://future.futureverse.org/reference/plan.html);
  it dispatches with
  [`parallel::clusterApply()`](https://rdrr.io/r/parallel/clusterApply.html).
  The per-sample L’Ecuyer-CMRG streams are the ones
  `future_lapply(future.seed = TRUE)` assigned, so batches are
  bit-for-bit the same as before for a fixed `seed`, serial and
  parallel. `future.apply` moved from Imports to Suggests.
- Parallel workers run the installed classydms; a warning now says so
  when it differs from the code loaded in the session (e.g. under
  `devtools::load_all()`).

### Documentation

- `contamination_config` docs now note that the default
  `intensity_range = c(0.1, 0.5)` and exclusion boxes are much brighter
  and wider than real off-catalog peaks (median normalised intensity
  about 0.014 on a 606-sample universal catalog).

### Bug fixes

- [`pretrain_denoising_online()`](https://mljaniczek.github.io/classydms/reference/pretrain_denoising_online.md)
  with `contamination_schedule` no longer fails (“non-finite pixels”)
  when `contamination_config` omits `n_per_sample` or `intensity_range`.
  The light regime scaled the missing value (`NULL * 0.3` is
  `numeric(0)`), so the generator’s defaults never applied; they are now
  filled in before scaling.

- [`generate_noisy_pretrain_sample()`](https://mljaniczek.github.io/classydms/reference/generate_noisy_pretrain_sample.md):
  `variable_config$exclude_anchors` now excludes every compound in
  `anchor_ids`, not just the anchors that survived
  `anchor_draw = "prevalence"` / `anchor_dropout` this sample. Before, a
  dropped anchor whose prevalence fell inside
  `variable_config$prevalence_range` got a second chance in the variable
  layer, so with both draws on `"prevalence"` an anchor of prevalence
  `p` fired with probability `1 - (1 - p)^2` instead of `p` (uniform
  mode with `anchor_dropout > 0` leaked too, by less). **Output
  changes** for the same seed whenever anchors are thinned and the
  variable range covers them; output with no thinning, or with a
  variable range below every anchor, is bit-for-bit unchanged. The
  returned `anchor_ids` are still the anchors that fired.

- The uniform variable draw no longer misbehaves when exactly one
  compound is eligible ([`sample()`](https://rdrr.io/r/base/sample.html)
  on a length-1 vector sampled from `1:id` instead of returning the id).
