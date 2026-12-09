# Measure peak width at a fraction of peak height (FWHM-style)

Walks outward from a peak apex along its row and column until the
intensity first drops below `frac_height` times the apex value, and
interpolates the crossing between the last pixel at or above that level
and the first one below it (in log intensity, which is exact for a
Gaussian flank; linearly when the outer pixel is zero). The width along
each axis is the distance between its two crossings, in (fractional)
pixels.

## Usage

``` r
peak_width_at(
  Z,
  r0,
  c0,
  frac_height = 0.5,
  eps = 0,
  max_radius_rt = 30L,
  max_radius_cv = 10L
)
```

## Arguments

- Z:

  Intensity matrix.

- r0, c0:

  Peak apex indices (1-based).

- frac_height:

  Fraction of peak height defining the width boundary (default 0.5,
  i.e., FWHM).

- eps:

  Apex floor: apexes at or below it give `NA` widths.

- max_radius_rt, max_radius_cv:

  Furthest a crossing is searched for on each side of the apex, in
  pixels (defaults 30 rows, 10 columns).

## Value

Named numeric vector `c(rt = , cv = )` of widths in pixels.

## Details

A side has no crossing, and the width on that axis is `NA`, when the
walk reaches the image edge or `max_radius_*` pixels first, or meets a
pixel taller than the apex (the profile runs into a taller peak). `NA`
means "not measurable", never a substitute width.
