# Select peak apexes by non-maximum suppression

A pixel is a candidate peak center when it is above `eps` and is the
maximum of the window of pixels closer than `min_sep_rt` rows *and*
`min_sep_cv` columns to it (non-maximum suppression). Candidates are
then accepted greedily by intensity under the same separation rule,
which only matters for ties (flat-topped peaks), and the strongest
`top_k` are returned. Every returned center is therefore a local
maximum, and no two are closer than the separation window. An isolated
non-zero pixel (all 8 neighbours zero, as dust-floored noise speckles
are) is noise, not a peak, and is never a center.

## Usage

``` r
pick_peak_centers(
  Z,
  top_k = 30,
  eps = NULL,
  min_sep_rt = 8,
  min_sep_cv = 2,
  method = c("nms", "greedy")
)
```

## Arguments

- Z:

  Intensity matrix.

- top_k:

  Maximum number of peaks to return.

- eps:

  Threshold below which pixels are not considered peak candidates. If
  `NULL`, uses
  [`robust_eps()`](https://mljaniczek.github.io/classydms/reference/robust_eps.md).

- min_sep_rt, min_sep_cv:

  Minimum pixel separation between peaks: two centers are allowed only
  if they are at least `min_sep_rt` rows *or* `min_sep_cv` columns
  apart.

- method:

  `"nms"` (default) or `"greedy"` (legacy), see Details.

## Value

Integer matrix with two columns (`r`, `c`) giving peak indices,
strongest first.

## Details

`method = "greedy"` reproduces the pre-0.1.0 behaviour: every pixel
above `eps`, strongest first, is accepted when it is far enough from the
centers already accepted, whether or not it is a local maximum. On broad
peaks and ridges that places a "center" every `min_sep_rt` rows along
the peak and on its flanks. Kept only to reproduce old peak tables.
