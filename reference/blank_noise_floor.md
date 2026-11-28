# Floor for the Additive Noise Term from the Blank Wells

`sigma_add` is learned mainly from the lowest standards and can collapse
towards 0 when they say little about it; the lowest standards then get
very large weights and the LLOQ looks better than the data support. The
blank wells measure the zero-analyte noise directly, so a fraction of
their spread is a safe lower bound. The blanks are not part of the fit:
the floor only acts when the standards alone would put `sigma_add` below
it.

## Usage

``` r
blank_noise_floor(
  blanks,
  response_var,
  k = 0.5,
  curve_col = "curve_id",
  include_col = "included",
  well_col = "well",
  standards = NULL,
  std_response_var = response_var,
  min_pairs = 5L
)
```

## Arguments

- blanks:

  Data frame of blank wells on the RAW response scale, or NULL.

- response_var:

  Character. Raw response column.

- k:

  Numeric. Fraction of the blank SD used as the floor. Default 0.5
  (blank buffer and low-standard diluent are close but not identical).

- curve_col:

  Character. Plate/curve column. Default `"curve_id"`.

- include_col:

  Character. Logical include column; absent = all rows.

- well_col:

  Character or NULL. Rows repeated for the same (curve, well) are
  counted once. Default `"well"` (ignored if absent).

- standards:

  Data frame or NULL. The standards on the same RAW scale, with
  `curve_col` (and `include_col` if present). When given, blanks at or
  above their plate's lowest included standard are left out.

- std_response_var:

  Character. Response column of `standards`. Default `response_var`.

- min_pairs:

  Integer. Fewest within-plate blank pairs for a floor. Default 5; fewer
  gives `floor = NA`.

## Value

List `floor` (raw units; NA when not estimable), `blank_sd`, `n_pairs`,
`n_blanks` (used), `n_excluded` (blanks at or above the lowest
standard), `n_curves`, `k`.

## Details

**Which blanks count.** A blank well that reads at or above the lowest
included standard of its plate cannot be background (on ELISA project
118 most "blank" wells of two studies carried signal up to 2 OD); with
`standards` given, such wells are left out.

**Spread.** The median of the absolute differences between blanks of the
same plate, scaled to an SD
(`median |x_i - x_j| / (sqrt(2) * qnorm(0.75))`). It is within-plate
(plate-to-plate shifts of the blank level do not count) and robust: with
two blanks per plate, one bad well spoils only its own plate's
difference, not the pooled value. Blank subtraction and the response
offset shift the blanks but do not change this spread.
