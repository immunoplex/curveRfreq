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
  min_df = 3L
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

- min_df:

  Integer. Fewest pooled degrees of freedom for a floor. Default 3;
  fewer gives `floor = NA`.

## Value

List `floor` (raw units; NA when not estimable), `blank_sd`, `df`,
`n_blanks`, `n_curves`, `k`.

## Details

The spread is the pooled **within-curve** SD (plate-to-plate shifts of
the blank level do not count):
`sqrt(sum_p sum_i (x_pi - mean_p)^2 / sum_p (n_p - 1))`. Blank
subtraction and the response offset shift the blanks but do not change
this SD.
