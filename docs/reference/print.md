# Printing results for fitted subgroup identification models

Prints results for estimated subgroup treatment effects

Prints summary results for estimated subgroup treatment effects

## Usage

``` r
# S3 method for class 'subgroup_fitted'
print(x, digits = max(getOption("digits") - 3, 3), ...)

# S3 method for class 'subgroup_validated'
print(
  x,
  digits = max(getOption("digits") - 3, 3),
  sample.pct = FALSE,
  which.quant = NULL,
  ...
)

# S3 method for class 'subgroup_summary'
print(x, p.value = 0.001, digits = max(getOption("digits") - 3, 3), ...)
```

## Arguments

- x:

  a fitted object from either `fit.subgroup`, `validate.subgroup`, or
  [`summarize.subgroups()`](https://jaredhuling.org/personalized/reference/summarize.subgroups.md)

- digits:

  minimal number of significant digits to print.

- ...:

  further arguments passed to or from
  [`print.default`](https://rdrr.io/r/base/print.default.html).

- sample.pct:

  If `TRUE`, subgroup sizes are expressed as percentages of the test
  sample. The default displays counts.

- which.quant:

  Indices of the quantile cutoffs to display. For example, if
  `benefit.score.quantiles = c(0.25, 0.5, 0.75)` in
  [`validate.subgroup()`](https://jaredhuling.org/personalized/reference/validate.subgroup.md),
  then `which.quant = c(1, 3)` displays results for the 25th and 75th
  percentiles of the benefit score.

- p.value:

  a p-value threshold for mean differences below which covariates will
  be displayed. P-values are adjusted for multiple comparisons by the
  Hommel approach. For example, setting `p.value = 0.05` will display
  all covariates that have a significant difference between subgroups
  with p-value less than 0.05. Defaults to 0.001.

## See also

[`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
for function which creates validation results and
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
for function which fits subgroup identification models.

[`summarize.subgroups`](https://jaredhuling.org/personalized/reference/summarize.subgroups.md)
for function which summarizes subgroup covariate values
