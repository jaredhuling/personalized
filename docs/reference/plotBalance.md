# Covariate balance and weight variability by treatment

Compares covariate balance before and after weighting and displays the
effective sample size and concentration of the weights.

## Usage

``` r
plotBalance(
  x,
  type = c("covariates", "terms", "energy", "kernel", "ess", "max.weight", "tradeoff",
    "constraints"),
  comparison = c("target", "pairwise"),
  reference = NULL,
  top = NULL,
  connect = FALSE
)
```

## Arguments

- x:

  A result from
  [`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md),
  a fitted
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  model with `retcall = TRUE`, or a named list of such objects. A list
  can represent different weighting procedures, values of a tuning
  parameter or groups defined by recommended treatment.

- type:

  Quantity to display. See Details.

- comparison:

  Compare each treatment with the target population (`"target"`) or each
  pair of treatments (`"pairwise"`). Effective sample sizes, maximum
  weights and the comparison of balance with effective sample size are
  defined by treatment.

- reference:

  Optional nonnegative location of a vertical reference line on the
  horizontal axis, in the units of the displayed statistic.

- top:

  For covariates, terms and constraints, number of rows to retain, in
  decreasing order of the largest difference after weighting across
  panels. The default displays all rows.

- connect:

  With `type = "tradeoff"`, join points for each treatment in list
  order. Use for an ordered sequence of tuning parameters evaluated on
  the same sample with the same target and covariates.

## Value

A `ggplot` object. The data used in the plot are in its `data`
component.

## Details

- `"covariates"`:

  Absolute standardized differences in means. For a fitted model the
  default uses the original covariates.

- `"constraints"`:

  Absolute standardized differences and the bounds specified for stable
  or entropy balancing. By default all requested comparisons appear.
  Specify `comparison` to restrict the display to target or pairwise
  differences. Requires full-sample results with stored bounds.

- `"terms"`:

  Largest absolute standardized difference over linear combinations of
  columns in each term. A fitted model supplies its score terms. For
  other comparisons use `formula`, `group` or `score = TRUE` in
  [`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md).

- `"energy"`, `"kernel"`:

  Energy distance or squared maximum mean discrepancy for a Gaussian
  kernel. Supply a fitted model or request these statistics in
  [`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md).
  The distance calculations require quadratic storage.

- `"ess"`:

  Number of patients and effective sample size \\(\sum_i w_i)^2 / \sum_i
  w_i^2\\ within each treatment.

- `"max.weight"`:

  Largest share of the total weight in each treatment, expressed as a
  percentage. Before weighting this is \\100/n_a\\ for a treatment
  received by \\n_a\\ patients.

- `"tradeoff"`:

  Effective sample size against the largest absolute standardized
  difference from the target among nonconstant columns after weighting.
  Each point represents one treatment in one analysis. The comparison
  uses column differences even for a grouped basis. The plot does not
  use outcomes to select a weighting procedure.

Both stages use the same target distribution. A bound on differences
from the target generally allows twice that difference between
treatments. A bound for individual columns need not hold for their
linear combinations. Undefined comparisons have no point. A list element
with zero target mass (`NULL`) is omitted with a warning.

## See also

[`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md),
[`create.balancing.function`](https://jaredhuling.org/personalized/reference/create.balancing.function.md),
[`check.overlap`](https://jaredhuling.org/personalized/reference/check.overlap.md)

## Examples

``` r
x <- cbind(age = c(30, 40, 50, 40, 50, 60), z = c(0, 0, 1, 0, 1, 1))
a <- rep(0:1, each = 3)
d <- covariate.balance(x, a, weights = c(1, 1, 2, 2, 1, 1))
plotBalance(d)

plotBalance(d, type = "ess")

plotBalance(list(Equal = covariate.balance(x, a), Weighted = d),
            type = "tradeoff")
```
