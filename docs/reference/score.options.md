# Available benefit score models and penalties

Lists compatible specifications for
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
without estimating weights, fitting a model or using the outcome.

## Usage

``` r
score.options(
  trt = NULL,
  n.trts = NULL,
  loss = NULL,
  model = NULL,
  penalty = NULL,
  method = c("weighting", "a_learning"),
  screen = NULL,
  flip = NULL,
  select = NULL,
  weights = NULL,
  target = c("population", "overlap"),
  correction = NULL,
  score.formula = NULL,
  group = NULL,
  alpha = NULL
)
```

## Arguments

- trt:

  Treatment vector. Unused factor levels are omitted.

- n.trts:

  Alternatively, the number of treatments. Omit both arguments to list
  the options for any number of treatments.

- loss:

  Short loss name or a full name from
  [personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md).

- model, penalty, screen, flip, select:

  Model, penalty, linear screening, reversal of treatment labels and
  additive model selection as in
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).
  A null argument leaves the choice unrestricted.

- method:

  Method of adjustment for treatment assignment.

- weights:

  A vector or function indicating the use of balancing weights. Only the
  presence of this argument is used.

- target:

  Target population for propensity score weighting.

- correction:

  Restrict the results to fits supporting the specified linear
  augmentation, `"pilot"` or `"zero"`.

- score.formula, group:

  As in
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).
  Either argument restricts the results to scalar angle fits with group
  penalties.

- alpha:

  Mixing parameter for the elastic net. Linear and multivariate fits
  allow values from zero (ridge) to one (lasso or group lasso). For
  scalar group penalties use a positive value up to one. For scalar
  ridge fits specify `penalty = "ridge"` and omit `alpha`.

## Value

A data frame with one row per compatible model and penalty. `id` is the
full loss name. `arms` gives the number of treatments and `methods`
indicates whether both weighting and A-learning are available for two
treatments. Only weighting is available for three or more treatments.
`alpha` gives the mixing parameter used by default for the indicated
penalty or the supplied value. `correction` and `formula` indicate
support for linear augmentation and `score.formula`. Empty strings
indicate inapplicable options. A valid design with no matching models
gives zero rows.

## See also

[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)

## Examples

``` r
score.options(n.trts = 3, loss = "logistic")[c("model", "penalty", "id")]
#>    model     penalty                        id
#> 1 linear       lasso       logistic_loss_lasso
#> 2 linear       ridge       logistic_loss_lasso
#> 3 linear elastic_net       logistic_loss_lasso
#> 4    gam                     logistic_loss_gam
#> 5  angle       ridge       logistic_loss_angle
#> 6  angle group_lasso logistic_loss_group_angle
#> 7  angle   group_net logistic_loss_group_angle
score.options(n.trts = 3, loss = "squared", penalty = "group_lasso")
#>      loss        model     penalty screen  flip arms   methods
#> 1 squared multivariate group_lasso        FALSE   3+ weighting
#> 2 squared        angle group_lasso        FALSE   3+ weighting
#>                    id alpha correction formula
#> 1       sq_loss_angle     1      FALSE   FALSE
#> 2 sq_loss_group_angle     1      FALSE    TRUE
score.options(n.trts = 2, method = "a_learning", model = "gam")
#>       loss model penalty screen  flip arms methods                      id
#> 1  squared   gam          lasso FALSE    2    both       sq_loss_lasso_gam
#> 2  poisson   gam          lasso FALSE    2    both  poisson_loss_lasso_gam
#> 3 logistic   gam          lasso FALSE    2    both logistic_loss_lasso_gam
#> 4  squared   gam           none FALSE    2    both             sq_loss_gam
#> 5  poisson   gam           none FALSE    2    both        poisson_loss_gam
#> 6 logistic   gam           none FALSE    2    both       logistic_loss_gam
#>   alpha correction formula
#> 1    NA      FALSE   FALSE
#> 2    NA      FALSE   FALSE
#> 3    NA      FALSE   FALSE
#> 4    NA      FALSE   FALSE
#> 5    NA      FALSE   FALSE
#> 6    NA      FALSE   FALSE
```
