# Comparison of treatment rules with a common reference

Estimates differences in mean outcomes under several fixed treatment
rules relative to a common reference rule. All comparisons pertain to
the same evaluation population or prespecified subgroup.

## Usage

``` r
policy.compare(
  y,
  trt,
  rules,
  pi.x = NULL,
  outcome.mean = NULL,
  reference = names(rules)[1L],
  conf.level = 0.95,
  newx = NULL,
  weights = NULL,
  target.weights = NULL,
  subgroup = NULL,
  match.id = NULL,
  balance = FALSE,
  inference = c("auto", "population", "conditional"),
  adjust = c("bonferroni", "none")
)
```

## Arguments

- y:

  Vector of finite numeric outcomes in the evaluation sample.

- trt:

  Treatments received. The order is given by the observed factor levels
  or, for other vectors, the sorted values.

- rules:

  Named list of at least two rules. Each entry is a treatment level, a
  vector of recommendations in evaluation sample order or a
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  model estimated in an independent sample.

- pi.x:

  Assignment probabilities in the evaluation sample. For two treatments
  a scalar or vector refers to the second treatment level. For any
  number of treatments a matrix has one column per treatment, preferably
  named by treatment. Alternatively, supply a function from
  [`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
  with known probabilities or `crossfit = TRUE`. Supply exactly one of
  `pi.x` and `weights`.

- outcome.mean:

  Optional treatment-specific predictions, an independently fitted
  outcome regression or a cross-fitting function as in
  [`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md).
  The same predictions are used for all rules. Omitting this argument
  specifies unaugmented estimation, including when individual rules
  contain fitted outcome models.

- reference:

  Name of the reference rule. The default is the first rule.

- conf.level:

  Confidence level for the family of comparisons with Bonferroni
  adjustment or for each comparison with `adjust = "none"`. Use `NULL`
  for point estimates alone.

- newx:

  Evaluation covariate matrix in training order. Required for a fitted
  rule, nuisance model fitting or prediction, a balancing weight
  function or balance assessment.

- weights:

  Nonnegative balancing weights for the observed treatments or a
  function of `x` and `trt` returning these weights. The function
  receives the full evaluation covariate matrix `newx` and treatment
  assignments once. Weight construction must exclude outcomes. The
  function may also accept `match.id` and `target.weights` and return a
  list as in
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).

- target.weights:

  Nonnegative weights specifying the target distribution of covariates
  when using `weights`. The default assigns equal mass to all patients.
  Each treatment group should be balanced to this same target.

- subgroup:

  Logical indicator of membership in a prespecified subgroup defined by
  baseline covariates. By default all patients are included.

- match.id:

  Matched set identifiers for cross-fitting an outcome regression in the
  evaluation sample or for the weight function. Members of a set remain
  together during cross-fitting.

- balance:

  With `TRUE`, use
  [`cobalt::bal.tab()`](https://ngreifer.github.io/cobalt/reference/bal.tab.html)
  to assess balance within each recommendation group. Alternatively,
  supply a named list of options for `stats`, `thresholds`, `binary`,
  `continuous`, `abs`, `int` or `poly`.

- inference:

  With `"auto"`, report an interval for a fixed rule with known
  assignment probabilities and any outcome regression fitted
  independently of the evaluation data. We treat numeric `pi.x` as known
  and supplied outcome predictions as independent in this case. With
  `"population"`, allow cross-fitted nuisance estimates or augmented
  balancing weights under the conditions below. With `"conditional"`,
  use augmented balancing weights for the target distribution of the
  observed covariates, conditioning on the evaluation covariates and
  assignments.

- adjust:

  With `"bonferroni"`, divide the nominal error probability by the
  number of comparisons with the reference. With `"none"`, report
  pointwise intervals.

## Value

A list with the following components.

- comparisons:

  Rule, reference, estimated difference, standard error, confidence
  limits and reason for any omitted interval.

- vcov:

  Estimated covariance matrix of the differences. Rows and columns for
  comparisons without an interval are `NA`.

- values, agreements, diagnostics, balance:

  Mean outcomes, agreement counts, diagnostics and optional balance
  tables by rule.

- n, index, target.mass:

  Subgroup size, row indices and fraction of target weight in the
  subgroup.

- augmented, foldid:

  Indicator of outcome augmentation and fold labels for cross-fitting
  nuisance models in the evaluation sample.

- inference, conf.level, adjust:

  Inference method, confidence level and multiplicity adjustment.

## Details

For rule \\d_j\\ and reference rule \\d_0\\, the estimand is
\\E\[Y\\d_j(X)\\-Y\\d_0(X)\\\]\\ in the target population. Positive
differences favor rule \\d_j\\ when larger outcomes are preferable. All
rules, cutoffs, subgroup definitions and the reference are specified
independently of the evaluation sample. The identification conditions
and assumptions for inference in
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md)
apply to each comparison. The number of rules is fixed.

Assignment probabilities and outcome regressions are estimated once per
training fold. Balancing weights are computed once for the entire
evaluation sample. With assignment probabilities, the covariance
estimate is the sample covariance matrix of the paired differences in
patient contributions divided by the subgroup size. With augmented
balancing weights, we sum cross-products of the weighted residuals for
each pair of contrasts. Population inference also includes
cross-products of the centered, target-weighted differences in predicted
outcomes.

## Worked example

Comparisons of several rules in a common evaluation sample.
[`vignette("treatment_rule_evaluation", package = "personalized")`](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.md).

## References

Dudik M, Langford J and Li L (2011). Doubly robust policy evaluation and
learning. <https://arxiv.org/abs/1103.4601>.

NIST/SEMATECH e-Handbook of Statistical Methods, Section 7.4.7.3.
Bonferroni's method.
<https://www.itl.nist.gov/div898/handbook/prc/section4/prc473.htm>.

## See also

[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md),
[`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
and
[`subgroup.compare`](https://jaredhuling.org/personalized/reference/subgroup.compare.md)
for comparisons across subgroups.

## Examples

``` r
a <- rep(0:1, 6)
x <- rep(-1:1, each = 4)
y <- c(3, 2, 5, 1, 4, 3, 4, 5, 2, 6, 3, 5)
rules <- list(control = 0, all = 1, positive = as.integer(x > 0))
result <- policy.compare(y, a, rules, pi.x = 0.5)
result$comparisons
#>       rule reference  estimate std.error     lower    upper
#> 1      all   control 0.1666667  2.328458 -5.052346 5.385679
#> 2 positive   control 1.0000000  1.466804 -2.287699 4.287699
#>   interval.unavailable
#> 1                 <NA>
#> 2                 <NA>
result$vcov
#>               all positive
#> all      5.421717 2.227273
#> positive 2.227273 2.151515
```
