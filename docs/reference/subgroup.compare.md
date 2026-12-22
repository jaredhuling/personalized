# Differences in treatment effects across prespecified subgroups

Estimates the mean outcome difference between two treatments within each
subgroup and compares these effects with the effect in a reference
subgroup. Subgroups may overlap.

## Usage

``` r
subgroup.compare(
  y,
  trt,
  subgroups,
  treatment = NULL,
  comparator = NULL,
  pi.x = NULL,
  outcome.mean = NULL,
  reference = NULL,
  conf.level = 0.95,
  newx = NULL,
  weights = NULL,
  target.weights = NULL,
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

- subgroups:

  Named list of logical membership indicators, or a logical matrix or
  data frame with one named column per subgroup. Each indicator has one
  entry per evaluation observation. A factor specifies mutually
  exclusive subgroups, one for each observed level. Supply at least two
  nonempty subgroups defined by baseline covariates.

- treatment, comparator:

  Treatment levels defining the effect, in the order `treatment` minus
  `comparator`. With two treatments, omitting both gives the second
  level minus the first. With three or more treatments specify both
  levels.

- pi.x:

  Assignment probabilities in the evaluation sample. For two treatments
  a scalar or vector refers to the second treatment level. For any
  number of treatments a matrix has one column per treatment, preferably
  named by treatment. Alternatively, supply a function from
  [`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
  with known probabilities or `crossfit = TRUE`. Supply exactly one of
  `pi.x` and `weights`.

- outcome.mean:

  Optional treatment-specific outcome predictions, an independently
  fitted outcome regression or a cross-fitting function as in
  [`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md).
  By default estimation is unaugmented.

- reference:

  Name of the reference subgroup. The default is the first subgroup or
  the first observed factor level in factor level order.

- conf.level:

  Confidence level for pointwise subgroup intervals and for the
  comparisons with the reference subgroup. Use `NULL` for point
  estimates alone.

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
  number of comparisons with the reference subgroup. With `"none"`,
  report pointwise intervals for these comparisons.

## Value

A list with the following components.

- effects:

  Subgroup names, sample sizes, fractions of total target mass,
  estimated treatment effects, standard errors and pointwise intervals.

- comparisons:

  Differences in effects relative to the reference subgroup with
  standard errors and confidence limits. Both tables give the reason for
  an unavailable interval in `interval.unavailable`.

- effect.vcov, vcov:

  Covariance matrices of the subgroup effects and of the differences,
  respectively. Rows and columns for unavailable intervals are `NA`.

- overlap:

  Counts of patients belonging to each pair of subgroups.

- treatment, comparator, reference:

  Treatment labels and reference subgroup.

- diagnostics, balance:

  Agreement diagnostics and optional balance tables by subgroup. Within
  each subgroup `rule` assigns `treatment` to all patients and
  `comparator` assigns the other treatment.

- augmented, foldid:

  Outcome augmentation indicator and fold labels for nuisance estimation
  in the evaluation sample.

- inference, conf.level, adjust:

  Inference method, confidence level and multiplicity adjustment.

## Details

For treatments \\a\\ and \\b\\ and subgroup indicator \\S_g(X)\\, the
estimand is \\\Delta_g = E\\Y(a)-Y(b) \mid S_g(X)=1\\\\ in the target
population. Each comparison estimates \\\Delta_g-\Delta_r\\, where \\r\\
denotes the reference subgroup. The same treatment contrast applies to
all subgroups. The two treatments can be selected from a larger set.

Subgroup definitions, cutoffs, treatments and the reference subgroup are
specified independently of the evaluation data. The identification and
inference conditions in
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md)
apply within each subgroup. Both treatments must be observed in each
subgroup. With balancing weights each must have positive total weight.
The number of subgroups is fixed and each has positive probability in
the target population. Intervals for differences require nonzero
asymptotic variance.

We fit nuisance models once per training fold using the evaluation
sample and use the same omitted observations for all subgroups.
Balancing weights are computed once for the full evaluation sample and
normalized separately within each subgroup and treatment. Balance in the
full sample need not imply balance in a subgroup.

With assignment probabilities, let \\D_i\\ denote the difference between
patient \\i\\'s contributions for treatments \\a\\ and \\b\\ in
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md).
For subgroup size \\n_g\\, the estimate is the subgroup mean of \\D_i\\.
The covariance estimate is the cross-product of the matrix with entries
\\S\_{ig}(D_i-\widehat{\Delta}\_g)/\sqrt{n_g(n_g-1)}\\. See Wei et al.
(2023), equation (8), for the subgroup influence function for a binary
outcome. With augmented balancing weights, we take separate
cross-products for the residual and covariate terms in
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md).
The latter enter only for population inference. Observations outside a
subgroup contribute zero to its column. We subtract the reference column
before calculating the variance of each difference.

## Worked example

Differences in treatment effects across overlapping subgroups.
[`vignette("treatment_rule_evaluation", package = "personalized")`](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.md).

## References

Wei W, Petersen M, van der Laan MJ, Zheng Z, Wu C and Wang J (2023).
Efficient targeted learning of heterogeneous treatment effects for
multiple subgroups.
[doi:10.1111/biom.13800](https://doi.org/10.1111/biom.13800) .

## See also

[`policy.compare`](https://jaredhuling.org/personalized/reference/policy.compare.md),
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md),
[`subgroup.effects`](https://jaredhuling.org/personalized/reference/subgroup.effects.md)

## Examples

``` r
a <- rep(0:1, 6)
x <- rep(-1:1, each = 4)
y <- c(3, 2, 5, 1, 4, 3, 4, 5, 2, 6, 3, 5)
groups <- list(lower = x <= 0, upper = x >= 0)
result <- subgroup.compare(y, a, groups, pi.x = 0.5)
result$effects
#>   subgroup n target.mass estimate std.error     lower    upper
#> 1    lower 8   0.6666667    -1.25  2.697552 -6.537104 4.037104
#> 2    upper 8   0.6666667     1.50  3.111040 -4.597527 7.597527
#>   interval.unavailable
#> 1                 <NA>
#> 2                 <NA>
result$comparisons
#>   subgroup reference estimate std.error     lower    upper interval.unavailable
#> 1    upper     lower     2.75  2.791889 -2.722001 8.222001                 <NA>
result$overlap
#>       lower upper
#> lower     8     4
#> upper     4     8
```
