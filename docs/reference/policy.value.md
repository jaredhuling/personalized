# Estimation of the value of a treatment rule

Estimates the mean outcome under a treatment rule or the difference in
means under two rules. The target population can be restricted to a
prespecified subgroup. For a comparison we subtract the value of
`comparator` from that of `rule`, regardless of whether larger or
smaller outcomes are preferable.

## Usage

``` r
policy.value(
  y,
  trt,
  rule,
  pi.x = NULL,
  outcome.mean = NULL,
  comparator = NULL,
  conf.level = 0.95,
  newx = NULL,
  weights = NULL,
  target.weights = NULL,
  subgroup = NULL,
  match.id = NULL,
  balance = FALSE,
  inference = c("auto", "population", "conditional")
)
```

## Arguments

- y:

  Vector of finite numeric outcomes in the evaluation sample.

- trt:

  Treatments received. The order is given by the observed factor levels
  or, for other vectors, the sorted values.

- rule:

  A single treatment, a vector of recommendations in evaluation sample
  order, a
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  model estimated in an independent sample, or the complete result of
  [`crossfit.subgroup`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md).

- pi.x:

  Assignment probabilities in the evaluation sample. For two treatments
  a scalar or vector refers to the second treatment level. For any
  number of treatments a matrix has one column per treatment, preferably
  named by treatment. Alternatively, supply a function from
  [`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
  with known probabilities or `crossfit = TRUE`. Supply exactly one of
  `pi.x` and `weights`.

- outcome.mean:

  Predictions on the outcome scale, with one row per patient and one
  column named for each treatment. Alternatively, an independently
  fitted outcome regression from
  [`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
  or a function from
  [`create.augmentation.function`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
  for cross-fitting in the evaluation sample. By default we use the
  outcome regression from `rule` if available. Explicit `NULL` omits
  augmentation. Both rules use the same predictions.

- comparator:

  Optional comparison rule in the same form as `rule`. Two cross-fitted
  rules must use the same outer folds.

- conf.level:

  Confidence level for a pointwise normal interval. Use `NULL` for point
  estimation only.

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

## Value

A list with the following components.

- estimate, values:

  The requested contrast or value and the estimated mean under each
  rule.

- std.error, conf.int, conf.level, interval.unavailable:

  Standard error, confidence limits, requested level and reason for
  omitting an interval (`NULL` when reported). Unavailable estimates of
  uncertainty are `NA`.

- n, index, target.mass:

  Subgroup size, row indices and fraction of total target weight in the
  subgroup.

- scores:

  Individual contributions in subgroup order, scaled so their mean
  equals `estimate`. With balancing weights these contributions depend
  on the full sample.

- augmented:

  Indicator of outcome regression augmentation.

- agreements, diagnostics:

  Agreement counts by rule and a table by rule and recommended
  treatment. The table includes counts, target shares, sums of
  unnormalized agreement weights and effective sample sizes among
  patients who received the recommendation.

- balance:

  When requested, lists indexed by `rule` or `comparator`, then by
  treatment label. Entries are `bal.tab` objects suitable for
  [`cobalt::love.plot()`](https://ngreifer.github.io/cobalt/reference/love.plot.html).
  The entry for a treatment is `NULL` if fewer than two patients in
  group 0 have positive target weights or fewer than two patients in
  group 1 have positive analysis weights.

- residual.weights:

  Coefficient of each observed outcome residual in the estimate or
  difference, in subgroup order.

- inference, variance.components:

  Requested inference option and, for augmented balancing weight
  intervals, variance estimates for the residual and covariate terms.
  The latter is zero for conditional inference.

- foldid:

  Fold indicators in the original sample order when cross-fitting in the
  evaluation sample.

## Details

For a fixed rule \\d\\, the estimand is the mean potential outcome under
treatment \\d(X)\\ in the target population. Identification requires
consistency, conditional exchangeability and positivity. The rule and
any cutoff are fixed before evaluation.

With `pi.x`, we average \\m\_{d(X)}(X) +
I\\A=d(X)\\\\Y-m_A(X)\\/p_A(X)\\ among subgroup members, where \\m_a\\
is the outcome prediction for treatment \\a\\ and \\p_a\\ is its
assignment probability. Without augmentation we set \\m_a=0\\. See Dudik
et al. (2011), equation (1).

## Balancing weights

For a fixed rule we first average the predicted outcome under the rule
using the target weights within the subgroup. For each recommended
treatment we then compute a weighted mean residual among patients in the
subgroup who received the recommended treatment. We average these
residual means using the target fraction for each recommendation. For
each recommendation with positive target mass, the total weight among
patients who received the recommended treatment must be positive.
Multiplying the balancing weights in one treatment arm by a positive
constant leaves the estimate unchanged.

The normalization is specific to each recommendation. The weighted
covariate distribution among patients receiving each recommendation
should represent that of the corresponding target group. Balance in the
full sample alone need not imply this condition. See Kallus (2018),
Section 2.1, for the general weighted residual estimator.

## Balance within recommendation groups

Among the patients for whom the rule recommends treatment \\a\\, we
compare those who received \\a\\ with the entire recommendation group.
Both groups are restricted to the specified subgroup. In each `cobalt`
table, group 0 is the target and group 1 comprises patients who received
the recommended treatment. A patient in group 1 also contributes to
group 0. We use the same target weights before and after weighting
group 1. By default, differences in continuous covariate means are
standardized using the target standard deviation and differences in
proportions are on the original scale. See Greifer (2026).

## Cross-fitting

When we estimate both assignment probabilities and outcome means in the
evaluation sample, the two models use the same folds. A partition
supplied to either helper applies to both. Otherwise, the numbers of
folds must agree. With a cross-fitted rule we use its outer folds.
Supplying an outcome regression function estimates the
treatment-specific means on the other folds of the evaluation sample.
The balancing weights remain fixed throughout. For
`rule = crossfit.subgroup(fit)`, supply `pi.x` and the observations in
the original order. We pool the predictions for the omitted folds,
giving each fold weight proportional to its number of subgroup members.
The estimand pertains to the rules estimated on the respective training
samples. See Montoya et al. (2023), Section 2.2, for the distinction
between targets.

## Inference

Intervals apply to rules specified in advance or estimated independently
of the evaluation data. We assume independent, identically distributed
patients, adequate overlap and finite, nonzero asymptotic variance. For
matched observations and rules cross-fitted in the evaluation sample we
report point estimates only. We give a warning if `newx` and `trt` are
the training data of a fitted rule. Other overlap between the training
and evaluation samples is not detected.

With assignment probabilities, we divide the sample standard deviation
of the contributions by the square root of the subgroup size. For two
rules we use paired differences. With estimated probabilities,
population inference requires outcome predictions, consistent nuisance
estimates and a product of their root mean squared errors of smaller
order than the inverse square root of the sample size. See Narita et al.
(2021), Section 3.2. Use `conf.level = NULL` if externally supplied
estimates do not meet the conditions for inference.

With balancing weights, both intervals require consistent outcome
predictions, sufficiently dispersed weights and negligible imbalance in
the outcome prediction errors within recommendation groups. For
conditional inference we sum squared residuals multiplied by squared
residual coefficients. For two rules we first subtract their
coefficients. For population inference we also estimate the variance due
to sampling the covariates. The target weights must be equal or given by
a prespecified function of the covariates supplied as a vector to
`target.weights`. We omit population intervals for targets returned by
the weight function. A recommendation with a single positive agreement
weight precludes these intervals. A balance table alone cannot establish
the conditions for inference. See
[`vignette("treatment_rule_evaluation", package = "personalized")`](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.md)
for the formulas, assumptions and relation to Athey et al. (2018).

## References

Dudik M, Langford J and Li L (2011). Doubly robust policy evaluation and
learning. <https://arxiv.org/abs/1103.4601>.

Kallus N (2018). Balanced policy evaluation and learning.
<https://proceedings.neurips.cc/paper/2018/hash/6616758da438b02b8d360ad83a5b3d77-Abstract.html>.

Montoya LM, van der Laan MJ, Skeem JL and Petersen ML (2023). Estimators
for the value of the optimal dynamic treatment rule with application to
criminal justice interventions.
[doi:10.1515/ijb-2020-0128](https://doi.org/10.1515/ijb-2020-0128) .

Narita Y, Yasui S and Yata K (2021). Debiased off-policy evaluation for
recommendation systems.
[doi:10.1145/3460231.3474231](https://doi.org/10.1145/3460231.3474231) .

Athey S, Imbens GW and Wager S (2018). Approximate residual balancing.
[doi:10.1111/rssb.12268](https://doi.org/10.1111/rssb.12268) .

Greifer N (2026). cobalt: Covariate balance tables and plots.
[doi:10.32614/CRAN.package.cobalt](https://doi.org/10.32614/CRAN.package.cobalt)
.

## See also

[`policy.compare`](https://jaredhuling.org/personalized/reference/policy.compare.md)
for comparisons with a common reference,
[`subgroup.compare`](https://jaredhuling.org/personalized/reference/subgroup.compare.md)
for comparisons across subgroups,
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[`subgroup.effects`](https://jaredhuling.org/personalized/reference/subgroup.effects.md),
[`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md),
[`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md).

## Examples

``` r
y <- c(1, 2, 4, 5, 2, 3)
a <- rep(0:1, 3)
d <- c(0, 1, 0, 0, 1, 1)
policy.value(y, a, d, pi.x = 0.5, comparator = 0)$conf.int
#>     lower     upper 
#> -1.817626  3.817626 
u <- cbind("0" = rep(2, 6), "1" = rep(3, 6))
policy.value(y, a, d, weights = c(2, 1, 1, 3, 1, 1),
             outcome.mean = u, comparator = 0)$diagnostics
#>         rule treatment recommended agreements target.share weight.sum
#> 1       rule         0           3          2          0.5          3
#> 2       rule         1           3          2          0.5          2
#> 3 comparator         0           6          3          1.0          4
#> 4 comparator         1           0          0          0.0          0
#>   effective.n
#> 1    1.800000
#> 2    2.000000
#> 3    2.666667
#> 4    0.000000
if (requireNamespace("cobalt", quietly = TRUE)) {
    v <- policy.value(y, a, d, pi.x = 0.5, newx = cbind(z = 1:6),
                      balance = TRUE)
    v$balance$rule[["1"]]
}
#> Balance Measures
#>      Type Diff.Un Diff.Adj
#> z Contin. -0.1601  -0.1601
#> 
#> Effective sample sizes
#>            Control Treated
#> Unadjusted       3       2
#> Adjusted         3       2
```
