# Covariate balance within and between treatment groups

Compares covariate means in each treatment group with the target means
and with the means in each of the other treatment groups.

## Usage

``` r
covariate.balance(
  x,
  trt = NULL,
  weights = NULL,
  target.weights = NULL,
  subgroup = NULL,
  match.id = NULL,
  energy = FALSE,
  formula = NULL,
  score = FALSE,
  group = NULL,
  kernel = FALSE
)
```

## Arguments

- x:

  A numeric covariate matrix or a model fitted by
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  with `retcall = TRUE`. A fitted model supplies the covariates,
  treatments, analysis weights and target weights.

- trt:

  Treatment received by each patient when `x` is a matrix.

- weights:

  Nonnegative weights for the treatments received or a function as in
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).
  The default gives each patient equal weight. For a fitted model we use
  the stored analysis weights.

- target.weights:

  Nonnegative weights defining the target covariate distribution. The
  default gives each patient equal mass in the target.

- subgroup:

  Optional logical vector indicating the patients to include in the
  comparisons. With a fitted model, `"recommended"` gives separate
  comparisons for each recommended treatment. The original weights are
  restricted to each subgroup.

- match.id:

  Optional matched set identifiers for a weight function.

- energy:

  If `TRUE`, also compute energy distances between the joint covariate
  distributions. Storage is quadratic in the number of patients in the
  comparison.

- formula:

  Optional one-sided formula for the covariates to compare, as in
  [`create.balancing.function`](https://jaredhuling.org/personalized/reference/create.balancing.function.md).
  The basis is constructed before restricting the comparison to a
  subgroup. The weights are unchanged.

- score:

  If `TRUE`, assess balance of the covariate functions used to model the
  benefit score. Linear and angle-based models use the original columns
  or the expansion of `score.formula`. Additive models use the centered
  basis of each retained term. Treatment indicators and fitted
  coefficients are excluded. Omit `formula` and `group`.

- group:

  Optional vector with one group label per covariate column for joint
  assessment of the columns in each group. A formula defines its own
  groups.

- kernel:

  If `TRUE`, compute the squared maximum mean discrepancy with a
  Gaussian kernel. A positive number specifies the bandwidth.

## Value

With `subgroup = "recommended"`, a named list indexed by recommended
treatment. Each element contains the comparisons below or `NULL` for a
subgroup with zero target mass. Otherwise a single list with the
following components.

- by.treatment:

  Covariate means and differences from the target (treatment minus
  target). The columns `difference` and `weighted.difference` give the
  differences before and after weighting. The columns `smd` and
  `weighted.smd` give the corresponding standardized differences. Both
  comparisons use the same target mean.

- pairwise:

  Differences in means between treatments (`first` minus `second`) on
  the original and standardized scales.

- weight.diagnostics:

  Number of patients, sum and maximum of the analysis weights and
  effective sample size by treatment.

- constraints:

  When available, `by.treatment` and `pairwise` tables for the columns
  subject to each type of constraint, or `NULL` for an unspecified
  comparison. The columns `tol`, `achieved` and `within.tol` give the
  bound, the absolute standardized difference after weighting and
  whether it is within the bound to numerical precision (\\10^{-5}\\).
  For constant columns the last two entries are undefined. Omitted for
  subgroup comparisons.

- target.mass:

  Proportion of the target population in the subgroup.

- energy:

  If requested, `by.treatment` and `pairwise` tables of energy distances
  before and after weighting. A distance is undefined if either
  distribution has zero mass.

- terms:

  With `score = TRUE`, `formula` or `group`, tables of the rank of each
  centered term and its largest absolute standardized mean difference
  before and after weighting, by treatment and for each pair of
  treatments.

- kernel:

  If requested, tables as for `energy` with the squared maximum mean
  discrepancy and the bandwidth used.

## Details

We divide each difference in means by the unweighted sample standard
deviation of the covariate among all patients included in the
comparison. We use the same denominator before and after weighting and
for all treatment pairs. Standardized differences are undefined for a
constant covariate. A treatment group with zero total weight has an
undefined weighted mean and an effective sample size of zero.

For each term, let \\d\\ be the vector of differences in column means
and \\S\\ the unweighted sample covariance matrix of the columns. The
largest absolute standardized mean difference over linear combinations
of these columns is \\\sqrt{d^\top S^+ d}\\, where \\S^+\\ is the
Moore-Penrose inverse. This comparison depends only on the space spanned
by the centered columns. For one column it equals the absolute
standardized mean difference. It is undefined for a constant term.
Balance of the score terms alone need not imply balance of their
products.

For stable and entropy weights from
[`create.balancing.function`](https://jaredhuling.org/personalized/reference/create.balancing.function.md),
the full-sample comparisons include the bounds specified for weighting.
Specifying `formula` or `score` here changes the main tables and leaves
the comparisons with these bounds unchanged. A numeric weight vector
alone supplies no information about the bounds. Balance in the full
sample need not hold within a subgroup. For balance among patients who
received the recommended treatment relative to the corresponding target
group, see `balance` in
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md).
To assess balance within a recommendation group, set `subgroup` to the
indicator of that recommendation.

For two vectors of masses \\u\\ and \\v\\, each normalized to sum to
one, the empirical energy distance is \\-(u-v)^\top D(u-v)\\. Each entry
of \\D\\ is the Euclidean distance between two patients after scaling
each nonconstant covariate by its sample standard deviation. A distance
of zero indicates identical empirical distributions of the covariates
included in the comparison. For the Gaussian kernel
\\K\_{ij}=\exp\\-D\_{ij}^2/(2h^2)\\\\, the squared maximum mean
discrepancy is \\(u-v)^\top K(u-v)\\. The default bandwidth \\h\\ is the
median positive distance in the comparison. When all distances are zero
the bandwidth is set to one.

## Worked example

Balance relative to a target and between treatments.
[`vignette("balancing_weights", package = "personalized")`](https://jaredhuling.org/personalized/articles/balancing_weights.md).

## References

Huling JD and Mak S (2024). Energy balancing of covariate distributions.
[doi:10.1515/jci-2022-0029](https://doi.org/10.1515/jci-2022-0029) .

Kallus N (2020). Generalized optimal matching methods for causal
inference, Definition 14 and Proposition 15.
<https://jmlr.org/papers/v21/19-120.html>.

## See also

[method_weighting](https://jaredhuling.org/personalized/reference/method_weighting.md),
[`create.balancing.function`](https://jaredhuling.org/personalized/reference/create.balancing.function.md),
[`plotBalance`](https://jaredhuling.org/personalized/reference/plotBalance.md),
[`treatment.weights`](https://jaredhuling.org/personalized/reference/treatment.weights.md),
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md)

## Examples

``` r
x <- cbind(z = c(0, 0, 1, 0, 1, 1))
a <- c(0, 0, 0, 1, 1, 1)
w <- c(1, 1, 2, 2, 1, 1)
b <- covariate.balance(x, a, weights = w)
b$by.treatment
#>   treatment target.mean      mean weighted.mean variable        sd difference
#> 1         0         0.5 0.3333333           0.5        z 0.5477226 -0.1666667
#> 2         1         0.5 0.6666667           0.5        z 0.5477226  0.1666667
#>   weighted.difference        smd weighted.smd
#> 1                   0 -0.3042903            0
#> 2                   0  0.3042903            0
b$pairwise
#>   first second variable        sd difference weighted.difference        smd
#> 1     0      1        z 0.5477226 -0.3333333                   0 -0.6085806
#>   weighted.smd
#> 1            0
covariate.balance(x, a, w, group = "z")$terms$by.treatment
#>   treatment term rank  distance weighted.distance
#> 1         0    z    1 0.3042903      8.445753e-18
#> 2         1    z    1 0.3042903      7.070086e-18
```
