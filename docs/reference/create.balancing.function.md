# Balancing weights for two or more treatments

Creates a function that estimates weights to balance covariates among
treatment groups or relative to a target population.

## Usage

``` r
create.balancing.function(
  method = c("energy", "ebal", "stable", "kernel"),
  formula = NULL,
  improved = FALSE,
  lambda = 1e-04,
  tol = 0,
  bandwidth = NULL,
  ...,
  target = NULL,
  balance = NULL,
  target.tol = 0,
  balance.tol = 0
)
```

## Arguments

- method:

  `"energy"` for energy balancing, `"ebal"` for entropy balancing,
  `"stable"` for stable balancing weights or `"kernel"` for balancing
  with a Gaussian kernel.

- formula:

  Optional one-sided formula for the covariates to balance. The default
  includes all columns of `x`. For example, `~ age * stage + I(age^2)`
  includes age, stage, their product and squared age. The terms have the
  same specification as `score.formula` in
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
  and can differ from those in the benefit score.

- improved:

  For energy and kernel balancing, include the discrepancy between each
  pair of weighted treatment groups in the objective.

- lambda:

  Nonnegative penalty on weight variability. Energy balancing uses the
  scale of WeightIt. Kernel balancing penalizes the sum of squared
  weights after normalization to sum to one within each treatment.

- tol:

  For stable and entropy balancing, the largest allowed absolute
  difference between a treatment mean and the target mean, in units of
  the unweighted sample standard deviation. The default is exact
  balance. Supply one number or one per column after expansion of
  `formula`, in column order or named by column. The same convention
  applies to binary covariates. Constant columns impose no constraint.

- bandwidth:

  Positive bandwidth of the Gaussian kernel. The default is the median
  positive distance between observations after division of each
  nonconstant column by its sample standard deviation.

- ...:

  Additional arguments are reserved. Specify the following arguments by
  name.

- target:

  For stable weights, a one-sided formula for the functions whose mean
  in each treatment group should agree with the target mean.

- balance:

  For stable weights, a one-sided formula for the functions whose means
  should agree across treatment groups. Use `target`, `balance` or both
  in place of `formula` and `tol`.

- target.tol:

  Largest absolute difference between each treatment mean and the target
  mean for the columns of `target`.

- balance.tol:

  Largest absolute difference between any two treatment means for the
  columns of `balance`. Both tolerances use the units and column order
  described for `tol` and default to zero.

## Value

A function of `x`, `trt` and optional `target.weights` returning a
vector of analysis weights. Pass the function to `weights` in
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
or
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md).
The fitting procedure normalizes the weights to have the same total in
each treatment group.

## Details

**Balance of means.** For treatment \\a\\, let \\q_i\\ denote the target
weights normalized to sum to one among patients receiving \\a\\. Write
the normalized analysis weights as \\q_i r_i\\. Subject to the bounds on
the differences in means, stable balancing minimizes \\\sum_i
q_i(r_i-1)^2\\ and entropy balancing minimizes \\\sum_i q_i r_i \log
r_i\\ within each treatment. With equal target weights the former
maximizes the effective sample size. A tolerance of 0.05 relative to the
target permits two means to differ by up to 0.10 sample standard
deviations. Estimation stops if the solver fails or a bound is exceeded
by more than \\10^{-5}\\ sample standard deviations.

**Balance between treatments.** For stable weights, `target` alone gives
the same result as `formula` with the corresponding tolerance. With
`balance.tol = 0.05`, the entire range of the treatment means for each
column of `balance` is at most 0.05 sample standard deviations. The
common mean under exact balance can differ from the target mean. A
column in both formulas must satisfy both bounds.

With restrictions on differences between treatment means, the joint
criterion is \\\sum_a n_a^{-1}\sum\_{i:A_i=a} q_i(r_i-1)^2\\, where
\\n_a\\ counts patients receiving treatment \\a\\ with positive target
weight. With equal target weights this choice minimizes the sum of
squared normalized analysis weights over all treatments.

Exact entropy balancing uses WeightIt. Stable balancing and approximate
entropy balancing use
[`optweight.svy.fit`](https://ngreifer.github.io/optweight/reference/optweight.svy.html)
with osqp and clarabel, respectively.

**Balance of distributions.** Energy balancing minimizes the sum of
energy distances between the weighted treatment groups and the full
sample, with a quadratic penalty on the weights. This option requires
equal target weights and uses WeightIt. Kernel balancing uses the
squared maximum mean discrepancy for the Gaussian kernel in place of the
energy distance. Both methods require osqp and storage proportional to
the square of the sample size. See
[`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
for the definitions of both discrepancies.

The default target assigns equal mass to each patient. With unequal
`target.weights`, the analysis weights already account for the target.
Patients with zero target weight receive zero analysis weight.

The weights depend on the covariates and treatments of all patients in
the current sample. In
[`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
the training and test samples each have their own weights. Cross-fitting
the outcome regression leaves the weights fixed.

## Worked example

Choice of constraints and assessment of weight dispersion.
[`vignette("balancing_weights", package = "personalized")`](https://jaredhuling.org/personalized/articles/balancing_weights.md).

## References

Huling JD and Mak S (2024). Energy balancing of covariate distributions.
[doi:10.1515/jci-2022-0029](https://doi.org/10.1515/jci-2022-0029) .

Hainmueller J (2012). Entropy balancing for causal effects.
[doi:10.1093/pan/mpr025](https://doi.org/10.1093/pan/mpr025) .

Zubizarreta JR (2015). Stable weights that balance covariates for
estimation with incomplete outcome data.
[doi:10.1080/01621459.2015.1023805](https://doi.org/10.1080/01621459.2015.1023805)
.

Wang Y and Zubizarreta JR (2020). Minimal dispersion approximately
balancing weights.
[doi:10.1093/biomet/asz050](https://doi.org/10.1093/biomet/asz050) .

Kallus N (2020). Generalized optimal matching methods for causal
inference, Definition 14 and Proposition 15.
<https://jmlr.org/papers/v21/19-120.html>.

## See also

[method_weighting](https://jaredhuling.org/personalized/reference/method_weighting.md),
[`method_energy`](https://ngreifer.github.io/WeightIt/reference/method_energy.html),
[`method_ebal`](https://ngreifer.github.io/WeightIt/reference/method_ebal.html)

## Examples

``` r
if (requireNamespace("WeightIt", quietly = TRUE)) {
    x <- cbind(z = c(0, 0, 1, 0, 1, 1))
    a <- rep(0:1, each = 3)
    balance <- create.balancing.function("ebal")
    covariate.balance(x, a, weights = balance)$by.treatment
}
#>   treatment target.mean      mean weighted.mean variable        sd difference
#> 1         0         0.5 0.3333333           0.5        z 0.5477226 -0.1666667
#> 2         1         0.5 0.6666667           0.5        z 0.5477226  0.1666667
#>   weighted.difference        smd  weighted.smd
#> 1       -3.559153e-12 -0.3042903 -6.498095e-12
#> 2        3.559153e-12  0.3042903  6.498095e-12
if (requireNamespace("optweight", quietly = TRUE) &&
    requireNamespace("osqp", quietly = TRUE)) {
    x <- cbind(z = c(0, 0, 1, 0, 1, 1))
    a <- rep(0:1, each = 3)
    stable <- create.balancing.function("stable", tol = 0.05)
    covariate.balance(x, a, weights = stable)$by.treatment
    between <- create.balancing.function("stable", balance = ~ z,
                                         balance.tol = 0.05)
    covariate.balance(x, a, weights = between)$constraints$pairwise
}
#>   first second variable        sd difference weighted.difference        smd
#> 1     0      1        z 0.5477226 -0.3333333         -0.02738613 -0.6085806
#>   weighted.smd  tol achieved within.tol
#> 1        -0.05 0.05     0.05       TRUE
```
