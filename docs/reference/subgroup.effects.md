# Computes treatment effects within various subgroups

Compares outcomes among patients for whom the fitted rule recommends the
same treatment.

## Usage

``` r
subgroup.effects(
  benefit.scores,
  y,
  trt,
  pi.x,
  cutpoint = 0,
  larger.outcome.better = TRUE,
  reference.trt = NULL,
  weights = NULL,
  tau = NULL
)
```

## Arguments

- benefit.scores:

  A vector for two treatments. For more treatments supply one column per
  comparison with the reference, in treatment order, or the full matrix
  of class scores for multinomial outcome weighted learning.

- y:

  Observed outcomes or a right-censored
  [`Surv`](https://rdrr.io/pkg/survival/man/Surv.html) response.

- trt:

  Treatment vector in the same order as the benefit scores.

- pi.x:

  Assignment probabilities as in
  [`treatment.weights`](https://jaredhuling.org/personalized/reference/treatment.weights.md).
  May be omitted if `weights` is supplied.

- cutpoint:

  Cutoff as in
  [`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).
  For evaluation on new data supply the numeric cutoff from the training
  sample.

- larger.outcome.better:

  Set to `FALSE` if smaller outcomes are preferable.

- reference.trt:

  Reference treatment for the scores. The default is the first observed
  factor level or the smallest sorted value.

- weights:

  Optional analysis weights, overriding inverse probabilities.

- tau:

  Common restricted mean survival horizon. The default is the minimum of
  the largest observed times among patients with positive weight in each
  combination of treatment received and treatment recommended. We omit
  combinations with zero total weight when determining the horizon. For
  comparisons across studies or resamples supply a prespecified horizon.

## Details

Rows of `avg.outcomes` correspond to treatments received and columns to
treatments recommended. Within each column we subtract the pooled
weighted mean among patients receiving another treatment from the
weighted mean among those receiving the recommended treatment. The
overall contrast pools patients by agreement with the rule. For
right-censored outcomes we integrate the weighted Kaplan-Meier curves to
the common horizon `tau`. See
[method_cox](https://jaredhuling.org/personalized/reference/method_cox.md).
Use
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md)
to estimate the mean under a fixed rule in an independent sample with
fully observed outcomes.

## References

Huling JD and Yu M (2021).
[doi:10.18637/jss.v098.i05](https://doi.org/10.18637/jss.v098.i05) .

Chen PY and Tsiatis AA (2001), for background on differences in
restricted mean lifetimes.
[doi:10.1111/j.0006-341X.2001.01030.x](https://doi.org/10.1111/j.0006-341X.2001.01030.x)
.

## See also

[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
for estimation of benefit scores and
[`subgroup.compare`](https://jaredhuling.org/personalized/reference/subgroup.compare.md)
for differences in a fixed treatment contrast across prespecified
subgroups.
