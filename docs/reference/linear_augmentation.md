# Linear augmentation of logistic and Poisson losses

In
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
use `augment.func = TRUE` with logistic or Poisson loss to estimate a
difference in response probabilities or mean counts, respectively. The
lasso, angle and XGBoost fits use a common correction to the loss. The
additive models use a link offset.

## Outcome regression

The default outcome regression uses
[`create.augmentation.function`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
with `family = "binomial"` for logistic loss and `"poisson"` for Poisson
loss. Specify `scale = "arm.means"` to supply a separate mean for each
treatment. A custom function can return a numeric matrix with one column
named for each treatment. Probabilities must be in \\\[0,1\]\\ and mean
counts must be nonnegative.

A common link prediction from a function is used as an offset. To use
the treatment-specific predictions from a package helper instead, set
`correction = "pilot"` or `"zero"` in `fit.subgroup`. The correction
enters only during estimation. For A-learning we also need the
assignment probability to predict a treatment effect.

## Two treatments

Write \\u_a\\ for the estimated mean under treatment \\a\\, \\p\\ for
the probability of treatment 1 (the second level), \\m_a\\ for the
treatment multiplier and \\h\\ for the inverse link. With weighting the
multipliers are -1 and 1. With A-learning they are \\-p\\ and \\1-p\\.
The derivative of the corrected loss with respect to the linear
predictor \\v\\ is \\h(v)-Y+c\\. The contribution of the correction to
the expected score equation is zero under correct treatment
probabilities, even for a restricted class of benefit scores. An offset
can change the best approximation within that class.

For `correction = "pilot"` we first find \\t\\ satisfying \\h(m_1
t)-h(m_0 t)=u_1-u_0\\. The common correction is \\c=u_a-h(m_a t)\\. For
logistic weighting this simplifies to \\(u_0+u_1-1)/2\\. For
`correction = "zero"` we use the approximation of Chen et al. at zero,
\\(1-p)u_1+p u_0-h(0)\\. These corrections need not yield the same
precision when estimating a treatment effect. The estimated difference
in means at a score \\f\\ is \\h(m_1 f)-h(m_0 f)\\.

## Three or more treatments

With weighting we use the constraint that the arm scores sum to zero.
The pilot solves \\\sum_a h^{-1}(u_a-c)=0\\. For a fitted risk
difference of magnitude one the limiting correction is zero. The
approximation at zero averages \\u_a-h(0)\\ with weights proportional to
the reciprocal assignment probabilities. This minimizes the trace of the
conditional score covariance in simplex coordinates at zero when the
means and treatment probabilities are known. It requires the full matrix
of treatment probabilities. The pilot under weighting is also available
with balancing weights.

## Estimation

The corrected response \\Y-c\\ can fall outside the support of the
original outcome. For a linear benefit score we include a positive ridge
penalty on all coefficients, including the treatment main effects, so
that the objective has a finite minimizer.

With `logistic_loss_lasso` and `poisson_loss_lasso` the coefficient of
half the squared norm in the summed loss is `ridge` (default 1). We also
penalize the slopes using `lambda` times an elastic net penalty on the
weighted average loss scale. The mixing parameter `alpha` defaults to 1
for the lasso. Set `lambda = 0` for the ridge penalty alone. With
`alpha = 0` and no supplied `lambda` we use only `ridge`. By default we
scale the modified covariates by their weighted standard deviations. Use
`standardize = FALSE` for the original units. Supply `penalty.factor` in
design column order for the elastic net penalty. Its factors for
treatment main effects are set to zero. For an automatic path we use
`nlambda = 30` fractions of the largest penalty required to set all
penalized slopes to zero, down to `lambda.min.ratio = 0.01`.

With `logistic_loss_angle` and `poisson_loss_angle`, `lambda` controls
the ridge penalty on the summed loss. The default grid has
`nlambda = 12` values equally spaced on the log scale from the sample
size to 0.1. The original covariates are unscaled.

With `logistic_loss_group_angle` and `poisson_loss_group_angle`,
`lambda` controls the group penalty and `ridge` the additional
stabilization penalty. The defaults for the penalty sequence and folds
are those for `sq_loss_group_angle`. Validation uses the original
canonical loss. See
[method_angle_glm](https://jaredhuling.org/personalized/reference/method_angle_glm.md).

For the corrected lasso and ridge fits, supply a single `lambda` to omit
tuning or a vector to specify the grid. With multiple values we refit
the outcome regression in each training split. We use `nfolds = 5` by
default. Supply `foldid` for fixed folds without matched sets. With
matched sets the folds keep each set intact. The validation criterion
uses the original outcomes and `type.measure = "deviance"`, `"mse"` or
`"mae"`. The first criterion is the canonical loss up to a constant and
scale. The solver uses `thresh` and `maxit`. See
[method_xgboost](https://jaredhuling.org/personalized/reference/method_xgboost.md)
for the tree fitting options.

## Earlier specifications

Calls using `logistic_loss_augmented` or `poisson_loss_augmented` retain
their original fixed ridge fit. With two treatments the same fit is
obtained using the corresponding lasso loss with `augment.func = TRUE`,
`lambda = 0`, `standardize = FALSE` and `ridge` equal to the previous
`lambda`. For three or more treatments use `logistic_loss_angle` with
the original positive `lambda`.

## References

Chen S, Tian L, Cai T and Yu M (2017), Section 2.3 and Web Appendix B,
for the two-treatment calculation and approximation at zero.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

Qi Z, Liu D, Fu H and Liu Y (2020), for simplex coding.
[doi:10.1080/01621459.2018.1529597](https://doi.org/10.1080/01621459.2018.1529597)
.

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[treatment.effects](https://jaredhuling.org/personalized/reference/treatment.effects.md),
[method_lasso](https://jaredhuling.org/personalized/reference/method_lasso.md),
[method_angle_glm](https://jaredhuling.org/personalized/reference/method_angle_glm.md),
[method_xgboost](https://jaredhuling.org/personalized/reference/method_xgboost.md)

## Examples

``` r
set.seed(123)
x <- matrix(rnorm(450), 150, 3)
trt <- rep(1:3, 50)
y <- rbinom(150, 1, plogis(x[, 1] + (trt - 2) * x[, 2]))
fit <- fit.subgroup(x, y, trt, loss = "logistic_loss_angle",
                    augment.func = TRUE, lambda = 1)
head(treatment.effects(fit)$delta)
#>           2-vs-1      3-vs-1
#> [1,]  0.01253616  0.21340609
#> [2,]  0.01868807  0.24330031
#> [3,] -0.00876955  0.26219842
#> [4,] -0.32625048 -0.48741153
#> [5,] -0.08972666 -0.08929028
#> [6,]  0.06726019  0.08366523
```
