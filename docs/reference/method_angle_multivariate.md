# Angle-based multivariate least squares

For \\K\\ treatments, \\K\ge 3\\, `sq_loss_angle` assigns each treatment
a unit vector \\v_a\\ at a vertex of a regular simplex. Each patient
contributes a vector of \\K-1\\ responses even when the outcome is
univariate.

## Response and interpretation

Let \\R=Y-g(X)\\, where \\g\\ is a common prediction or zero. We regress
\\K R v_A\\ on the covariates using treatment weights. For fitted vector
\\G(x)\\ the treatment scores are \\s_a(x)=(K-1)v_a^\top G(x)/K\\. The
factor \\(K-1)/K\\ puts differences in the scores on the mean difference
scale. The reference determines which differences are reported.

## Penalty

We use
[`cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html) with
`family = "mgaussian"`. By default the group lasso selects a covariate
jointly across the \\K-1\\ responses. The multivariate regression uses a
standard regularization path. A large common prognostic component can
increase variability in the transformed response. See
[method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md)
for a regression of the scalar outcome.

## References

Qi Z, Liu D, Fu H and Liu Y (2020). Multi-armed angle-based direct
learning for estimating optimal individualized treatment rules with
various outcomes. Equations (10)-(14).
[doi:10.1080/01621459.2018.1529597](https://doi.org/10.1080/01621459.2018.1529597)
.

Yuan M and Lin Y (2006). Model selection and estimation in regression
with grouped variables.
[doi:10.1111/j.1467-9868.2005.00532.x](https://doi.org/10.1111/j.1467-9868.2005.00532.x)
.

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md),
[method_angle_glm](https://jaredhuling.org/personalized/reference/method_angle_glm.md)
