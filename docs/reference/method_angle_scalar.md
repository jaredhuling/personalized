# Angle-based least squares for a scalar response

For \\K\ge 3\\ treatments, let \\v_a\\ be the unit simplex vertex for
treatment \\a\\. Model \\F(x)=\beta_0+\sum_j x_j\beta_j\\, where each
coefficient is a vector of length \\K-1\\. The scalar residual for a
patient receiving treatment \\A\\ is \\Y-g(X)-v_A^\top F(X)\\.

## Interpretation

The difference \\(v_a-v_b)^\top F(x)\\ estimates the conditional mean
difference between treatments \\a\\ and \\b\\. For residual learning
supply an estimate of the equally weighted average of the
treatment-specific conditional means via `augment.func`. The default is
zero.

## Penalty and grouping

Use `sq_loss_rd_angle` for ridge regression if many covariates may
modify treatment effects. Use `sq_loss_group_angle` for group lasso
selection. Its penalty is \\\lambda\sum_j\\\beta_j\\\_2\\. For example,
with four treatments each covariate has three coefficients. Setting all
three to zero removes that covariate from every treatment contrast. Both
penalties leave \\\beta_0\\ unpenalized.

With `score.formula`, the group lasso groups all coefficients of each
term, including the basis functions of a spline, across treatments. With
a matrix of predictors, use the same `group` label for columns to be
selected jointly, e.g., indicators for a categorical covariate. Let
\\B_j\\ contain the coefficients for group \\j\\ across all treatment
coordinates. The group elastic net penalty is \$\$P(B) = \lambda\sum_j
f_j\\\alpha s_j\\B_j\\\_F+ (1-\alpha)\\B_j\\\_F^2/2\\.\$\$ Here \\f_j\\
is the corresponding entry of `penalty.factor`. By default
\\f_j=s_j=1\\. With `scale.groups = TRUE`, \\s_j\\ is the square root of
the number of columns of the term. The factors enter the criterion as
supplied. A zero factor leaves the term out of \\P(B)\\. With a full
loss name, `alpha` defaults to 1 (group lasso). The short specification
`model = "angle", penalty = "group_net"` sets `alpha = 0.5` unless
another value between zero and one is supplied.

With `standardize = "group"`, the norm of a group equals the square root
of the sum of the sample variances of its contributions in the simplex
coordinates. Thus a nonsingular change of basis within a centered group
preserves the penalty on its fitted contribution. See Simon and
Tibshirani (2012) for group standardization and
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
for the formula specification.

## Tuning

The ridge fit uses
[`cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html)
without rescaling the modified columns. With group penalties we select
among 30 fractions of the smallest penalty excluding all groups with
positive factors, down to 0.01, by default. Use `nfolds` or `foldid` to
specify folds. With `standardize = TRUE` we standardize covariates
within each training fold. An augmentation function used during tuning
must accept `newx`. A single positive `lambda` skips tuning for the
group penalties.

## References

Simon N and Tibshirani R (2012). Standardization and the group lasso
penalty. [doi:10.5705/ss.2011.075](https://doi.org/10.5705/ss.2011.075)
.

Zou H and Hastie T (2005). Regularization and variable selection via the
elastic net.
[doi:10.1111/j.1467-9868.2005.00503.x](https://doi.org/10.1111/j.1467-9868.2005.00503.x)
.

Qi Z, Liu D, Fu H and Liu Y (2020), equation (16), for scalar simplex
regression.
[doi:10.1080/01621459.2018.1529597](https://doi.org/10.1080/01621459.2018.1529597)
.

Meng H and Qiao X (2022). Augmented direct learning for conditional
average treatment effect estimation with double robustness. Section 3.2,
equations (6)-(7).
[doi:10.1214/22-EJS2025](https://doi.org/10.1214/22-EJS2025) .

Yuan M and Lin Y (2006), for the group lasso penalty.
[doi:10.1111/j.1467-9868.2005.00532.x](https://doi.org/10.1111/j.1467-9868.2005.00532.x)
.

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_angle_multivariate](https://jaredhuling.org/personalized/reference/method_angle_multivariate.md),
[method_angle_glm](https://jaredhuling.org/personalized/reference/method_angle_glm.md),
[create.augmentation.function](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
