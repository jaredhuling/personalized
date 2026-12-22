# Angle-based benefit scores for binary and count outcomes

For three or more treatments use `logistic_loss_angle` or
`logistic_loss_group_angle` for a binary outcome and
`poisson_loss_angle` or `poisson_loss_group_angle` for a count. We use
the scalar linear predictor \\g(x)+v_a^\top F(x)\\ for treatment \\a\\,
where the \\v_a\\ are the unit vertices of a regular simplex.

## Interpretation

The treatment scores sum to zero on the link scale. The reported
contrasts are differences in log odds or log means under the working
model. Use
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
for risk differences or differences in mean counts. These depend on the
common offset \\g\\, even though the ranking of the fitted predictors at
fixed \\F\\ does not.

## Ridge penalty

With `logistic_loss_angle` and `poisson_loss_angle` the ridge penalty
applies to the treatment by covariate interactions. With
`augment.func = TRUE` we use
[linear_augmentation](https://jaredhuling.org/personalized/reference/linear_augmentation.md),
set \\g=0\\ and extend the penalty to the treatment main effects.

## Group penalties

With `logistic_loss_group_angle` and `poisson_loss_group_angle` let
\\B\\ contain all coefficients and \\B_j\\ the rows corresponding to
term \\j\\. We add the following penalty to the weighted mean loss,
where \\W\\ is the sum of the observation weights. \$\$P(B) +
\frac{\rho}{2W}\\B\\\_F^2.\$\$ The group lasso or group elastic net
penalty \\P(B)\\ is defined in
[method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md).
It selects entire covariates, splines or interactions jointly across
treatment contrasts. The second term applies to all groups, including
those with zero penalty factors, and to the treatment main effects. It
ensures a finite solution even when an adjusted response lies outside
the support of the outcome. The argument `ridge` specifies \\\rho\\
(default 1).

The arguments `score.formula`, `group`, `standardize` and the penalty
sequence have the same interpretation as for
[`sq_loss_group_angle`](https://jaredhuling.org/personalized/reference/method_angle_scalar.md).
Cross-validation minimizes the weighted mean logistic or Poisson loss
evaluated at the original outcomes. With a common offset, the fitted
offset enters the validation predictor. With a linear correction, the
correction enters only the training loss.

## Relation to published methods

Qi et al. give a logistic formulation with simplex coding. The ridge
penalty, common offset and extension to the Poisson loss describe the
implementation in this package.

## References

Qi Z, Liu D, Fu H and Liu Y (2020), equations (18) and (22).
[doi:10.1080/01621459.2018.1529597](https://doi.org/10.1080/01621459.2018.1529597)
.

Yuan M and Lin Y (2006), for the group lasso penalty.
[doi:10.1111/j.1467-9868.2005.00532.x](https://doi.org/10.1111/j.1467-9868.2005.00532.x)
.

Meier L, van de Geer S and Buhlmann P (2008). The group lasso for
logistic regression.
[doi:10.1111/j.1467-9868.2007.00627.x](https://doi.org/10.1111/j.1467-9868.2007.00627.x)
.

Chen S, Tian L, Cai T and Yu M (2017), for the treatment scoring
framework. [doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676)
.

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md),
[method_lasso](https://jaredhuling.org/personalized/reference/method_lasso.md),
[treatment.effects](https://jaredhuling.org/personalized/reference/treatment.effects.md)
