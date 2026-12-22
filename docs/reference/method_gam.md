# Additive benefit scores

With squared error, logistic or Poisson loss we estimate an additive
benefit score. Each continuous covariate contributes a smooth function
and each binary covariate contributes a linear term. We center each
contribution over the training observations before multiplying by the
treatment indicator or simplex coordinate. Thus the constant term is the
unweighted training mean of the fitted score.

## Treatment comparisons

For two treatments we estimate \\f(x)=\beta_0+\sum_j f_j(x_j)\\ by
weighting or A-learning. For \\K\\ treatments with \\K\>2\\ we use
weighting and model the linear predictor under treatment \\a\\ as
\$\$g(x)+v_a^\top\\\beta_0+\sum_j F_j(x_j)\\,\$\$ where \\g\\ is a
common offset, \\v_a\\ is the unit simplex vertex for treatment \\a\\
and \\F_j\\ has \\K-1\\ components. See
[method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md)
and
[method_angle_glm](https://jaredhuling.org/personalized/reference/method_angle_glm.md).
The smoothing parameter for each covariate is shared across coordinates.
The curves may differ across treatments. A change of orthonormal
coordinates preserves the sum of the quadratic penalties.

For a comparison with treatment \\r\\, the contribution of covariate
\\j\\ is \\(v_a-v_r)^\top F_j(x_j)\\. See
[`predict.subgroup_fitted`](https://jaredhuling.org/personalized/reference/predict.md)
with `type = "terms"`.

## Choice of variables

With `model = "gam"`, all covariates enter the additive model by
default, apart from constant columns. For two treatments, with
`screen = "lasso"` we first fit a linear score with a lasso penalty and
retain the selected covariates. This can reduce the number of smooths
substantially. It can also exclude a covariate for which the benefit is
U-shaped.

The usual smoothing penalty leaves the linear component of a smooth
unpenalized. With `select = TRUE`, a second penalty allows shrinkage of
the entire smooth toward zero (Marra and Wood, 2011). With
`select = "all"`, a separate penalty is applied to the squared norm of
the coefficient vector of each binary covariate. For two treatments this
is the squared coefficient. The treatment main effect is unpenalized.
These penalties can result in negligible fitted effects. They generally
do not yield exact zeros. See
[gam.selection](https://rdrr.io/pkg/mgcv/man/gam.selection.html) and
[gam.models](https://rdrr.io/pkg/mgcv/man/gam.models.html). We use
centered thin plate regression splines via
[`ti`](https://rdrr.io/pkg/mgcv/man/te.html). With three or more
treatments we use a single identity penalty for each penalized binary
term and link the corresponding smooths by covariate. The same training
values determine the basis in each coordinate. We set `idLinksBases` and
`scalePenalty` to `FALSE` in
[`gam.control`](https://rdrr.io/pkg/mgcv/man/gam.control.html) to avoid
pooling repeated copies of each covariate and rescaling penalties by
coordinate.

The argument `method.gam` specifies the criterion for estimating the
smoothing parameters, e.g., `"REML"` for restricted maximum likelihood.
For three or more treatments the default is `"REML"`. For two treatments
we use the default in [`gam`](https://rdrr.io/pkg/mgcv/man/gam.html).
With three or more treatments and no supplied `control`, the Newton
convergence tolerance for smoothing parameter selection is `1e-8`. A
supplied `sp` vector has one entry per shared penalty. With
`select = "all"`, the binary covariates occur first. Next, each smooth
has an entry for curvature and, with selection, a second entry for its
linear component. Each set of covariates follows the column order of
`x`. Omit `paraPen`, `H` and `min.sp` for these fits. With linear
screening the default `gamma` is \\\sqrt{(p+1)/(s+1)}\\, where \\p\\ is
the number of covariates before screening and \\s\\ is the number of
retained smooths. Without screening the default is 1.

## Interpretation

For two treatments the score has the same interpretation as in
[method_lasso](https://jaredhuling.org/personalized/reference/method_lasso.md).
With three or more treatments the squared error scores estimate
conditional mean differences. With logistic and Poisson losses they
estimate contrasts on the linear predictor scale.
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
accounts for the common offset in the transformation to the outcome
scale. Additivity restricts how the score can vary jointly with two or
more covariates.

## References

Huling JD and Yu M (2021). Subgroup identification using the
personalized package.
[doi:10.18637/jss.v098.i05](https://doi.org/10.18637/jss.v098.i05) .

Wood SN (2004). Stable and efficient multiple smoothing parameter
estimation for generalized additive models.
[doi:10.1198/016214504000000980](https://doi.org/10.1198/016214504000000980)
.

Marra G and Wood SN (2011). Practical variable selection for generalized
additive models.
[doi:10.1016/j.csda.2011.02.004](https://doi.org/10.1016/j.csda.2011.02.004)
.

Qi Z, Liu D, Fu H and Liu Y (2020). Multi-armed angle-based direct
learning for estimating optimal individualized treatment rules with
various outcomes.
[doi:10.1080/01621459.2018.1529597](https://doi.org/10.1080/01621459.2018.1529597)
.

Park H, Petkova E, Tarpey T and Ogden RT (2022). A sparse additive model
for treatment effect-modifier selection.
[doi:10.1093/biostatistics/kxaa032](https://doi.org/10.1093/biostatistics/kxaa032)
.

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[score.options](https://jaredhuling.org/personalized/reference/score.options.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_owl_logistic](https://jaredhuling.org/personalized/reference/method_owl_logistic.md),
[method_xgboost](https://jaredhuling.org/personalized/reference/method_xgboost.md)
