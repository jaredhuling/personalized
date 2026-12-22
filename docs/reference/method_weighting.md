# Weighting for a common target population

With inverse probability weighting, a patient who receives treatment
\\a\\ contributes weight \\b(x)/p_a(x)\\, where \\p_a(x)\\ is the
conditional probability of receiving treatment \\a\\. Thus, given the
covariates, each treatment contributes equally in expectation.

## Two treatments

We multiply the benefit score by 1 for the comparison treatment and by
-1 for the reference treatment. With squared error loss, twice the
population minimizer is the conditional mean difference.

## Three or more treatments

For inverse probability weighting specify the probability of the
observed treatment for each patient or supply a matrix with a column for
each treatment. The latter is required for overlap weights. See
[method_lasso](https://jaredhuling.org/personalized/reference/method_lasso.md)
and
[method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md)
for two ways of coding treatment.

## Target population

The default is \\b(x)=1\\. With `target = "overlap"`, \\b(x)=1/\sum_j
p_j(x)^{-1}\\. The latter gives less weight to covariate values at which
any one treatment is unlikely. The target population for marginal
comparisons changes accordingly. With a restricted model for the score,
the fitted rule can also change.

## Balancing weights

Alternatively, we can choose weights for the patients receiving each
treatment to approximate a common target distribution of the covariates.
Energy and kernel balancing minimize discrepancies between covariate
distributions with a penalty on weight variability (Huling and Mak,
2024, Kallus, 2020). Stable and entropy balancing constrain differences
in means of specified functions of the covariates (Zubizarreta, 2015,
Hainmueller, 2012, Wang and Zubizarreta, 2020). In
[`fit.subgroup`](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
supply the weights directly or specify a function that computes them,
e.g.,
[`create.balancing.function`](https://jaredhuling.org/personalized/reference/create.balancing.function.md).
With stable weights, `target` in
[`create.balancing.function()`](https://jaredhuling.org/personalized/reference/create.balancing.function.md)
specifies functions whose means should agree with their target means.
The argument `balance` specifies functions whose means should agree
across treatments. The two formulas can include different terms and have
different tolerances. Given weights \\v_i\\ for the treatments received,
we use \$\$w_i = n v_i / \sum\_{j:A_j=A_i} v_j,\$\$ where \\n\\ is the
sample size. Each treatment then contributes the same total weight
regardless of the original scale. This normalization reproduces inverse
weighting by the observed treatment proportions when the weights are
constant within treatments.

For a target other than the empirical distribution, supply the relative
mass of each patient in that target via `target.weights`. Agreement of a
few covariate means alone does not ensure that the treatment groups
represent the same covariate distribution. See
[`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
for comparisons within subgroups.

## References

Chen S, Tian L, Cai T and Yu M (2017), Section 2 and Web Appendix G.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

Li F and Li F (2019). Propensity score weighting for causal inference
with multiple treatments.
[doi:10.1214/19-AOAS1282](https://doi.org/10.1214/19-AOAS1282) .

Hainmueller J (2012). Entropy balancing for causal effects.
[doi:10.1093/pan/mpr025](https://doi.org/10.1093/pan/mpr025) .

Huling JD and Mak S (2024). Energy balancing of covariate distributions.
[doi:10.1515/jci-2022-0029](https://doi.org/10.1515/jci-2022-0029) .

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

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_a_learning](https://jaredhuling.org/personalized/reference/method_a_learning.md),
[treatment.weights](https://jaredhuling.org/personalized/reference/treatment.weights.md),
[check.overlap](https://jaredhuling.org/personalized/reference/check.overlap.md)
