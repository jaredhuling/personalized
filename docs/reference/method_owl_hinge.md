# Outcome weighted support vector machines

For two treatments we fit a support vector machine with an
observation-specific cost. With class label \\T\\ equal to 1 or -1 the
loss is \\\max(0,1-Tf(x))\\. The fitted margin determines which
treatment we recommend.

## Choice of weights

With `owl_hinge_loss` we multiply the treatment weight by \\R-\min_i
R_i\\, where \\R\\ is the outcome less any augmentation. With
`owl_hinge_flip_loss` we reverse the label if \\R\<0\\ and use
\\\|R\|\\. See
[method_owl_logistic](https://jaredhuling.org/personalized/reference/method_owl_logistic.md).

## Tuning and interpretation

A nonlinear kernel allows complex decision boundaries. We tune by
weighted classification accuracy. Inspect the solver status in
[`weighted.ksvm`](https://jaredhuling.org/personalized/reference/weighted.ksvm.md)
when assessing convergence. The magnitude of the margin has no direct
interpretation as a treatment effect.

## References

Zhao Y, Zeng D, Rush AJ and Kosorok MR (2012). Estimating individualized
treatment rules using outcome weighted learning.
[doi:10.1080/01621459.2012.695674](https://doi.org/10.1080/01621459.2012.695674)
.

Chen S, Tian L, Cai T and Yu M (2017), p. 1203.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[weighted.ksvm](https://jaredhuling.org/personalized/reference/weighted.ksvm.md),
[method_owl_logistic](https://jaredhuling.org/personalized/reference/method_owl_logistic.md)
