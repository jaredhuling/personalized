# Gradient boosted trees for the benefit score

For two treatments we fit a sum of regression trees. Use
`sq_loss_xgboost` for squared error, `logistic_loss_xgboost` for binary
outcomes and `poisson_loss_xgboost` for counts. Both weighting and
A-learning are available.

## Fitting and interpretation

For a predictor \\v=g+mf\\ and inverse link \\h\\, the gradient with
respect to the tree prediction is \\wm(h(v)-y)\\ and the second
derivative is \\wm^2 h'(v)\\. Here \\m\\ is the treatment multiplier and
\\w\\ is the fitting weight. The tree prediction estimates the benefit
score. For example, twice the score estimates the mean difference under
weighting with squared error loss.

With `augment.func = TRUE` and logistic or Poisson loss we use
[linear_augmentation](https://jaredhuling.org/personalized/reference/linear_augmentation.md).
We set \\g=0\\ and replace \\y\\ by \\y-c\\ in the gradient. We
re-estimate the outcome model in each training sample and use the
original outcomes in the validation loss.

## Tuning

Supply one set of tree parameters in `params`, e.g.,
`list(max_depth = 2, eta = 0.05)`. Use `nrounds`, `nfold` and
`early_stopping_rounds` to control cross-validation for the number of
boosting iterations. This does not tune the depth or learning rate.
Deeper trees allow the contribution of one covariate to depend on the
values of others and can require substantially more data.

## References

Chen T and Guestrin C (2016). XGBoost: A scalable tree boosting system.
[doi:10.1145/2939672.2939785](https://doi.org/10.1145/2939672.2939785) .

Chen S, Tian L, Cai T and Yu M (2017), Section 2, for the treatment
scoring framework.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

## See also

[fit.subgroup](https://jaredhuling.org/personalized/reference/fit.subgroup.md),
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
[method_lasso](https://jaredhuling.org/personalized/reference/method_lasso.md),
[method_gam](https://jaredhuling.org/personalized/reference/method_gam.md),
[treatment.effects](https://jaredhuling.org/personalized/reference/treatment.effects.md)
