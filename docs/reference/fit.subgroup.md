# Fitting subgroup identification models

Estimates benefit scores and treatment recommendations. See
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md)
for a guide to the available methods and
[`vignette("methods", package = "personalized")`](https://jaredhuling.org/personalized/articles/methods.md)
for their mathematical details and interpretation.

## Usage

``` r
fit.subgroup(
  x,
  y,
  trt,
  propensity.func = NULL,
  loss = all_losses,
  method = c("weighting", "a_learning"),
  match.id = NULL,
  augment.func = NULL,
  fit.custom.loss = NULL,
  cutpoint = 0,
  larger.outcome.better = TRUE,
  reference.trt = NULL,
  retcall = TRUE,
  target = c("population", "overlap"),
  tau = NULL,
  keep.nuisance = TRUE,
  ...,
  weights = NULL,
  target.weights = NULL,
  correction = NULL,
  score.formula = NULL,
  model = NULL,
  penalty = NULL,
  screen = NULL,
  flip = NULL,
  select = NULL,
  k = NULL
)
```

## Arguments

- x:

  The design matrix (not including intercept term)

- y:

  The response vector

- trt:

  Treatment assignment vector. The first observed factor level or
  smallest sorted value is the default reference.

- propensity.func:

  A function of `x`, `trt` and optionally `match.id` that returns
  treatment assignment probabilities. For two treatments, a scalar or
  vector gives the probability of the second level regardless of the
  reference treatment. For example, in a trial with equal allocation,
  use `create.propensity.function(probabilities = 0.5)`. If both
  `propensity.func` and `weights` are omitted, we use the observed
  treatment proportions. See
  [`create.propensity.function`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
  for estimation conditional on the covariates.

  For three or more treatments, supply a matrix with one column per
  treatment. Name the columns by treatment or supply them in treatment
  order. For population weighting, a vector of probabilities of the
  treatments received also suffices. Overlap weighting requires the full
  matrix.

- loss:

  Loss function for estimation of the benefit score. The choices are
  `"squared"` (default), `"logistic"`, `"poisson"`, `"cox"`,
  `"owl_logistic"` and `"owl_hinge"`. The last two use outcome weighted
  classification. The default fit uses squared error and a linear score
  with a lasso penalty. Use
  [`score.options`](https://jaredhuling.org/personalized/reference/score.options.md)
  to list the available combinations.

  Alternatively, supply a full name from
  [personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md),
  e.g., `"sq_loss_lasso"`, in place of the separate loss, model,
  penalty, screening and label reversal arguments. Each full name is a
  help topic, e.g.,
  [`?sq_loss_group_angle`](https://jaredhuling.org/personalized/reference/method_angle_scalar.md).

  [method_lasso](https://jaredhuling.org/personalized/reference/method_lasso.md)

  :   Linear scores with squared error, logistic or Poisson loss for two
      or more treatments.

  [method_gam](https://jaredhuling.org/personalized/reference/method_gam.md)

  :   Additive scores for the same three losses and two or more
      treatments.

  [method_xgboost](https://jaredhuling.org/personalized/reference/method_xgboost.md)

  :   Gradient boosted trees for the same three losses and two
      treatments.

  [method_cox](https://jaredhuling.org/personalized/reference/method_cox.md)

  :   Cox regression for right-censored outcomes.

  [method_owl_logistic](https://jaredhuling.org/personalized/reference/method_owl_logistic.md), [method_owl_hinge](https://jaredhuling.org/personalized/reference/method_owl_hinge.md)

  :   Outcome weighted classification by logistic regression or support
      vector machines.

  [method_angle_multivariate](https://jaredhuling.org/personalized/reference/method_angle_multivariate.md), [method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md), [method_angle_glm](https://jaredhuling.org/personalized/reference/method_angle_glm.md)

  :   Simplex coding for three or more treatments. The squared error
      fits differ in the response being modeled.

  [method_custom](https://jaredhuling.org/personalized/reference/method_custom.md)

  :   User-specified loss for two treatments.

- method:

  Use
  [`weighting`](https://jaredhuling.org/personalized/reference/method_weighting.md)
  for two or more treatments or
  [`a_learning`](https://jaredhuling.org/personalized/reference/method_a_learning.md)
  for two treatments. Outcome weighted learning requires weighting.

- match.id:

  A character, factor or integer vector identifying the matched set for
  each observation. For example, `c(1, 1, 1, 2, 2, 2, 2)` identifies
  sets of size three and four. Members of a matched set remain together
  during resampling. When assignment probabilities vary by matched set,
  specify them in `propensity.func`.

- augment.func:

  By default (`NULL`) we omit augmentation. Set `TRUE` to estimate a
  cross-fitted outcome model appropriate for the selected loss. For
  logistic and Poisson lasso, angle and XGBoost fits we use a linear
  correction estimated from the response probabilities or mean counts
  under each treatment. With squared error or outcome weighted learning
  we subtract a common fitted mean. With additive logistic or Poisson
  models and Cox regression we use a common link offset. Supply a
  function for a custom loss.

  Alternatively, use
  [`create.augmentation.function`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md)
  or a function of `x` and `y` with optional `trt`, `match.id` and
  `pi.x` arguments. For binary A-learning `pi.x` gives the probability
  of assigning the second treatment. For the logistic and Poisson
  corrections, return a matrix of fitted means with columns named by
  treatment. A vector supplies a common offset on the link scale. For
  squared error or outcome weighted learning return a common prediction
  on the response scale. During group penalty tuning, functions for a
  common prediction or offset must accept `newx` for prediction in the
  omitted fold.

  For squared error loss, one option is a regression of the outcome on
  the covariates alone.

      augment.func <- function(x, y) fitted(lm(y ~ x))

  Alternatively, we can include treatment and its interactions with the
  covariates and average the predictions for the two treatments. In this
  example we code treatment as 1 and -1.

      augment.func <- function(x, y, trt) {
          data <- data.frame(x, y, trt)
          lmod <- lm(y ~ x * trt)
          ## get predictions when trt = 1
          data$trt <- 1
          preds_1  <- predict(lmod, data)

          ## get predictions when trt = -1
          data$trt <- -1
          preds_n1 <- predict(lmod, data)

          ## return predictions averaged over trt
          return(0.5 * (preds_1 + preds_n1))
      }

  To supply a common logit offset we can return the fitted linear
  predictor.

      augment.func <- function(x, y) {
              bmod <- glm(y ~ x, family = binomial())
              return(predict(bmod, type = "link"))
          }
       

- fit.custom.loss:

  A function that minimizes a user-specified weighted loss for two
  treatments. See
  [method_custom](https://jaredhuling.org/personalized/reference/method_custom.md)
  for interpretation.

  Let \\D_M(y, v) = \partial M(y, v)/\partial v\\. Chen et al. (2017)
  consider losses for which \\D_M(y, v)\\ is increasing in \\v\\ for
  fixed \\y\\ and \\D_M(y, 0)\\ is monotone in \\y\\. For squared error
  loss, \\D_M(y, v) = -2(y - v)\\.

  The function must accept the modified design matrix `x`, the response
  `y`, the observation weights `weights` and a final `...`. The first
  column of `x` corresponds to the treatment main effect. Weight each
  observation's contribution to the loss by the corresponding element of
  `weights`.

  Optional arguments are `trt`, `n.trts`, `family`, `match.id` and
  `offset`. The last two give the matched set identifiers and the
  predictions from the augmentation model, respectively. If tuning by
  cross-validation, assign members of a matched set to the same fold.

  Return a named list containing the fitted `model`, a `predict`
  function and, if available, the estimated `coefficients`. The
  prediction function takes the original covariates and returns the
  benefit score on the linear predictor scale. In the examples below,
  `cbind(1, x)` includes the treatment main effect in the score.

  The first example uses squared error loss, \\M(y, v) = (y - v)^2\\.

       fit.custom.loss <- function(x, y, weights, ...) {
           fit <- lm(y ~ x - 1, weights = weights, ...)
           beta <- coef(fit)
           predict.score <- function(x) drop(tcrossprod(cbind(1, x), t(beta)))
           list(model = fit, predict = predict.score, coefficients = beta)
       }
       

  The second example uses \\M(y, v) = y\exp(-v)\\ for positive outcomes.

       fit.expo.loss <- function(x, y, weights, ...)
       {
           ## define loss function to be minimized
           expo.loss <- function(beta, x, y, weights) {
               sum(weights * y * exp(-drop(tcrossprod(x, t(beta)))))
           }

           # use optim() to minimize loss function
           opt <- optim(rep(0, NCOL(x)), fn = expo.loss, x = x, y = y, weights = weights)

           coefs <- opt$par

           pred <- function(x, type = "response") {
               drop(tcrossprod(cbind(1, x), t(coefs)))
           }

           # return list of required components
           list(predict = pred, model = opt, coefficients = coefs)
       }
       

- cutpoint:

  Cutoff on the benefit score scale. When larger outcomes are
  preferable, we recommend the best comparison treatment if its score
  exceeds the cutoff. Otherwise we recommend the reference treatment.
  Use a number, `"median"` or a quantile, e.g., `"quant75"`. Quantiles
  are estimated using the training sample. Multinomial outcome weighted
  learning compares all class scores directly.

- larger.outcome.better:

  Set to `FALSE` if smaller outcomes are preferable. This reverses the
  comparisons.

- reference.trt:

  Reference treatment. The default is the first observed factor level or
  the smallest sorted value. Outcome weighted learning uses the first
  level regardless of this argument.

- retcall:

  If `TRUE` (the default), the fitted object retains the call and the
  data, including the design matrix. These are required for
  [`crossfit.subgroup`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
  and
  [`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md).

- target:

  With propensity scores, population inverse weighting or generalized
  overlap weighting. With balancing weights, leave this argument at its
  default and specify the target via `target.weights`. See
  [`treatment.weights`](https://jaredhuling.org/personalized/reference/treatment.weights.md).
  Overlap requires method weighting.

- tau:

  Common horizon for right-censored restricted means. Specify before
  evaluation when possible. See
  [`subgroup.effects`](https://jaredhuling.org/personalized/reference/subgroup.effects.md)
  for the default.

- keep.nuisance:

  If `TRUE`, retain the fits from the propensity and augmentation
  helpers for prediction on new patients. With cross-fitting this
  requires an additional fit on the full training sample for each
  helper. Specify `FALSE` to omit these fits and the treatment-specific
  predictions. The predictions used to fit the benefit score are
  unchanged.

- ...:

  Options passed to the fitting function. For the corrected logistic and
  Poisson lasso and angle fits, see
  [linear_augmentation](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
  for the penalty and tuning arguments. A single `lambda` fits a fixed
  penalty. For the corrected lasso `ridge` defaults to 1 and `alpha`
  defaults to 1.

  For the three scalar fits with group penalties, supply a positive
  `lambda` to fit without tuning or a vector to choose by
  cross-validation. With a matrix of predictors and no `score.formula`,
  `group` gives a group label for each column. Columns with the same
  label enter the penalty jointly. The group lasso (`alpha = 1`)
  penalizes the sum of group norms on the weighted mean loss scale. The
  group elastic net (`0 < alpha < 1`) also penalizes their squared
  norms. Supply one nonnegative `penalty.factor` per group, in order of
  first appearance or named by group label. The default is 1 for each
  group. A zero factor exempts a term from both parts of this penalty.
  At least one factor must be positive. With `scale.groups = TRUE` we
  multiply the norm of each group by the square root of its number of
  columns. See
  [method_angle_scalar](https://jaredhuling.org/personalized/reference/method_angle_scalar.md).
  For logistic and Poisson losses we also apply a positive ridge penalty
  to all coefficients (`ridge = 1` on the summed loss scale). For these
  two losses, `lambda = 0` retains only the ridge penalty. See
  [method_angle_glm](https://jaredhuling.org/personalized/reference/method_angle_glm.md).
  By default we use `nlambda = 30` fractions of the smallest penalty
  that excludes all groups with positive factors, from 1 to
  `lambda.min.ratio = 0.01` on a log scale. Each training fold has its
  own maximum. Use `nfolds` (default 10) or `foldid` to specify folds.
  We refit the outcome model in each training fold and use the supplied
  assignment weights throughout tuning. Set `standardize = TRUE` to
  center and scale each column of the score design by its training mean
  and sample standard deviation within each fit. With
  `standardize = "group"` we center the columns and transform each group
  to have identity sample covariance. This requires full column rank
  within each centered group in each training sample. The default is
  `FALSE`. We report coefficients for the original columns. The group
  optimality tolerance is `thresh = 1e-7`, with `maxit = 5000` per
  penalty. The group fits and linearly corrected regressions use dense
  matrices.

  For the remaining penalized linear fits see
  [`cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html).
  For the additive fits see
  [`gam`](https://rdrr.io/pkg/mgcv/man/gam.html). Use `method.gam` to
  specify its smoothing parameter selection method. With three or more
  treatments the default is `"REML"`. For the contributions to each
  score see
  [`predict.subgroup_fitted`](https://jaredhuling.org/personalized/reference/predict.md)
  with `type = "terms"`. See
  [method_xgboost](https://jaredhuling.org/personalized/reference/method_xgboost.md)
  for tree parameters and early stopping, and
  [`weighted.ksvm`](https://jaredhuling.org/personalized/reference/weighted.ksvm.md)
  for kernel and cost parameters.

- weights:

  For `method = "weighting"`, nonnegative balancing weights for the
  treatments received or a function of `x` and `trt` that computes them.
  Specify by name and omit `propensity.func`. We rescale the weights to
  sum to the sample size within each treatment. Each treatment must have
  positive total weight. A-learning and the zero correction for logistic
  or Poisson loss require treatment probabilities.

  We call the function once per sample, without outcomes. A function may
  also declare `match.id` and `target.weights` arguments. It returns a
  vector or a list with component `weights` and optional components
  `target.weights` and `converged`. When present, `converged` must be
  `TRUE`. Use a function for validation or cross-fitting of the rule.
  See
  [`create.balancing.function`](https://jaredhuling.org/personalized/reference/create.balancing.function.md)
  for energy and entropy balancing and
  [method_weighting](https://jaredhuling.org/personalized/reference/method_weighting.md)
  for the target.

- target.weights:

  Nonnegative weights defining the target covariate distribution for
  `weights`. The default assigns equal mass to all patients. Specify
  these by name or return them from the weight function. The balancing
  weights should already represent this target. We use `target.weights`
  for
  [`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md)
  and pass them to weight functions that declare the argument. We do not
  multiply the balancing weights by them.

- correction:

  Choice of linear augmentation for logistic or Poisson lasso, angle and
  XGBoost fits. The default uses the pilot correction for
  `augment.func = TRUE` or a matrix of arm means. Set `"zero"` for the
  approximation at zero. Specifying either `"pilot"` or `"zero"`
  requests the correction even when `augment.func` is omitted. See
  [linear_augmentation](https://jaredhuling.org/personalized/reference/linear_augmentation.md).

- score.formula:

  Optional one-sided formula for the benefit score with
  `sq_loss_group_angle`, `logistic_loss_group_angle` or
  `poisson_loss_group_angle`. A term defines a group of coefficients
  across all treatment contrasts. For example,
  `~ splines::ns(age, df = 3) * stage` defines three groups for the age
  curve, stage and their interaction. Use the column names of `x` or
  `V1`, `V2`, etc. for an unnamed matrix. Supported terms include
  interactions, powers such as `I(age^2)`,
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html) and
  [`splines::bs()`](https://rdrr.io/r/splines/bs.html) with numeric
  degrees or degrees of freedom. Treatment main effects are always
  included. The basis is estimated separately in each training sample.
  Prediction and nuisance estimation use the original columns of `x`.
  The default uses a separate group for each column of `x`.

- model:

  Model for the benefit score. The default is `"linear"` except for
  `"owl_hinge"`, which uses `"svm"`. With `"gam"` we fit an additive
  model using simplex coding for three or more treatments. With
  `"xgboost"` we fit boosted trees for two treatments. For three or more
  treatments, `"angle"` uses simplex coding with a scalar outcome and
  `"multivariate"` uses a vector of transformed outcomes with squared
  error loss.

- penalty:

  For `"linear"`, `"lasso"` (default), `"ridge"` or `"elastic_net"`. For
  `"angle"`, `"ridge"` (default), `"group_lasso"` or `"group_net"`. For
  `"multivariate"`, `"group_lasso"` (default), `"ridge"` or
  `"group_net"`. The mixing parameter `alpha` defaults to 0.5 for
  elastic net penalties. For squared error, `penalty = "group_net"`
  alone retains the multivariate fit. Specify `model = "angle"` for the
  scalar fit. A `group` or `score.formula` specification also identifies
  the scalar model.

- screen:

  With `model = "gam"`, either `"none"` (default) or `"lasso"` for
  selection of covariates by a linear lasso fit prior to fitting the
  additive model. Screening requires two treatments.

- flip:

  For outcome weighted learning, `TRUE` reverses treatment labels for
  negative rewards and uses absolute rewards as weights. The default is
  `FALSE`. Reversal requires two treatments.

- select:

  For additive models, `TRUE` allows the entire contribution of a smooth
  to shrink toward zero. With `"all"`, each binary covariate also
  receives a separate quadratic penalty. The treatment main effect
  remains unpenalized. The default uses the usual smoothing penalties.
  Selection applies to the covariates retained after any screening. With
  three or more treatments, smoothing parameters are shared across
  treatment contrasts. See
  [method_gam](https://jaredhuling.org/personalized/reference/method_gam.md).

- k:

  Maximum basis dimension for each smooth in an additive score. Specify
  an integer of at least 3. The default is 10. The dimension is limited
  by the number of distinct training values. Centering removes one
  coefficient per smooth per treatment coordinate. Binary covariates
  enter linearly. Constant columns are omitted.

## Value

An object of class `"subgroup_fitted"`.

- weight.type:

  Source of weights, `"propensity"` or `"balancing"`.

- weights, weight.diagnostics:

  Analysis weights and their diagnostics by treatment. A-learning uses
  these weights only for evaluation.

- balance.spec:

  For stable and entropy weights supplied via
  [`create.balancing.function`](https://jaredhuling.org/personalized/reference/create.balancing.function.md),
  the method, balance formulas and tolerances used by
  [`covariate.balance`](https://jaredhuling.org/personalized/reference/covariate.balance.md).

- target, target.weights:

  Target population and relative mass of each patient in the target. For
  population inverse weighting, equal masses are implicit and
  `target.weights` is `NULL`.

- threshold:

  Numeric cutoff learned on training data.

- augmentation:

  Common offset or residual adjustment when fitted.

- correction, linear.correction:

  For a linearly augmented fit, the correction method and the value
  subtracted from each response.

- predict:

  A function that returns predicted benefit scores

- model:

  The underlying fit. Corrected lasso and angle fits report the
  penalties, coefficients and convergence diagnostics. With tuning they
  include `foldid`, validation predictions (`fit.preval`) and validation
  errors (`cvm`). For scalar group lasso, a list with the coefficient
  path, penalties, selected `lambda.min`, iterations and optimality
  residuals (`kkt`). With a formula or group labels, `groups` gives the
  group of each design column. Tuned fits also include the fold
  assignments, penalties, linear predictors for the treatment received
  and weighted validation losses (`foldid`, `fold.lambda`, `fit.preval`
  and `cvm`).

- coefficients:

  If the underlying subgroup identification model is parametric,
  `coefficients` will contain the estimated coefficients of the model.

- call:

  The call that produced the returned object. If `retcall = TRUE`, this
  will contain all objects supplied to `fit.subgroup()`

- family:

  The family corresponding to the outcome provided

- loss:

  The loss function used

- method:

  The method used (either weighting or A-learning)

- propensity.func:

  The propensity score function used

- larger.outcome.better:

  If larger outcomes are preferred for this model

- cutpoint:

  Benefit score cutoff value used for determining subgroups

- var.names:

  The names of all variables used

- n.trts:

  The number of treatment levels

- comparison.trts:

  All treatment levels other than the reference level

- reference.trt:

  Reference treatment used in the fit.

- trts:

  All treatment levels

- trt.received:

  The vector of treatment assignments

- pi.x:

  A vector of propensity scores or `NULL` with balancing weights.

- nuisance:

  When requested, a list with components `propensity` and `outcome`.
  Each is a
  [`fit.nuisance`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
  result or `NULL` for an omitted outcome model or an ordinary callback.
  For example, `predict(fit$nuisance$outcome, newx)` gives the fitted
  outcome means by treatment for an uncensored response.

- y:

  A vector of outcomes

- benefit.scores:

  Loss-specific benefit scores. Use treatment.effects for outcome
  contrasts

- recommended.trts:

  Treatment recommended for each patient.

- subgroup.trt.effects:

  Weighted comparisons in the training sample from
  [`subgroup.effects`](https://jaredhuling.org/personalized/reference/subgroup.effects.md).
  See
  [`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
  for assessment by resampling.

- individual.trt.effects:

  Estimates from
  [`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md).

## Worked example

Estimation and evaluation in a randomized trial.
[`vignette("usage_of_the_personalized_package", package = "personalized")`](https://jaredhuling.org/personalized/articles/usage_of_the_personalized_package.md).

## References

Huling JD and Yu M (2021). Subgroup identification using the
personalized package. Journal of Statistical Software, 98(5), 1-60.
[doi:10.18637/jss.v098.i05](https://doi.org/10.18637/jss.v098.i05) .

Chen S, Tian L, Cai T and Yu M (2017). A general statistical framework
for subgroup identification and comparative treatment scoring.
Biometrics, 73, 1199-1209.
[doi:10.1111/biom.12676](https://doi.org/10.1111/biom.12676) .

For references specific to the selected loss see
[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md).

## See also

[personalized_methods](https://jaredhuling.org/personalized/reference/personalized_methods.md)
for the methods index and references,
[`predict.subgroup_fitted`](https://jaredhuling.org/personalized/reference/predict.md),
[`treatment.effects`](https://jaredhuling.org/personalized/reference/treatment.effects.md),
[`plot.subgroup_fitted`](https://jaredhuling.org/personalized/reference/plot.md),
[`print.subgroup_fitted`](https://jaredhuling.org/personalized/reference/print.md),
[`validate.subgroup`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
and
[`policy.value`](https://jaredhuling.org/personalized/reference/policy.value.md).

## Examples

``` r
library(personalized)

set.seed(123)
n.obs  <- 500
n.vars <- 15
x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)


# simulate non-randomized treatment
xbetat   <- 0.5 + 0.5 * x[,7] - 0.5 * x[,9]
trt.prob <- exp(xbetat) / (1 + exp(xbetat))
trt01    <- rbinom(n.obs, 1, prob = trt.prob)

trt      <- 2 * trt01 - 1

# simulate response
# delta below drives treatment effect heterogeneity
delta <- 2 * (0.5 + x[,2] - x[,3] - x[,11] + x[,1] * x[,12] )
xbeta <- x[,1] + x[,11] - 2 * x[,12]^2 + x[,13] + 0.5 * x[,15] ^ 2
xbeta <- xbeta + delta * trt

# continuous outcomes
y <- drop(xbeta) + rnorm(n.obs, sd = 2)

# binary outcomes
y.binary <- 1 * (xbeta + rnorm(n.obs, sd = 2) > 0 )

# count outcomes
y.count <- round(abs(xbeta + rnorm(n.obs, sd = 2)))

# time-to-event outcomes
surv.time <- exp(-20 - xbeta + rnorm(n.obs, sd = 1))
cens.time <- exp(rnorm(n.obs, sd = 3))
y.time.to.event  <- pmin(surv.time, cens.time)
status           <- 1 * (surv.time <= cens.time)

# create function for fitting propensity score model
prop.func <- function(x, trt)
{
    # fit propensity score model
    propens.model <- cv.glmnet(y = trt,
                               x = x, family = "binomial")
    pi.x <- predict(propens.model, s = "lambda.min",
                    newx = x, type = "response")[,1]
    pi.x
}


####################  Continuous outcomes ################################


subgrp.model <- fit.subgroup(x = x, y = y,
                           trt = trt01,
                           propensity.func = prop.func,
                           loss   = "sq_loss_lasso",
                           nfolds = 3)

summary(subgrp.model)
#> Target population  population 
#> family:    gaussian 
#> loss:      sq_loss_lasso 
#> method:    weighting 
#> cutpoint:  0 
#> propensity 
#> function:  propensity.func 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Outcomes:
#>                 Recommended 0      Recommended 1
#> Received 0   -5.8555 (n = 83) -27.1991 (n = 118)
#> Received 1 -25.4946 (n = 122)  -2.9413 (n = 177)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                          19.6392 (n = 205) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                          24.2578 (n = 295) 
#> 
#> These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
#> 
#> ---------------------------------------------------
#> 
#> Benefit score quantiles (f(X) for 1 vs 0): 
#>      0%     25%     50%     75%    100% 
#> -33.717  -5.650   2.258   9.677  31.843 
#> 
#> ---------------------------------------------------
#> 
#> Summary of individual treatment effects: 
#> E[Y|T=1, X] - E[Y|T=0, X]
#> 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> -67.433 -11.299   4.515   4.691  19.354  63.686 
#> Benefit score coefficients
#> 10 of 15 predictors selected
#>              1-vs-0
#> (Intercept)  2.5830
#> V2           2.3624
#> V3          -2.2780
#> V5          -0.1731
#> V6           0.5405
#> V7          -0.1292
#> V8           0.5990
#> V10          0.6615
#> V11         -0.9290
#> V13          1.4600
#> V15          0.6105

# estimates of the individual-specific
# treatment effect estimates:
subgrp.model$individual.trt.effects
#> Summary of individual treatment effects: 
#> E[Y|T=1, X] - E[Y|T=0, X]
#> 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> -67.433 -11.299   4.515   4.691  19.354  63.686 

# Linear screening followed by an additive benefit score

# \donttest{
subgrp.modelg <- fit.subgroup(x = x, y = y,
                            trt = trt01,
                            propensity.func = prop.func,
                            loss = "squared", model = "gam",
                            screen = "lasso",
                            method.gam = "REML",     # option for gam
                            nfolds = 5)              # option for cv.glmnet

subgrp.modelg
#> Target population  population 
#> family:    gaussian 
#> loss:      sq_loss_lasso_gam 
#> method:    weighting 
#> cutpoint:  0 
#> propensity 
#> function:  propensity.func 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Outcomes:
#>                 Recommended 0      Recommended 1
#> Received 0   -8.8577 (n = 87) -24.1212 (n = 114)
#> Received 1 -25.6498 (n = 121)  -2.5223 (n = 178)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                          16.7921 (n = 208) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                           21.599 (n = 292) 
#> 
#> These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
#> 
#> ---------------------------------------------------
#> 
#> Benefit score quantiles (f(X) for 1 vs 0): 
#>      0%     25%     50%     75%    100% 
#> -63.769  -7.560   2.537  11.670  44.612 
#> 
#> ---------------------------------------------------
#> 
#> Summary of individual treatment effects: 
#> E[Y|T=1, X] - E[Y|T=0, X]
#> 
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> -127.537  -15.119    5.073    4.151   23.339   89.225 
# }

####################  Using an augmentation function #####################
## augmentation funcions involve modeling the conditional mean E[Y|T, X]
## and returning predictions that are averaged over the treatment values
## return <- 1/2 * (hat{E}[Y|T=1, X] + hat{E}[Y|T=-1, X])
##########################################################################

augment.func <- function(x, y, trt) {
    data <- data.frame(x, y, trt)
    xm <- model.matrix(y~trt*x-1, data = data)

    lmod <- cv.glmnet(y = y, x = xm)
    ## get predictions when trt = 1
    data$trt <- 1
    xm <- model.matrix(y~trt*x-1, data = data)
    preds_1  <- predict(lmod, xm, s = "lambda.min")

    ## get predictions when trt = -1
    data$trt <- -1
    xm <- model.matrix(y~trt*x-1, data = data)
    preds_n1  <- predict(lmod, xm, s = "lambda.min")

    ## return predictions averaged over trt
    return(0.5 * (preds_1 + preds_n1))
}

# \donttest{
subgrp.model.aug <- fit.subgroup(x = x, y = y,
                           trt = trt01,
                           propensity.func = prop.func,
                           augment.func    = augment.func,
                           loss   = "sq_loss_lasso",
                           nfolds = 3)              # option for cv.glmnet

summary(subgrp.model.aug)
#> Target population  population 
#> family:    gaussian 
#> loss:      sq_loss_lasso 
#> method:    weighting 
#> cutpoint:  0 
#> augmentation 
#> function: augment.func 
#> propensity 
#> function:  propensity.func 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Outcomes:
#>                Recommended 0      Recommended 1
#> Received 0  -5.7339 (n = 71) -23.5294 (n = 130)
#> Received 1 -28.097 (n = 108)  -2.6328 (n = 191)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                          22.3631 (n = 179) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                          20.8966 (n = 321) 
#> 
#> These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
#> 
#> ---------------------------------------------------
#> 
#> Benefit score quantiles (f(X) for 1 vs 0): 
#>      0%     25%     50%     75%    100% 
#> -22.765  -2.739   2.656   8.464  24.722 
#> 
#> ---------------------------------------------------
#> 
#> Summary of individual treatment effects: 
#> E[Y|T=1, X] - E[Y|T=0, X]
#> 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> -45.530  -5.478   5.311   6.087  16.929  49.445 
#> Benefit score coefficients
#> 8 of 15 predictors selected
#>              1-vs-0
#> (Intercept)  3.1945
#> V2           1.6699
#> V3          -1.8406
#> V6           0.1337
#> V8           0.4946
#> V10          0.0819
#> V11         -0.5356
#> V13          0.8944
#> V15          0.6907
# }

####################  Binary outcomes ####################################

# use logistic loss for binary outcomes
subgrp.model.bin <- fit.subgroup(x = x, y = y.binary,
                           trt = trt01,
                           propensity.func = prop.func,
                           loss   = "logistic_loss_lasso",
                           type.measure = "auc",    # option for cv.glmnet
                           nfolds = 3)              # option for cv.glmnet

subgrp.model.bin
#> Target population  population 
#> family:    binomial 
#> loss:      logistic_loss_lasso 
#> method:    weighting 
#> cutpoint:  0 
#> propensity 
#> function:  propensity.func 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Outcomes:
#>               Recommended 0    Recommended 1
#> Received 0   0.546 (n = 80) 0.1742 (n = 121)
#> Received 1 0.1881 (n = 117) 0.5247 (n = 182)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                           0.3579 (n = 197) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                           0.3505 (n = 303) 
#> 
#> These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
#> 
#> ---------------------------------------------------
#> 
#> Benefit score quantiles (f(X) for 1 vs 0): 
#>      0%     25%     50%     75%    100% 
#> -1.6811 -0.2480  0.1520  0.5635  1.8894 
#> 
#> ---------------------------------------------------
#> 
#> Summary of individual treatment effects: 
#> E[Y|T=1, X] - E[Y|T=0, X]
#> 
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> -0.68609 -0.12335  0.07583  0.07378  0.27454  0.73738 


####################  Count outcomes #####################################

# use poisson loss for count/poisson outcomes
subgrp.model.poisson <- fit.subgroup(x = x, y = y.count,
                           trt = trt01,
                           propensity.func = prop.func,
                           loss   = "poisson_loss_lasso",
                           type.measure = "mse",    # option for cv.glmnet
                           nfolds = 3)              # option for cv.glmnet

subgrp.model.poisson
#> Target population  population 
#> family:    poisson 
#> loss:      poisson_loss_lasso 
#> method:    weighting 
#> cutpoint:  0 
#> propensity 
#> function:  propensity.func 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Outcomes:
#>                Recommended 0 Recommended 1
#> Received 0 24.5592 (n = 201)   NaN (n = 0)
#> Received 1 22.2313 (n = 299)   NaN (n = 0)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                           2.3279 (n = 500) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                                NaN (n = 0) 
#> 
#> These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
#> 
#> ---------------------------------------------------
#> 
#> Benefit score quantiles (f(X) for 1 vs 0): 
#>      0%     25%     50%     75%    100% 
#> -0.6384 -0.6384 -0.6384 -0.6384 -0.6384 
#> 
#> ---------------------------------------------------
#> 
#> Summary of individual treatment effects: 
#> E[Y|T=1, X] - E[Y|T=0, X]
#> 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  -1.365  -1.365  -1.365  -1.365  -1.365  -1.365 


####################  Time-to-event outcomes #############################

library(survival)
# \donttest{
subgrp.model.cox <- fit.subgroup(x = x, y = Surv(y.time.to.event, status),
                           trt = trt01,
                           propensity.func = prop.func,
                           loss   = "cox_loss_lasso",
                           nfolds = 3)              # option for cv.glmnet

subgrp.model.cox
#> Target population  population 
#> Restricted mean horizon  33.34118 
#> family:    cox 
#> loss:      cox_loss_lasso 
#> method:    weighting 
#> cutpoint:  0 
#> propensity 
#> function:  propensity.func 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Outcomes:
#>                Recommended 0     Recommended 1
#> Received 0 10.6216 (n = 139)    8.312 (n = 62)
#> Received 1  4.7916 (n = 199) 13.2384 (n = 100)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                           5.8301 (n = 338) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                           4.9264 (n = 162) 
#> 
#> These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
#> 
#> ---------------------------------------------------
#> 
#> Benefit score quantiles (f(X) for 1 vs 0): 
#>      0%     25%     50%     75%    100% 
#> -0.9794 -0.3823 -0.1548  0.0773  0.9818 
#> 
#> ---------------------------------------------------
#> 
#> Cox score transform exp(-score), not a survival time ratio 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3746  0.9256  1.1674  1.2331  1.4656  2.6628 
# }


####################  Using custom loss functions ########################

## Logistic loss with an optional offset
fit.custom.loss.bin <- function(x, y, weights, offset, ...) {
    fit <- glm(y ~ x - 1, weights = weights, offset = offset,
               family = binomial(), ...)
    beta <- coef(fit)
    # The benefit score excludes the outcome model offset.
    predict.score <- function(x) drop(cbind(1, x) %*% beta)
    list(model = fit, predict = predict.score, coefficients = beta)
}

# \donttest{
subgrp.model.bin.cust <- fit.subgroup(x = x, y = y.binary,
                                 trt = trt01,
                                 propensity.func = prop.func,
                                 fit.custom.loss = fit.custom.loss.bin)
#> Warning: non-integer #successes in a binomial glm!

subgrp.model.bin.cust
#> Target population  population 
#> family:    gaussian 
#> loss:      custom 
#> method:    weighting 
#> cutpoint:  0 
#> propensity 
#> function:  propensity.func 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Outcomes:
#>               Recommended 0    Recommended 1
#> Received 0  0.4712 (n = 92) 0.1761 (n = 109)
#> Received 1 0.1818 (n = 149) 0.5965 (n = 150)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                           0.2894 (n = 241) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                           0.4205 (n = 259) 
#> 
#> These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
#> 
#> ---------------------------------------------------
#> 
#> Benefit score quantiles (f(X) for 1 vs 0): 
#>       0%      25%      50%      75%     100% 
#> -2.98687 -0.61130  0.06939  0.93541  3.32689 
#> 
#> ---------------------------------------------------
#> 
# }


## Exponential loss for positive outcomes

fit.expo.loss <- function(x, y, weights, ...)
{
    expo.loss <- function(beta, x, y, weights) {
        sum(weights * y * exp(-drop(x %*% beta)))
    }

    # use optim() to minimize loss function
    opt <- optim(rep(0, NCOL(x)), fn = expo.loss, x = x, y = y, weights = weights)

    coefs <- opt$par

    pred <- function(x, type = "response") {
        tcrossprod(cbind(1, x), t(coefs))
    }

    # return list of required components
    list(predict = pred, model = opt, coefficients = coefs)
}

# \donttest{
subgrp.model.expo <- fit.subgroup(x = x, y = y.count,
                                  trt = trt01,
                                  propensity.func = prop.func,
                                  fit.custom.loss = fit.expo.loss)

subgrp.model.expo
#> Target population  population 
#> family:    gaussian 
#> loss:      custom 
#> method:    weighting 
#> cutpoint:  0 
#> propensity 
#> function:  propensity.func 
#> 
#> benefit score: f(x), 
#> Trt recom = 1*I(f(x)>c)+0*I(f(x)<=c) where c is 'cutpoint'
#> 
#> Average Outcomes:
#>                Recommended 0     Recommended 1
#> Received 0 30.4423 (n = 142)  15.3946 (n = 59)
#> Received 1 15.0464 (n = 112) 27.9179 (n = 187)
#> 
#> Treatment effects conditional on subgroups:
#> Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
#>                          15.3959 (n = 254) 
#> Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
#>                          12.5233 (n = 246) 
#> 
#> These in-sample estimates can be optimistic. Use validate.subgroup() for resampling diagnostics.
#> 
#> ---------------------------------------------------
#> 
#> Benefit score quantiles (f(X) for 1 vs 0): 
#>        0%       25%       50%       75%      100% 
#> -1.414203 -0.326411 -0.003262  0.379219  1.989184 
#> 
#> ---------------------------------------------------
#> 
# }

```
