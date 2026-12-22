# Propensity score estimation and outcome augmentation

In an observational study we may need both a model for treatment
assignment and a model for the outcome. The propensity score
\\p(x)=P(A=1\mid X=x)\\ accounts for differences in treatment assignment
with the covariates \\X\\. An estimate of the conditional mean outcome
\\\mu_a(x)\\ under treatment \\a\\ can be used to improve the efficiency
of estimation of the benefit score. We refer to these two models as
nuisance models since the primary quantity of interest is the treatment
contrast.

The choice of augmentation depends on the loss and the scale of the
outcome predictions. For a continuous outcome with squared error loss we
can subtract a common prognostic function from the outcome. For a binary
outcome we can either include a common log odds offset or use the two
estimated probabilities to correct the logistic loss. These choices
differ in the information required to estimate treatment effects for new
patients.

| Use of the outcome regression in [`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md) | Specification in [`create.augmentation.function()`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md) | Information from the outcome model needed for prediction of a mean difference |
|:---|:---|:---|
| [Subtraction of a prognostic function](#outcome-regression) with squared error loss | `scale = "response"`, equivalent to `"link"` for a Gaussian model | None |
| [Offset](#choosing-an-augmentation-scale) with logistic or Poisson loss | `scale = "link"`, the default | Fitted log odds or log means for the new patients |
| Linear correction for [logistic](#linear-augmentation-for-binary-outcomes) or [Poisson](#linear-augmentation-for-count-outcomes) loss | `scale = "arm.means"` | None |

For a supported logistic or Poisson fit, `augment.func = TRUE` requests
the linear correction with the default outcome learner. The `correction`
column of
[`score.options()`](https://jaredhuling.org/personalized/reference/score.options.md)
indicates which fits support this option. In A-learning, prediction of a
mean difference under either of these losses also requires the
probability of treatment assignment. See [outcome
augmentation](https://jaredhuling.org/personalized/articles/methods.html#augmentation)
for the population estimating equations.

## Continuous outcomes in an observational study

Treatment assignment depends on the first and ninth covariates. We
assume no unmeasured confounding and that larger outcomes are
preferable. The conditional mean under treatment \\a\\ is
\\g(x)+(2a-1)f(x)\\. The difference between treatments 1 and 0 is
therefore \\2f(x)\\. In this example the first and fourth covariates
enter both the prognostic function \\g\\ and the benefit score \\f\\.

``` r
library(personalized)
```

    ## Warning: package 'Matrix' was built under R version 4.5.2

    ## Warning: package 'ggplot2' was built under R version 4.5.2

``` r
set.seed(1)
n.obs  <- 500
n.vars <- 10
x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)

# simulate non-randomized treatment
xbetat   <- 0.5 + 0.25 * x[,9] - 0.25 * x[,1]
trt.prob <- plogis(xbetat)
trt      <- rbinom(n.obs, 1, prob = trt.prob)

# The coefficient of the signed treatment is half the mean difference
delta <- 0.5 + x[,2] - 0.5*x[,3] - x[,1] + x[,1]*x[,4]

# simulate main effects g(X)
xbeta <- 2 * x[,1] + 3 * x[,4] - 0.25 * x[,2]^2 + 2 * x[,3] + 0.25 * x[,5] ^ 2
xbeta <- xbeta + delta * (2 * trt - 1)

# simulate continuous outcomes
y <- drop(xbeta) + rnorm(n.obs, sd = 3)
```

### Propensity score estimation

We use
[`create.propensity.function()`](https://jaredhuling.org/personalized/reference/create.propensity.function.md)
to fit a penalized logistic regression for the treatment assignment.
With cross-fitting, each patient’s treatment probability is estimated
from a model fitted to the other folds. This avoids using a patient’s
treatment assignment to predict that same assignment. Regularization can
still introduce bias. See [Chernozhukov et
al. (2018)](https://doi.org/10.1111/ectj.12097) for cross-fitting.

``` r
prop.func <- create.propensity.function(crossfit = TRUE,
                                        nfolds.crossfit = 4,
                                        cv.glmnet.args = list(nfolds = 3))
```

We examine the estimated assignment probabilities by treatment received.
Near either endpoint of the unit interval, patients who received the
less common treatment can have large inverse probability weights.

``` r
check.overlap(x, trt, prop.func)
```

![Estimated treatment probabilities by treatment received in the
observational
sample.](efficiency_augmentation_personalized_files/figure-html/overlap-1.png)

We pass `prop.func` to
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
and use three folds to select the penalty for the benefit score model.

``` r
subgrp.model <- fit.subgroup(x = x, y = y,
                             trt = trt,
                             propensity.func = prop.func,
                             loss = "squared", model = "linear", penalty = "lasso",
                             nfolds = 3)

subgrp.model$weight.diagnostics
```

    ##   treatment   n    total      max      ess
    ## 1         0 205 487.4686 7.710112 173.3591
    ## 2         1 295 492.7826 5.194520 270.5978

### Outcome regression

With squared error loss, subtracting a common prediction from the
outcome can improve precision when the covariates explain substantial
variation in the outcome. We use cross-fitting to obtain a prediction
for each patient from a model estimated on the remaining folds.

``` r
aug.func <- create.augmentation.function(family = "gaussian",
                                         crossfit = TRUE,
                                         nfolds.crossfit = 4,
                                         cv.glmnet.args = list(type.measure = "mae", nfolds = 3))
```

We use four folds for cross-fitting and three folds within each training
sample to select the penalty for the outcome model. We pass the
resulting function to
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
via `augment.func`.

``` r
subgrp.model.aug <- fit.subgroup(x = x, y = y,
                             trt = trt,
                             propensity.func = prop.func,
                             augment.func = aug.func,
                             loss = "squared", model = "linear", penalty = "lasso",
                             nfolds = 3)
```

### Fitted scores with and without augmentation

The interaction of the first and fourth covariates in \\f(x)\\ is absent
from both linear models. Even if we estimated the common prognostic
function without error, the linear score could still be a poor
approximation to the treatment effect for some patients.

``` r
head(round(cbind(truth = 2*delta,
                 unaugmented = treatment.effects(subgrp.model)$delta,
                 augmented = treatment.effects(subgrp.model.aug)$delta), 2))
```

    ##       truth unaugmented augmented
    ## [1,]  -7.77        3.71      4.44
    ## [2,]  -8.28       -5.07     -2.70
    ## [3,] -11.91       -0.03      1.43
    ## [4,] -36.16      -14.22     -8.70
    ## [5,]   7.96        3.63      5.06
    ## [6,]  23.16       16.96     17.14

These are predictions for the training patients. To assess the value of
the fitted rules we can compare both with the same [reference rule in an
independent
sample](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#policy-compare).
For internal validation,
[`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
refits the entire rule, including the nuisance models, on the other
folds.

## Binary and count outcomes

### Choice of augmentation scale

We define the event as a positive value of the continuous outcome
simulated above. The treatment effect of interest is the difference in
event probabilities under treatments 1 and 0. With squared error loss
the augmentation term is a common prediction on the probability scale.
For the logistic lasso fit below we use an offset on the logit scale. We
include treatment-covariate interactions in the outcome model to allow
the fitted associations with the covariates to differ by treatment.

``` r
set.seed(101)
event <- as.integer(y > 0)
g <- create.augmentation.function("binomial", nfolds.crossfit = 3,
                                   cv.glmnet.args = list(nfolds = 3))
binary.fit <- fit.subgroup(x, event, trt, propensity.func = prop.func,
                           loss = "logistic_loss_lasso", augment.func = g, nfolds = 3)
head(treatment.effects(binary.fit)$delta)
```

    ## [1]  0.06974316 -0.15549086 -0.20608208 -0.34485304  0.12606896  0.26056376

Denote the offset by \\g(x)\\, the benefit score by \\f(x)\\ and the
inverse logit function by \\h\\. Under the weighting method, the
estimated difference in probabilities is \\
h\\g(x)+f(x)\\-h\\g(x)-f(x)\\. \\ For example, a benefit score of 1
gives an estimated risk difference of 0.462 when the offset is 0 and
0.101 when the offset is 3. The recommended treatment is the same in
both cases.

Let \\l_0(x)\\ and \\l_1(x)\\ denote the fitted logits and \\p(x)\\ the
probability of receiving treatment 1. Under weighting we average the two
fitted logits. Under A-learning we use
\\g(x)=\\1-p(x)\\l_0(x)+p(x)l_1(x)\\, since adding
\\\\a-p(x)\\\\l_1(x)-l_0(x)\\\\ to this quantity yields \\l_a(x)\\ for
either value of \\a\\. The same calculation applies to a Poisson loss
using the log means.

When using outcome weighted learning or squared error angle-based direct
learning, we subtract the augmentation term from the outcome. For binary
or count outcomes, we therefore specify `scale = "response"` in
[`create.augmentation.function()`](https://jaredhuling.org/personalized/reference/create.augmentation.function.md).
Subtracting a prediction evaluated at the observed treatment can remove
the treatment effect of interest.

### Linear augmentation for binary outcomes

A common offset changes the treatment score corresponding to a given
risk difference. Alternatively, we can use the same two fitted response
probabilities to modify the estimating equation while retaining the
interpretation of the score obtained without an offset.

Let \\u_a(x)\\ denote the fitted probability of the event under
treatment \\a\\. For a patient with treatment score \\v\\ we replace the
logistic loss by

\\\log\\1+\exp(v)\\-\\Y-c(x)\\v.\\

Under weighting, \\v=(2A-1)f(x)\\. Since the weighted conditional mean
of \\2A-1\\ is zero with correct treatment probabilities, adding
\\c(x)v\\ to the loss before weighting leaves the expected loss
unchanged. In particular, the estimated risk difference is
\\h\\f(x)\\-h\\-f(x)\\\\, where \\h\\ is the inverse logit. No value of
\\c(x)\\ is needed at prediction.

For the default pilot correction we choose a preliminary score \\t\\
such that \\h(t)-h(-t)=u_1-u_0\\. At this score the fitted residual
means \\u_1-h(t)\\ and \\u_0-h(-t)\\ coincide. Their common value is
\\c=(u_0+u_1-1)/2\\. For example, if the two fitted probabilities are
0.10 and 0.30, the correction is \\-0.30\\. We add 0.30 to the response
in either treatment group. The difference in the conditional means is
unchanged. The resulting response can exceed one, so we use a positive
ridge penalty on all coefficients, including the treatment main effect.

With `augment.func = TRUE` and `logistic_loss_lasso` we estimate the
probabilities using a penalized logistic regression. The lasso penalty
on the slopes of the benefit score allows for variable selection. We use
cross-validation to select this penalty, re-estimating the outcome
regression in each training sample.

``` r
set.seed(317)
adjusted <- fit.subgroup(x, event, trt, propensity.func = prop.func,
                         loss = "logistic_loss_lasso", augment.func = TRUE,
                         nfolds = 3, nlambda = 12)
u <- predict(adjusted$nuisance$outcome)
head(cbind(u, correction = adjusted$linear.correction,
           risk.difference = treatment.effects(adjusted)$delta))
```

    ##                0         1  correction risk.difference
    ## [1,] 0.811667196 0.9442116  0.37793942       0.2435008
    ## [2,] 0.756566202 0.3868219  0.07169404      -0.1128024
    ## [3,] 0.496814720 0.3704739 -0.06635568      -0.1575917
    ## [4,] 0.848929504 0.5059683  0.17744892      -0.2578670
    ## [5,] 0.705699601 0.8792732  0.29248641       0.2130532
    ## [6,] 0.008857705 0.2796858 -0.35572826       0.4174449

With `correction = "zero"` we use the approximation for small
interactions of [Chen et al. (2017, Web Appendix
B)](https://doi.org/10.1111/biom.12676), \\c=(1-p)u_1+pu_0-1/2\\. With
equal randomization this agrees with the pilot correction under
weighting. In an observational study the two corrections will generally
differ. For A-learning and for more than two treatments, see
[`?linear_augmentation`](https://jaredhuling.org/personalized/reference/linear_augmentation.md).

### Linear augmentation for count outcomes

For a count outcome, the treatment effect of interest in this example is
the difference in the expected number of hospitalizations over one year
under the two treatments. Denote the estimated mean count under
treatment \\a\\ by \\u_a\\ and the probability of receiving treatment 1
by \\p\\.

For a Poisson loss, adding an offset \\g\\ to the linear predictor \\v\\
changes the curvature of the loss. In particular, the second derivative
changes from \\\exp(v)\\ to \\\exp(g+v)\\. Consequently, when the
benefit score is restricted to be linear in the covariates, the choice
of offset can affect which treatment we would recommend.

An alternative is to add \\cv\\ to the loss before weighting, where
\\c\\ is a function of the covariates. For the weighting method
\\v=(2A-1)f(x)\\, and for A-learning \\v=(A-p)f(x)\\. With the correct
treatment probabilities the additional term has conditional expectation
zero after accounting for the weights. Thus, the population minimizer is
unchanged even if we restrict the form of \\f\\.

In Web Appendix B of [Chen et
al. (2017)](https://doi.org/10.1111/biom.12676), the authors derive a
choice of \\c\\ to reduce the variability of the estimating equation
when the assignment probabilities are known. Evaluating their expression
at \\f=0\\ gives \\c=(1-p)u_1+pu_0-1\\ for the Poisson loss. This
approximation corresponds to `correction = "zero"`. By default we first
find the score for which the difference in the two fitted means is
\\u_1-u_0\\. We then evaluate the correction at this pilot score and
hold it fixed. For example, under weighting we obtain \\
c=\frac{u_1+u_0}{2}-\sqrt{1+\frac{(u_1-u_0)^2}{4}}. \\

``` r
set.seed(391)
rate <- exp(0.3 + 0.1 * x[, 1] + trt * (0.1 - 0.15 * x[, 2]))
count <- rpois(nrow(x), rate)
arm.means <- create.augmentation.function("poisson", scale = "arm.means",
                                          nfolds.crossfit = 3,
                                          cv.glmnet.args = list(nfolds = 3))
count.fit <- fit.subgroup(x, count, trt, propensity.func = prop.func,
                          loss = "poisson_loss_lasso", augment.func = arm.means,
                          nfolds = 3, nlambda = 12, larger.outcome.better = FALSE)
head(count.fit$linear.correction)
```

    ## [1]  0.15912623  0.50902953  0.40405949  1.09864344  0.40705484 -0.06724929

``` r
head(treatment.effects(count.fit, newx = x[1:6, ])$delta)
```

    ## [1]  0.007793748  0.076814394  0.701966429  0.064830157 -0.576188944
    ## [6] -0.551364989

Since fewer hospitalizations are preferable, a positive estimated
difference favors treatment 0. For weighting we estimate the difference
by \\\exp\\f(x)\\-\exp\\-f(x)\\\\. When applying the rule to new
patients we only need their covariates. With A-learning,
[`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
uses the fitted propensity score model to estimate the probability of
receiving the second treatment.

The adjusted response \\Y-c\\ can be negative. To ensure that a finite
solution exists we add \\\rho\\\beta\\^2/2\\ to the sum of the corrected
losses in addition to the lasso penalty on the slopes. Here \\\beta\\
includes the treatment main effect and `ridge` specifies \\\rho\\
(default 1). The variance calculation with known probabilities does not
imply that the resulting penalized estimator will give more precise
estimates of treatment effects in a particular analysis.

## Estimation of the propensity score and treatment-specific means

In the [binary outcome example](#choosing-an-augmentation-scale) the
estimand is the conditional risk difference
\\\Delta(x)=\mu_1(x)-\mu_0(x)\\, where \\\mu_a(x)\\ denotes the
probability of the event under treatment \\a\\ among patients with
covariates \\x\\. We use the estimated propensity score to weight the
observations and the estimated event probabilities to form the offset.
We refer to the propensity score model and the outcome regression as
*nuisance models* since both enter the estimation of the benefit score.

### Estimation of the risk difference for new patients

We estimate \\\Delta(x)\\ for three additional patients. The first
estimate, `benefit.model`, is obtained from the fitted benefit score and
the common offset. The second, `outcome.model`, is the difference in the
two fitted probabilities from the outcome regression.

``` r
set.seed(190)
newx <- matrix(rnorm(3 * n.vars, sd = 3), nrow = 3)
outcome <- binary.fit$nuisance$outcome
mu <- predict(outcome, newx)
eta <- predict(outcome, newx, type = "link")
f <- predict(binary.fit, newx)
g.new <- rowMeans(eta)
rd <- treatment.effects(binary.fit, newx)$delta

round(cbind(offset = g.new, score = f, benefit.model = rd,
            outcome.model = mu[, "1"] - mu[, "0"]), 3)
```

    ##      offset  score benefit.model outcome.model
    ## [1,]  0.699  0.532         0.232         0.248
    ## [2,] -1.097 -0.068        -0.026         0.051
    ## [3,]  1.377 -0.810        -0.261        -0.356

For the second patient the estimated risk difference from the benefit
score is -0.026, which favors treatment 0. The corresponding estimate
from the outcome regression is 0.051, which favors treatment 1. The two
procedures estimate the same risk difference using different criteria.
In the outcome regression we estimate the treatment-specific log odds
jointly by penalized logistic regression. In estimating the benefit
score we hold the common offset fixed and minimize the inverse
probability weighted logistic loss.

For logistic A-learning,
[`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
also uses the fitted propensity score model to estimate the probability
of treatment 1 for each new patient. When a user-specified function
returns only the training offsets or probabilities, estimation of the
risk difference for new patients requires the corresponding values of
`offset` or `pi.x`.

### Cross-fitted and full sample predictions

The columns `omitted` and `full` below give two estimates of the
probability of the event under treatment 1 for each of the first six
training observations. For patient \\i\\ in fold \\k\\,
`predict(outcome)` gives the estimate obtained by excluding all patients
in fold \\k\\ from model fitting and tuning. The call
`predict(outcome, x)` uses the model fitted to all observations.

``` r
head(cbind(fold = outcome$foldid,
           omitted = predict(outcome)[, "1"],
           full = predict(outcome, x)[, "1"]))
```

    ##      fold   omitted      full
    ## [1,]    3 0.9408130 0.9336414
    ## [2,]    3 0.6058012 0.4418820
    ## [3,]    2 0.3457602 0.3223667
    ## [4,]    1 0.4998228 0.4825875
    ## [5,]    1 0.8206595 0.8848417
    ## [6,]    2 0.2177924 0.2562764

We use the cross-fitted predictions to form the offsets for estimation
of the benefit score. By default,
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
retains a separate model fitted to the full sample for subsequent
prediction. Specifying `keep.nuisance = FALSE` omits the additional fit.

### Additive models and boosted trees

The benefit score, outcome regression and propensity score can have
different functional forms. For example, a covariate can have a
nonlinear association with the outcome under both treatments, with
little variation in the treatment effect attributable to that covariate.
A linear benefit score may then be adequate even when a linear outcome
regression is inadequate.

For the binary outcome above, we fit a separate [generalized additive
model](https://doi.org/10.1111/j.1467-9868.2010.00749.x) to each
treatment group. Let \\u_a(x)\\ denote the fitted event probability
under treatment \\a\\. The model for treatment \\a\\ is

\\\operatorname{logit}\\u_a(x)\\=\beta\_{a0}+\sum_j s\_{aj}(x_j),\\

where \\s\_{aj}\\ is a smooth function of covariate \\j\\. Within each
training sample, covariates with fewer than `k` distinct values enter
linearly and constant covariates are omitted. The basis dimension `k`
limits the complexity of each smooth. The smoothing parameters are
estimated separately by treatment. Here we specify linear terms for the
first two covariates. With named columns we can also supply the
covariate names in `linear`.

``` r
set.seed(521)
folds <- sample(rep(1:3, length.out = nrow(x)))
gam.outcome <- create.augmentation.function("binomial", learner = "gam",
    learner.args = list(k = 4, linear = 1:2), scale = "arm.means", foldid.crossfit = folds)
gam.fit <- fit.nuisance(gam.outcome, x, trt, event)
head(predict(gam.fit))
```

    ##                 0         1
    ## [1,] 0.9362347842 0.7982667
    ## [2,] 0.9242999070 0.6030659
    ## [3,] 0.7122826468 0.4937017
    ## [4,] 0.9271088775 0.4813892
    ## [5,] 0.5452644539 0.6154130
    ## [6,] 0.0009637841 0.2821667

With [boosted trees](https://doi.org/10.1145/2939672.2939785) the
association of one covariate with the outcome can depend on the values
of other covariates. A single value of `nrounds` fixes the number of
iterations. Here we use three-fold cross-validation to select among 20,
40 and 60 iterations, with a maximum tree depth of two. Within each
treatment group we select the number of iterations that minimizes the
mean logistic loss among the omitted observations.

``` r
tree.outcome <- create.augmentation.function("binomial", learner = "xgboost",
    learner.args = list(nrounds = c(20, 40, 60), nfolds = 3, max_depth = 2),
    scale = "arm.means", foldid.crossfit = folds)
tree.fit <- fit.nuisance(tree.outcome, x, trt, event)
tree.fit$tuning$folds[[1]]
```

    ##   model nrounds      loss selected
    ## 1     0      20 0.4863761    FALSE
    ## 2     0      40 0.4405453    FALSE
    ## 3     0      60 0.4223854     TRUE
    ## 4     1      20 0.5726436    FALSE
    ## 5     1      40 0.5309589    FALSE
    ## 6     1      60 0.5108827     TRUE

``` r
tree.fit$tuning$full
```

    ##   model nrounds      loss selected
    ## 1     0      20 0.4830016    FALSE
    ## 2     0      40 0.4276376    FALSE
    ## 3     0      60 0.3998094     TRUE
    ## 4     1      20 0.5714256    FALSE
    ## 5     1      40 0.5271742    FALSE
    ## 6     1      60 0.5098816     TRUE

The first table gives the validation losses with the first cross-fitting
fold excluded. Both the choice of the number of iterations and the
estimation of the trees for patients in this fold use only patients in
the other two folds. The second table gives the results of tuning in the
full sample. The corresponding fits supply predictions for new patients.

``` r
round(cbind(gam = predict(gam.fit, newx)[, "1"],
            trees = predict(tree.fit, newx)[, "1"]), 3)
```

    ##        gam trees
    ## [1,] 0.794 0.745
    ## [2,] 0.249 0.394
    ## [3,] 0.578 0.204

Each column above gives estimates of the event probability under
treatment 1 for the same three new patients. For estimation of a
logistic benefit score, `augment.func = tree.outcome` in
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
specifies a linear correction based on the two fitted probabilities.
Specifying `scale = "link"` in the helper instead gives a common offset
based on the fitted logits. Separate regressions by treatment can be
imprecise when few patients receive a treatment or few events occur in a
training fold.

### User-specified outcome regression

In the following logistic regression we include an interaction of
treatment with the first covariate and a quadratic term for the second
covariate. The function `fit.logits()` fits the model to the supplied
observations and returns a function of `newx`. Each column of the
resulting matrix gives the fitted log odds under the treatment indicated
by the column name.

``` r
fit.logits <- function(x, y, trt) {
    dat <- data.frame(y, trt, x1 = x[, 1], x2 = x[, 2])
    fit <- glm(y ~ trt * x1 + x2 + I(x2^2), family = binomial(), data = dat)
    function(newx) {
        d <- data.frame(x1 = newx[, 1], x2 = newx[, 2])
        cbind("0" = predict(fit, transform(d, trt = 0), type = "link"),
              "1" = predict(fit, transform(d, trt = 1), type = "link"))
    }
}

set.seed(113)
fold <- sample(rep(1:5, length.out = nrow(x)))
custom <- create.augmentation.function("binomial", learner = fit.logits,
                                       foldid.crossfit = fold)
reg <- fit.nuisance(custom, x, trt, event)
predict(reg, newx)
```

    ##              0         1
    ## [1,] 0.6474913 0.5110890
    ## [2,] 0.1355440 0.4367637
    ## [3,] 0.8710482 0.6036496

The function
[`fit.nuisance()`](https://jaredhuling.org/personalized/reference/fit.nuisance.md)
fits the outcome regression separately. By default, `predict(reg, newx)`
returns probabilities. The argument `type = "link"` gives the fitted log
odds. Specifying `augment.func = custom` in
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
incorporates this regression into estimation of the benefit score. Any
variable selection or tuning in `fit.logits()` should use only the
observations supplied to the function.

### Known and estimated treatment probabilities

For two treatments, `create.propensity.function(learner = "gam")`
specifies an additive logistic regression. With three or more treatments
we use [multinomial logistic
regression](https://doi.org/10.1080/01621459.2016.1180986) with an
additive predictor for each treatment relative to the first. Specifying
`learner = "xgboost"` fits a binary or multinomial model using boosted
trees. The fitted probabilities for all treatments sum to one for each
patient.

A user-specified propensity score model has the same form as the outcome
model above, except that the fitting function takes `x` and `trt` as
arguments. For two treatments, the prediction function may return a
vector of probabilities of assignment to the second treatment level. For
three or more treatments, it returns a matrix with a column named for
each treatment.

In a randomized trial with equal allocation to two treatments the
propensity score is known. The corresponding specification is
`create.propensity.function(probabilities = 0.5)`. For a trial with
allocation probabilities of 0.25, 0.25 and 0.50 for treatments A, B and
C, respectively, the specification is
`create.propensity.function(probabilities = c(A = 0.25, B = 0.25, C = 0.5))`.

## Cross-fitting the treatment rule

Cross-fitting the outcome regression excludes patient \\i\\ from
estimation of the offset for that patient. The outcome for patient \\i\\
still contributes to estimation of the benefit score. In
[`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
we exclude the entire fold containing patient \\i\\ from estimation of
both nuisance functions, selection of the tuning parameters and
estimation of the treatment rule.

``` r
set.seed(919)
cv <- crossfit.subgroup(binary.fit, foldid = fold)
head(data.frame(fold = cv$foldid, risk.difference = cv$delta,
                treatment = cv$recommended.trts))
```

    ##   fold risk.difference treatment
    ## 1    5      0.01253345         1
    ## 2    2     -0.07202458         0
    ## 3    3     -0.20803949         0
    ## 4    3     -0.48290048         0
    ## 5    3      0.17894494         1
    ## 6    4      0.30795215         1

Each of the five rules in this example is estimated using 400 of the 500
patients. Within each training sample, the partitions used to estimate
the nuisance functions and select the penalties can differ.

| Argument | Use of the omitted observations |
|:---|:---|
| `foldid` in [`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md) | Prediction of the benefit score and recommended treatment |
| `foldid.crossfit` in either nuisance model function | Prediction of assignment probabilities or outcomes for estimation of the benefit score |
| `cv.glmnet.args$foldid` | Selection of the penalty in a nuisance regression |
| `learner.args$foldid` for XGBoost | Selection of the number of boosting iterations in a nuisance model |
| `foldid` in [`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md) for the lasso | Evaluation of the tuning criterion for the benefit score |

With matched data we assign all members of a matched set to the same
fold. The model specification is held fixed across training samples.
Since the estimated rules can differ across folds and the training
samples overlap, the confidence interval in
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
for a fixed rule evaluated on independent data does not apply to the
pooled predictions.

### Balancing weights and outcome augmentation

With `fit.subgroup(x, y, trt, weights = balance, augment.func = aug)`,
the function `balance(x, trt)` computes the weights jointly for all
patients in the training sample. Only the outcome regression is
cross-fitted for augmentation. We use the same balancing weights across
its folds. When we cross-fit the rule itself, we recompute the weights
in each outer training sample.

For evaluation of a fixed rule in an independent sample,
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
uses balancing weights computed from the covariates and treatment
assignments in the evaluation sample. Here too, the weights remain fixed
across folds used for outcome regression. See [estimation with balancing
weights](https://jaredhuling.org/personalized/articles/balancing_weights.html#score)
and [evaluation with balancing
weights](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#value-balance)
for examples of the two calculations.
