# Estimation and evaluation of a treatment rule

A marker may be strongly associated with the outcome under both
treatments and have little bearing on which treatment is preferable. For
treatment selection we are interested in how the *difference* in mean
outcomes varies with the marker. In `personalized` we estimate a benefit
score whose sign, for two treatments and a cutoff of zero, determines
the recommended treatment. We use the framework of [Chen et
al. (2017)](https://doi.org/10.1111/biom.12676).

We consider a randomized trial in which the outcome is a measure of
improvement and larger values are preferable. We first estimate the
benefit score, then use an independent sample to estimate the treatment
effects within the resulting subgroups and the mean improvement from
using the rule. See [Huling and Yu
(2021)](https://doi.org/10.18637/jss.v098.i05) for the subgroup
identification framework and [the index of
methods](https://jaredhuling.org/personalized/articles/methods.html#index)
for the available estimators.

## Treatment effects in a randomized trial

Let \\Z\\ denote a baseline marker and \\B\\ a measure of disease
severity. We simulate a trial with equal allocation to treatments 0
and 1. For a patient with covariates \\x=(z,b)\\ the conditional mean
outcomes are

\\\mu_0(x)=5+3b-z,\qquad \mu_1(x)=5+3b+z.\\

Severity is strongly prognostic. Its contribution cancels in the
conditional average treatment effect \\\Delta(x)=\mu_1(x)-\mu_0(x)=2z\\.
Thus treatment 1 is preferable when \\z\>0\\ and treatment 0 when
\\z\<0\\. Since \\Z\\ has mean zero, the two treatments have the same
mean outcome in the trial population.

``` r
library(personalized)
```

    ## Loading required package: glmnet

    ## Loading required package: Matrix

    ## Warning: package 'Matrix' was built under R version 4.5.2

    ## Loaded glmnet 4.1-10

    ## Loading required package: mgcv

    ## Loading required package: nlme

    ## This is mgcv 1.9-3. For overview type 'help("mgcv-package")'.

    ## Loading required package: ggplot2

    ## Warning: package 'ggplot2' was built under R version 4.5.2

``` r
trial <- function(n) {
    x <- cbind(marker = rnorm(n), severity = rnorm(n))
    a <- rbinom(n, 1, 0.5)
    y <- 5 + 3*x[, "severity"] + (2*a - 1)*x[, "marker"] + rnorm(n)
    list(x = x, y = y, a = a)
}

set.seed(251)
train <- trial(800)
test <- trial(2000)
```

## Estimation of a benefit score

### Loss, model and penalty

We use squared error loss for this continuous outcome. The rows of
[`score.options()`](https://jaredhuling.org/personalized/reference/score.options.md)
give the available models and penalties for the treatment vector and
loss. The column `id` gives the corresponding full name of the loss in
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md).

``` r
options.sq <- score.options(trt = train$a, loss = "squared")
options.sq[c("model", "penalty", "screen", "id", "alpha")]
```

    ##     model     penalty screen                id alpha
    ## 1  linear       lasso            sq_loss_lasso   1.0
    ## 2  linear       ridge            sq_loss_lasso   0.0
    ## 3  linear elastic_net            sq_loss_lasso   0.5
    ## 4     gam              lasso sq_loss_lasso_gam    NA
    ## 5     gam               none       sq_loss_gam    NA
    ## 6 xgboost                      sq_loss_xgboost    NA

For a linear score the coefficients of the covariates represent
treatment by covariate interactions. We use a lasso penalty to select
these interactions. The specifications
`loss = "squared", model = "linear", penalty = "lasso"` and
`loss = "sq_loss_lasso"` are equivalent. The ridge fit has the same full
name with `alpha = 0`.

### Treatment assignment and outcome augmentation

The randomization probability is known by design. For weighting, we use
its reciprocal for each patient’s observed treatment. We also estimate
the component of the outcome common to the two treatments, \\5+3b\\ in
this example. Subtracting an estimate of this component can reduce the
variability in the outcome used to estimate the benefit score.

``` r
assignment <- create.propensity.function(probabilities = 0.5)
outcome <- create.augmentation.function("gaussian", nfolds.crossfit = 4,
                                         cv.glmnet.args = list(nfolds = 3))
fit <- fit.subgroup(train$x, train$y, train$a,
                    propensity.func = assignment, augment.func = outcome,
                    method = "weighting", loss = "squared",
                    model = "linear", penalty = "lasso", nfolds = 5)
```

For each of four folds we fit the outcome regression using the other
three folds. Within each of these training samples we use three-fold
cross-validation to choose the penalty for the outcome regression. The
five folds specified in
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
pertain to the penalty for the benefit score. All of these calculations
use `train`.

In an observational study the assignment probability may depend on the
covariates. A causal interpretation then requires consistency, no
unmeasured confounding given the covariates and adequate overlap in
treatment assignment. With a [propensity score
model](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.html#propensity-score-estimation)
we can examine overlap with
[`check.overlap()`](https://jaredhuling.org/personalized/reference/check.overlap.md).
With [balancing
weights](https://jaredhuling.org/personalized/articles/balancing_weights.md)
we can specify the functions of the covariates to balance. Omitting both
`propensity.func` and `weights` uses the observed treatment proportions
and makes no adjustment for covariate differences in treatment
assignment.

## Prediction for new patients

With squared error loss and weighting, the population benefit score is
\\f(x)=\Delta(x)/2\\. Consequently, a score of 1 corresponds to an
estimated difference of 2 units of improvement. We consider three
patients with the same severity and different marker values. The columns
of `newx` are in the order used to fit the model.

``` r
newx <- cbind(marker = c(-1, 0, 1), severity = 0)
pred <- data.frame(newx,
                   score = predict(fit, newx),
                   difference = treatment.effects(fit, newx = newx)$delta,
                   recommended = predict(fit, newx, type = "trt.group"))
round(pred, 2)
```

    ##   marker severity score difference recommended
    ## 1     -1        0 -0.92      -1.84           0
    ## 2      0        0  0.02       0.05           1
    ## 3      1        0  0.97       1.94           1

The true differences are \\-2\\, 0 and 2. At \\z=0\\ even a small
estimation error can change the recommendation, with no difference in
the expected outcome. If treatment 1 is warranted only for an
improvement exceeding one unit, the corresponding cutoff on this score
is \\1/2\\.

``` r
predict(fit, newx, type = "trt.group", cutpoint = 0.5)
```

    ## [1] 0 0 1
    ## attr(,"comparison.trts")
    ## [1] 1
    ## attr(,"reference.trt")
    ## [1] 0
    ## attr(,"trts")
    ## [1] 0 1

With A-learning (`method = "a_learning"`) and squared error loss, the
population score is \\\Delta(x)\\ and the corresponding cutoff is 1. For
logistic and Poisson losses a fixed cutoff on the score need not
correspond to a common difference on the outcome scale. See [score
transformations](https://jaredhuling.org/personalized/articles/methods.html#transformations).
In the remainder of the example we retain the original cutoff of zero.

## Evaluation in an independent sample

### Treatment effects within recommendation groups

We apply the fitted rule to the second sample. We use the assignment
probability in this sample to estimate the mean outcome under each
treatment within each subgroup.

``` r
score <- predict(fit, test$x)
rule <- predict(fit, test$x, type = "trt.group")
table(received = test$a, recommended = rule)
```

    ##         recommended
    ## received   0   1
    ##        0 492 523
    ##        1 481 504

``` r
eff <- subgroup.effects(score, test$y, test$a, pi.x = 0.5,
                        cutpoint = fit$threshold)
round(eff$avg.outcomes, 2)
```

    ##            Recommended 0 Recommended 1
    ## Received 0          6.00          4.13
    ## Received 1          4.25          5.65

``` r
round(eff$subgroup.effects, 2)
```

    ## Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
    ##                                       1.76 
    ## Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
    ##                                       1.52

Rows of `avg.outcomes` correspond to treatment received and columns to
treatment recommended. For patients recommended treatment 0, we subtract
the mean under 1 from the mean under 0. For patients recommended
treatment 1, the order reverses. Thus positive values of both subgroup
effects favor the respective recommendations. For a comparison of
treatment 1 minus 0 in both subgroups, see [differences in treatment
effects across
subgroups](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#subgroup-compare).

### Mean improvement under the rule

The value of a rule \\d\\ is the mean outcome
\\V(d)=E\\\mu\_{d(X)}(X)\\\\ if all patients receive the recommended
treatment. Relative to treatment 0 for all patients, the gain from the
optimal rule is \\E\\2Z\\I(Z\>0)\\=\sqrt{2/\pi}\\, or about 0.80. The
gain arises entirely among patients with positive marker values.

``` r
gain <- policy.value(test$y, test$a, rule = fit, newx = test$x,
                     pi.x = 0.5, comparator = 0)
round(gain$values, 2)
```

    ##       rule comparator 
    ##       5.83       5.01

``` r
round(c(gain = gain$estimate, gain$conf.int), 2)
```

    ##  gain lower upper 
    ##  0.82  0.74  0.91

The estimated gain is 0.82 units of improvement. The interval pertains
to the rule estimated in `train`. The quantity 0.80 pertains to the
optimal rule, which is known here because we specified the conditional
means. By default
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
uses the treatment-specific outcome predictions retained in `fit` for
augmentation. Setting `outcome.mean = NULL` yields the unaugmented
estimate. For several candidate rules specified before evaluation,
[`policy.compare()`](https://jaredhuling.org/personalized/reference/policy.compare.md)
estimates each gain relative to a [common
reference](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#policy-compare).

## Internal validation

When a separate evaluation sample is unavailable, we can refit the rule
on repeated training samples and estimate the subgroup effects on the
corresponding test samples. For illustration we use ten splits of
`train`.

``` r
set.seed(252)
validation <- validate.subgroup(fit, method = "training_test_replication",
                                train.fraction = 0.75, B = 10)
plotCompare(fit, validation, type = "interaction")
```

![Mean outcomes by treatment received and recommended in the training
sample and over repeated test
samples.](usage_of_the_personalized_package_files/figure-html/validation-1.png)

Each test sample comparison pertains to a rule estimated on three
quarters of the original observations. Variation across splits reflects
both the changing rules and the changing test samples. The [evaluation
guide](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#internal-validation)
also describes bootstrap bias correction and evaluation of rules fitted
on complementary folds.

We can examine the distribution of the training outcomes within the
fitted subgroups with `plot(fit)` or `plot(fit, type = "density")` and
compare baseline covariates with `summarize.subgroups(fit)`. Differences
in covariates used to define the subgroups are descriptive.

## Other outcomes and models

| Outcome or comparison | Specification | Interpretation and example |
|:---|:---|:---|
| Continuous outcome | `loss = "squared"` | [Linear and additive scores](#additive) or [boosted trees](https://jaredhuling.org/personalized/articles/fitting_itrs_with_xgboost.md) for mean differences |
| Binary outcome | `loss = "logistic"` | [Risk differences and the role of the offset](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.html#choosing-an-augmentation-scale) |
| Count outcome | `loss = "poisson"` | [Differences in expected counts](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.html#linear-augmentation-for-count-outcomes) |
| Right-censored survival time | `loss = "cox_loss_lasso"` | [Hazard contrasts and restricted mean survival](#survival) |
| Choice among three or more treatments | `score.options(n.trts = 3)` | [Contrasts with a reference, group penalties and additive scores](https://jaredhuling.org/personalized/articles/multicategory_treatments_with_personalized.md) |
| Treatment selection by classification | Outcome weighted learning | [Decision functions and shifted rewards](https://jaredhuling.org/personalized/articles/methods.html#owl) |

For a response such as an adverse event, `larger.outcome.better = FALSE`
favors smaller outcomes. The [methods
index](https://jaredhuling.org/personalized/articles/methods.html#index)
lists the available choices for each outcome, method of adjustment and
number of treatments.

### Additive contributions to the score

For a possibly nonlinear relation between the score and a continuous
marker, we can fit a smooth function of that marker. With
`select = TRUE` the penalty allows the contribution of an entire
covariate to be estimated as zero. With two treatments,
`screen = "lasso"` restricts the additive model to terms selected in a
preliminary linear fit.

``` r
gam.fit <- fit.subgroup(train$x, train$y, train$a,
                        propensity.func = assignment, augment.func = outcome,
                        loss = "squared", model = "gam", select = TRUE)
parts <- predict(gam.fit, newx, type = "terms")
round(cbind(parts, score = rowSums(parts)), 3)
```

    ##      (Intercept) marker severity  score
    ## [1,]       0.021 -0.956        0 -0.936
    ## [2,]       0.021  0.005        0  0.026
    ## [3,]       0.021  0.967        0  0.988

The first column gives the mean fitted score in the training sample. The
remaining contributions are centered in that sample. Their sum together
with the first column gives the predicted score.

### Right-censored survival outcomes

Suppose instead that the outcome is the time to an adverse event. We
simulate independent censoring and a lower event hazard under treatment
1 for patients with positive marker values. We specify a common horizon
of two time units for the comparison of restricted mean survival times
within subgroups.

``` r
set.seed(253)
rate <- exp(-(2*train$a - 1)*train$x[, "marker"]/2)
event <- rexp(nrow(train$x), rate)
censor <- rexp(length(event), 0.25)
y.time <- survival::Surv(pmin(event, censor), event <= censor)
cox.fit <- fit.subgroup(train$x, y.time, train$a, propensity.func = assignment,
                        loss = "cox_loss_lasso", tau = 2, nfolds = 5)
round(cox.fit$subgroup.trt.effects$avg.outcomes, 2)
```

    ##            Recommended 0 Recommended 1
    ## Received 0          1.12          0.61
    ## Received 1          0.63          1.09

A higher [Cox
score](https://jaredhuling.org/personalized/articles/methods.html#cox)
favors a lower hazard. The entries above are estimates of the [area
under the survival
curve](https://jaredhuling.org/personalized/articles/methods.html#rmst)
through time 2 in the training sample. Estimating subgroup membership
from these same survival outcomes can overstate the benefit of following
the rule.
