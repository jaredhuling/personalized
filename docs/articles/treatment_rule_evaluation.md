# Evaluation of treatment rules and comparisons of subgroup effects

Suppose that a treatment rule recommends treatment 1 to two thirds of
the patients in a trial. Among patients recommended treatment 1, the
mean benefit of treatment 1 over treatment 0 is 2. For the remaining
patients the rule recommends treatment 0. Relative to assigning
treatment 0 to all patients, the mean improvement from using the rule is
therefore \\2(2/3)=4/3\\. The two rules agree for the remaining third of
the patients, irrespective of how much they benefit from treatment 0.

We consider four comparisons in the same trial. The population over
which we average and the order of subtraction differ across comparisons.

| Estimand | Function | Comparison in the trial |
|:---|:---|:---|
| [Advantage of the recommended treatment](#subgroups) | [`subgroup.effects()`](https://jaredhuling.org/personalized/reference/subgroup.effects.md) | Recommended treatment versus the alternative within each recommendation group |
| [Value of a rule](#value) | [`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md) | Mean outcome under the rule, optionally relative to another rule |
| [Difference in treatment effects](#subgroup-compare) | [`subgroup.compare()`](https://jaredhuling.org/personalized/reference/subgroup.compare.md) | Treatment 1 minus 0 in each of two overlapping subgroups, followed by a difference of these effects |
| [Differences in values](#policy-compare) | [`policy.compare()`](https://jaredhuling.org/personalized/reference/policy.compare.md) | Several rules relative to assigning treatment 0 to all patients |

## Training and evaluation samples

Let \\X\\ be a baseline measurement, \\A\\ the treatment received and
\\Y\\ a continuous outcome for which larger values are preferable. Write
\\\mu_a(x)=E\\Y(a)\mid X=x\\\\ for the conditional mean under treatment
\\a\\. We use the [trial
population](https://jaredhuling.org/personalized/articles/methods.html#example)
in which \\X\\ takes the values \\-1\\, 0 and 1 with equal probability.
The conditional means are \\\mu_0(x)=5-x\\ and \\\mu_1(x)=6+x\\. The
mean difference \\\Delta(x)=1+2x\\ is positive at 0 and 1. Each patient
receives treatment 1 with probability \\1/2\\, independently of the
covariate and potential outcomes.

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
    x <- sample(-1:1, n, replace = TRUE)
    a <- rbinom(n, 1, 0.5)
    y <- 5 - x + a * (1 + 2*x) + rnorm(n)
    list(x = cbind(x = x), a = a, y = y)
}

set.seed(73)
train <- trial(1800)
fit <- with(train, fit.subgroup(x, y, a,
                                propensity.func = function(x, trt) 0.5,
                                method = "weighting", loss = "squared",
                                model = "linear", penalty = "lasso"))

set.seed(74)
test <- trial(3000)
score <- predict(fit, test$x)
rule <- predict(fit, test$x, type = "trt.group")
table(x = test$x[, 1], recommended = rule)
```

    ##     recommended
    ## x       0    1
    ##   -1  996    0
    ##   0     0 1009
    ##   1     0  995

We use the training sample to select and estimate the rule, including
its cutoff. All comparisons below pertain to this fixed rule or to
subgroups and alternative rules specified before examining the
evaluation sample. When only one sample is available, we can use
[internal validation](#internal-validation) to assess the procedure for
estimating a rule.

## Effects within recommendation groups

The rows of `avg.outcomes` correspond to treatment received and the
columns to treatment recommended. Within each column we subtract the
mean for the alternative treatment from the mean for the recommended
treatment. Thus the order of subtraction reverses across the two
columns.

``` r
eff <- subgroup.effects(score, test$y, test$a, pi.x = 0.5,
                        cutpoint = fit$threshold)
round(eff$avg.outcomes, 2)
```

    ##            Recommended 0 Recommended 1
    ## Received 0           5.9          4.45
    ## Received 1           5.0          6.48

``` r
round(unname(eff$subgroup.effects), 2)
```

    ## [1] 0.90 2.04

``` r
round(eff$overall.subgroup.effect, 2)
```

    ## [1] 1.66

The two estimates correspond to the advantages of 1 and 2 in the
[population example](#example). The overall contrast compares patients
who received their recommended treatment with patients who received the
other treatment. Its population counterpart is \\(1+1+3)/3=5/3\\. This
comparison differs from the gain of \\4/3\\ over assigning everyone to
treatment 0 because the two rules agree at \\x=-1\\ in the latter
comparison.

With three or more treatments the comparator in each column is the
pooled group of patients who received any of the alternatives. For a
specific pair of treatments we can use
[`subgroup.compare()`](https://jaredhuling.org/personalized/reference/subgroup.compare.md).
See [subgroup
means](https://jaredhuling.org/personalized/articles/methods.html#subgroups)
for the weighting of the alternatives and [restricted mean
survival](https://jaredhuling.org/personalized/articles/methods.html#rmst)
for censored outcomes. The value estimators below require fully observed
outcomes.

## Value of a treatment rule

For a rule \\d\\ the value \\V(d)=E\\\mu\_{d(X)}(X)\\\\ is the mean
outcome if each patient received the recommended treatment. Let
\\p_a(x)=P(A=a\mid X=x)\\ denote the assignment probability. In an
independent randomized sample,
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
estimates the population mean \\V(d)\\ for a fixed rule or the
difference \\V(d)-V(d_0)\\ for a prespecified comparison rule \\d_0\\.
We average the contributions

\\Z_i(d)=u\_{d(X_i)}(X_i)+
\frac{I\\A_i=d(X_i)\\}{p\_{A_i}(X_i)}\\Y_i-u\_{A_i}(X_i)\\.\\

Here \\u_a(x)\\ is a prediction of the mean outcome under treatment
\\a\\ obtained independently of the evaluation outcomes. With no
predictions we set \\u_a=0\\. With known randomization probabilities the
conditional expectation of the second term is
\\\mu\_{d(x)}(x)-u\_{d(x)}(x)\\. Thus both choices yield the same
expectation and accurate predictions can reduce variance. This use of an
outcome regression in evaluation is separate from [augmentation when
fitting a
score](https://jaredhuling.org/personalized/articles/methods.html#augmentation).
See [Dudík, Langford and Li (2011, equation
1)](https://arxiv.org/abs/1103.4601).

We first estimate the mean outcome under the fitted rule, then compare
the rule with assigning everyone to treatment 0.

``` r
value <- policy.value(test$y, test$a, rule, pi.x = 0.5)
gain <- policy.value(test$y, test$a, rule, pi.x = 0.5, comparator = 0)
round(c(value = value$estimate, gain = gain$estimate), 2)
```

    ## value  gain 
    ##  6.34  1.54

``` r
round(gain$conf.int, 2)
```

    ## lower upper 
    ##  1.21  1.87

The corresponding population quantities are \\19/3\\ and \\4/3\\. For a
comparison we use the sample standard deviation of the paired
differences \\Z_i(d)-Z_i(d_0)\\ divided by \\\sqrt n\\ as the standard
error, where \\n\\ is the evaluation sample size. The normal interval is
conditional on the fitted rules. It requires independent, identically
distributed evaluation observations and finite nonzero variance. Few
agreements with a rule can make the approximation poor. For estimated
assignment probabilities see [inference for a fixed
rule](#policy-inference).

### Augmented comparisons within a subgroup

For a prespecified subgroup with membership indicator \\S=S(X)\\, the
estimand for a comparison of two fixed rules is

\\E\\\mu\_{d(X)}(X)-\mu\_{d_0(X)}(X)\mid S=1\\.\\

We estimate this quantity by averaging \\Z_i(d)-Z_i(d_0)\\ over the
\\n_S=\sum_i S_i\\ subgroup members. For an independent randomized
sample the standard error is the sample standard deviation of the paired
differences in the subgroup divided by \\\sqrt{n_S}\\.

In the [trial example](#example) we restrict the comparison to patients
with \\X\geq 0\\. The estimated rule recommends treatment 1 at both
\\X=0\\ and \\X=1\\. Relative to assigning treatment 0 to every patient,
the mean improvement in this subgroup is \\(1+3)/2=2\\. The
corresponding mean improvement in the full population is \\4/3\\.

``` r
set.seed(318)
outcome.model <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                                cv.glmnet.args = list(nfolds = 3))
reg <- fit.nuisance(outcome.model, train$x, train$a, train$y)
subgroup.gain <- policy.value(test$y, test$a, rule = fit, newx = test$x,
                              pi.x = 0.5, outcome.mean = reg, comparator = 0,
                              subgroup = test$x[, 1] >= 0)
round(c(subgroup.gain$values, difference = subgroup.gain$estimate), 2)
```

    ##       rule comparator difference 
    ##       6.50       4.47       2.03

``` r
round(subgroup.gain$conf.int, 2)
```

    ## lower upper 
    ##  1.94  2.13

``` r
subgroup.gain$n
```

    ## [1] 2004

Both the rule and the outcome regression were estimated in the training
sample. The assignment probabilities pertain to the evaluation sample.
When
[`fit.subgroup()`](https://jaredhuling.org/personalized/reference/fit.subgroup.md)
retains an outcome regression, omitting `outcome.mean` in
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
uses its treatment-specific predictions on the outcome scale. Specifying
`outcome.mean = NULL` gives the unaugmented estimate. The two rules in a
comparison use the same outcome regression.

## Differences in treatment effects across subgroups

In the [trial example](#example), the conditional mean difference
between treatments 1 and 0 is \\\Delta(x)=1+2x\\. Consider the subgroups
of patients with \\X\leq 0\\ and \\X\geq 0\\. The means of \\\Delta(X)\\
in these subgroups are 0 and 2, respectively. The difference in
treatment effects is therefore 2. Patients with \\X=0\\ belong to both
subgroups.

Let \\S\_{ig}\\ indicate membership of patient \\i\\ in subgroup \\g\\,
and let \\n_g=\sum_i S\_{ig}\\. The estimand for subgroup \\g\\ is
\\\Delta_g=E\\Y(1)-Y(0)\mid S_g=1\\\\. In
[`subgroup.compare()`](https://jaredhuling.org/personalized/reference/subgroup.compare.md)
we use the same treatment contrast in each subgroup. For comparison with
a reference subgroup \\r\\, the estimand is \\\Delta_g-\Delta_r\\. With
more than two treatments we specify the two levels of interest using
`treatment` and `comparator`.

``` r
groups <- list(lower = test$x[, 1] <= 0, upper = test$x[, 1] >= 0,
               overall = rep(TRUE, nrow(test$x)))
result <- subgroup.compare(test$y, test$a, groups, treatment = 1, comparator = 0,
                           reference = "lower", pi.x = 0.5,
                           outcome.mean = reg, newx = test$x)
result$effects
```

    ##   subgroup    n target.mass  estimate  std.error       lower     upper
    ## 1    lower 2005   0.6683333 0.1016064 0.04955104 0.004488171 0.1987247
    ## 2    upper 2004   0.6680000 2.0342638 0.04824482 1.939705684 2.1288219
    ## 3  overall 3000   1.0000000 1.0603663 0.04622133 0.969774148 1.1509584
    ##   interval.unavailable
    ## 1                 <NA>
    ## 2                 <NA>
    ## 3                 <NA>

``` r
result$overlap
```

    ##         lower upper overall
    ## lower    2005  1009    2005
    ## upper    1009  2004    2004
    ## overall  2005  2004    3000

``` r
result$comparisons
```

    ##   subgroup reference  estimate std.error     lower    upper
    ## 1    upper     lower 1.9326574 0.0582607 1.8020717 2.063243
    ## 2  overall     lower 0.9587599 0.0361948 0.8776327 1.039887
    ##   interval.unavailable
    ## 1                 <NA>
    ## 2                 <NA>

The first comparison estimates the difference between the effects in the
upper and lower subgroups. The second compares the effect in the full
population with that in the lower subgroup. Its population value is
\\1-0=1\\. The intervals in `result$effects` are pointwise. The
[Bonferroni adjustment](#policy-compare) in `result$comparisons` applies
to the two differences from the reference. The subgroups, treatment
contrast and reference are specified independently of the evaluation
data.

With assignment probabilities, let \\D_i=Z_i(1)-Z_i(0)\\ be the
difference in [contributions](#value) for the two treatments. The
estimate \\\widehat\Delta_g\\ is the mean of \\D_i\\ in subgroup \\g\\.
The covariance estimate for two subgroup effects is

\\ \widehat C\_{gh}= \frac{\sum_i S\_{ig}
S\_{ih}(D_i-\widehat\Delta_g)(D_i-\widehat\Delta_h)}
{\sqrt{n_g(n_g-1)n_h(n_h-1)}}. \\

Only patients in both subgroups contribute to the numerator. For
\\g=h\\, the expression reduces to the sample variance of \\D_i\\ in
subgroup \\g\\ divided by \\n_g\\. The variance estimate for the
difference is \\\widehat C\_{gg}+\widehat C\_{rr}-2\widehat C\_{gr}\\.
The matrices `result$effect.vcov` and `result$vcov` give the covariances
of the subgroup effects and of the differences, respectively. For binary
outcomes, see the subgroup influence function in [Wei et al. (2023,
equation 8)](https://doi.org/10.1111/biom.13800).

When using [balancing weights](#value-balance), we estimate the weights
once in the evaluation sample and normalize them within each subgroup
and treatment. The covariance estimate uses cross-products of the
[weighted residual contributions](#policy-inference) for patients in
both subgroups. Population inference also includes the corresponding
cross-products of the centered, target-weighted mean differences.
Balance and the conditions for inference must hold within each subgroup.

## Treatment rules with a common reference

Suppose we wish to compare both the fitted rule and assignment of
treatment 1 to all patients with assignment of treatment 0 to all
patients. The mean improvements in the [trial population](#example) are
\\4/3\\ and \\1\\, respectively. We use the same fitted outcome
regression and the same evaluation patients for both comparisons.

``` r
rules <- list(control = 0, fitted = fit, treat.all = 1)
gains <- policy.compare(test$y, test$a, rules, reference = "control",
                        pi.x = 0.5, outcome.mean = reg, newx = test$x)
gains$comparisons
```

    ##        rule reference estimate  std.error     lower    upper
    ## 1    fitted   control 1.358888 0.03666694 1.2767028 1.441074
    ## 2 treat.all   control 1.060366 0.04622133 0.9567657 1.163967
    ##   interval.unavailable
    ## 1                 <NA>
    ## 2                 <NA>

``` r
gains$vcov
```

    ##                fitted   treat.all
    ## fitted    0.001344464 0.001479729
    ## treat.all 0.001479729 0.002136412

For \\J\\ prespecified comparisons with a common reference \\d_0\\, let
\\D\_{ij}=Z_i(d_j)-Z_i(d_0)\\ denote patient \\i\\’s contribution to the
estimated difference for rule \\d_j\\. The \\(j,k)\\ entry of
`gains$vcov` is

\\\frac{1}{n(n-1)}\sum\_{i=1}^n (D\_{ij}-\bar D_j)(D\_{ik}-\bar D_k),\\

where \\\bar D_j\\ is the sample mean of \\D\_{ij}\\. The two estimates
can be correlated since they use the same patients and the same
reference. For a prespecified subgroup, the sample means, sum and sample
size refer to subgroup members.

By default, the [Bonferroni
intervals](https://www.itl.nist.gov/div898/handbook/prc/section4/prc473.htm)
use the standard normal quantile \\z\_{1-\alpha/(2J)}\\. For two
comparisons and a family confidence level of 95%, each interval has a
nominal confidence level of 97.5%. Specifying `adjust = "none"` gives
pointwise intervals. The [conditions for inference](#policy-inference)
apply to each comparison. The rules and the reference are fixed before
evaluation.

In
[`policy.compare()`](https://jaredhuling.org/personalized/reference/policy.compare.md),
the argument `outcome.mean` specifies a common outcome regression for
all rules. Omitting this argument gives unaugmented estimates. With
balancing weights, the same weights enter all comparisons. The
covariance calculation then uses the [variance components for balancing
weights](#policy-inference), with cross-products in place of squares.

## Evaluation with balancing weights

[Balancing
weights](https://jaredhuling.org/personalized/articles/balancing_weights.md)
are defined jointly for the observations in the evaluation sample. For
example, the weights in each treatment arm may be chosen to match the
means of a set of covariates in a common target population. In this case
we distinguish the weights \\b_i\\ defining the target population
(`target.weights`) from the balancing weights \\w_i\\ for patients
receiving their observed treatments (`weights`). Equal \\b_i\\ give the
empirical distribution of the evaluation covariates.

Let \\q_i=S_i b_i/\sum_j S_j b_j\\ denote the target mass for patient
\\i\\ in the subgroup and let \\d_i=d(X_i)\\. Write \\Q_a=\sum_i q_i
I(d_i=a)\\ for the target fraction recommended treatment \\a\\ and
\\G_a=\\i:S_i=1, A_i=d_i=a\\\\ for the subgroup members who received
that recommendation. The estimator in
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
is

\\\widehat V_S(d)= \sum_i q_i u\_{d_i}(X_i) +\sum\_{a:Q_a\>0}Q_a
\frac{\sum\_{i\in G_a}w_i\\Y_i-u_a(X_i)\\} {\sum\_{i\in G_a} w_i}.\\

The first term averages the predicted outcomes under the rule over the
target population. For each recommendation, we estimate the mean
residual among patients who received the recommended treatment. We then
average the mean residuals using the target fractions. With \\u_a=0\\
this gives a weighted mean of the treatment-specific means among
patients who received the recommended treatment. Multiplying the weights
in any treatment arm by a positive constant leaves the estimate
unchanged.

The estimator uses the weighted residual formulation in [Kallus (2018,
Section
2.1)](https://proceedings.neurips.cc/paper/2018/hash/6616758da438b02b8d360ad83a5b3d77-Abstract.html)
with a separate normalization for each recommendation. We use the
balancing weights directly, without estimating assignment probabilities.

For illustration, we retain the conditional means in the trial example
and allow treatment assignment to depend on \\X\\. We sample patients
with \\X=-1,0,1\\ in proportions 0.5, 0.3 and 0.2. The target population
assigns equal mass to the three values. Within each treatment we assign
each patient weight equal to the reciprocal of the number of patients
with the same value of \\X\\ receiving that treatment.

``` r
set.seed(591)
x.obs <- cbind(x = sample(-1:1, 1500, replace = TRUE, prob = c(.5, .3, .2)))
z <- x.obs[, 1]
a.obs <- rbinom(length(z), 1, 0.5 + 0.2 * z)
y.obs <- 5 - z + a.obs * (1 + 2*z) + rnorm(length(z))

balance <- function(x, trt) {
    1 / ave(rep(1, nrow(x)), x[, 1], trt, FUN = sum)
}
target <- 1 / ave(rep(1, length(z)), z, FUN = sum)
set.seed(595)
balanced <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                         weights = balance, target.weights = target,
                         outcome.mean = outcome.model, comparator = 0)
round(c(balanced$values, difference = balanced$estimate), 2)
```

    ##       rule comparator difference 
    ##       6.29       4.99       1.30

``` r
balanced$diagnostics
```

    ##         rule treatment recommended agreements target.share weight.sum
    ## 1       rule         0         752        541    0.3333333          1
    ## 2       rule         1         748        428    0.6666667          2
    ## 3 comparator         0        1500        861    1.0000000          3
    ## 4 comparator         1           0          0    0.0000000          0
    ##   effective.n
    ## 1    541.0000
    ## 2    427.4019
    ## 3    561.6785
    ## 4      0.0000

The function `balance()` receives all evaluation covariates and
treatment assignments once. Only the outcome regression is cross-fitted.
The rule was estimated in the independent training sample. For the
fitted rule the target shares are \\1/3\\ for treatment 0 and \\2/3\\
for treatment 1. The estimated improvement over treatment 0 is 1.3. The
true improvement is \\4/3\\ in the target population and
\\0.3(1)+0.2(3)=0.9\\ in the population from which the evaluation
observations were sampled.

Each recommendation with positive target mass requires positive total
weight among patients who received the recommended treatment. The
component `diagnostics` reports the number of agreements, total weight
and effective sample size for each recommendation. In this example we
balance the full distribution of the discrete covariate within each
treatment. In general, balance of a set of means in the full sample need
not imply balance within a subgroup or recommendation group. Residual
imbalance can introduce bias when the outcome model is misspecified. For
intervals with balancing weights see [inference for a fixed
rule](#policy-inference).

### Covariate balance within recommendation groups

For the rule estimated in the trial, the patients recommended treatment
1 have \\X=0\\ or \\X=1\\. We would like the weighted proportion with
\\X=1\\ among those who received treatment 1 in this group to be
\\1/2\\. Comparing them with all patients in the target population would
give a target proportion of \\1/3\\. The latter comparison pertains to
the rule that assigns treatment 1 to everyone.

For each treatment \\a\\,
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
constructs a comparison between the following two groups.

| Group in `cobalt` | Patients in the subgroup | Before weighting | After weighting |
|:---|:---|:---|:---|
| 0 | All patients for whom the rule recommends \\a\\ | Target weights \\b_i\\ | Target weights \\b_i\\ |
| 1 | Patients for whom the rule recommends \\a\\ and who received \\a\\ | Equal weights | Analysis weights \\w_i\\ |

Patients in group 1 also contribute to group 0. These groups describe
the two covariate distributions in the comparison. We use
[`cobalt::bal.tab()`](https://ngreifer.github.io/cobalt/reference/bal.tab.formula.html)
to compute the balance measures. For a covariate \\h(X)\\, the
difference in weighted means for recommendation \\a\\ is

\\\frac{\sum\_{i\in G_a} w_i h(X_i)}{\sum\_{i\in G_a} w_i}
-\frac{\sum\_{i:d_i=a} q_i h(X_i)}{Q_a}.\\

By default we use the target standard deviation to standardize
differences for continuous covariates and report differences in
proportions for binary covariates. The `continuous = "raw"` option gives
differences on the original scale. The [`cobalt`
documentation](https://ngreifer.github.io/cobalt/articles/faq.html)
describes the standardization conventions.

``` r
if (requireNamespace("cobalt", quietly = TRUE)) {
    comparison <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                               weights = balance, target.weights = target,
                               comparator = 0, outcome.mean = NULL,
                               balance = list(stats = c("m", "ks")))
    tab <- comparison$balance$rule[["1"]]
    tab$Balance
}
```

    ##     Type M.0.Un SD.0.Un    M.1.Un SD.1.Un     Diff.Un      KS.Un M.0.Adj
    ## x Binary    0.5      NA 0.4813084      NA -0.01869159 0.01869159     0.5
    ##   SD.0.Adj M.1.Adj SD.1.Adj      Diff.Adj       KS.Adj
    ## x       NA     0.5       NA -5.440093e-15 5.440093e-15

Here `M.0.Un` and `M.0.Adj` both equal \\1/2\\. The weighted proportion
`M.1.Adj` also equals \\1/2\\. The columns `KS.Un` and `KS.Adj` give the
Kolmogorov-Smirnov distances before and after weighting. Outcome
predictions have no role in these comparisons.

Setting `balance = TRUE` requests the default statistics. The treatment
labels index the tables in `balance$rule` and `balance$comparator`. For
example, `comparison$balance$comparator[["0"]]` compares the patients
who received treatment 0 with the entire target population. With several
covariates we can display the differences using
`cobalt::love.plot(tab, stars = "raw")`.

For each recommendation, the weighted standard deviations require at
least two patients with positive target weights in group 0 and at least
two with positive analysis weights in group 1. If either condition
fails,
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
returns `NULL` for that table. The target share and the numbers of
recommendations and agreements remain available in `diagnostics`. With
balancing weights, zero agreement weight for a group with positive
target mass precludes estimation of the value.

## Inference for the value of a fixed rule

We consider a rule specified in advance or estimated in an independent
sample. The same restriction applies to any comparison rule, subgroup
definition and cutoff. We assume independent, identically distributed
evaluation observations, the [identification
conditions](https://jaredhuling.org/personalized/articles/methods.html#conditional),
adequate overlap and finite, positive asymptotic variance. The intervals
from
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
are pointwise and conditional on the fitted rules. For confidence level
\\1-\alpha\\ we add and subtract \\z\_{1-\alpha/2}\\ times the estimated
standard error, where \\z_p\\ denotes the \\p\\ quantile of the standard
normal distribution.

| Evaluation design | `inference` | Quantity of interest |
|:---|:---|:---|
| Known assignment probabilities, with optional independently estimated outcome means | `"auto"` | Population value or difference in values |
| Known or estimated assignment probabilities with cross-fitted outcome means | `"population"` | Population value or difference in values |
| Balancing weights and outcome means | `"conditional"` | Mean under the rule for the observed target distribution of covariates, or a difference in such means |
| Balancing weights and outcome means, with fixed target weight function | `"population"` | Value or difference in values in the population defined by that function |

The default `"auto"` treats numeric assignment probabilities as known
and supplied outcome predictions as estimated independently. It omits
intervals for balancing weights or nuisance models estimated by
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md).
The function cannot determine how externally supplied predictions were
obtained. We use `conf.level = NULL` for point estimates alone.

### Estimated assignment probabilities and outcome means

In the [observational sample](#value-balance) the gain from using the
trial rule relative to treatment 0 is 0.9 in the study population. We
estimate this gain using cross-fitted assignment probabilities and
outcome means. For each patient, we use the same training observations
for both models.

``` r
set.seed(594)
assignment <- create.propensity.function(nfolds.crossfit = 3,
                                         cv.glmnet.args = list(nfolds = 3))
obs.gain <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                         pi.x = assignment, outcome.mean = outcome.model,
                         comparator = 0, inference = "population")
round(c(gain = obs.gain$estimate, obs.gain$conf.int), 3)
```

    ##  gain lower upper 
    ## 0.879 0.784 0.974

Let \\\widehat p_a\\ and \\u_a\\ be the assignment probability and
outcome mean estimated on the other folds. We substitute these estimates
in the [contribution \\Z_i(d)\\](#value). For a single rule the standard
error is the sample standard deviation of these contributions divided by
\\\sqrt{n_S}\\. For two rules we use the paired differences. See
[Narita, Yasui and Yata (2021, Section
3.2)](https://arxiv.org/pdf/2002.08536#page=7) for evaluation with
cross-fitted nuisance estimates and [Chernozhukov et
al. (2018)](https://doi.org/10.1111/ectj.12097) for the general
approach.

For a fixed rule, the conditional bias of the estimated contribution at
\\x\\, given the training observations, is

\\\frac{\widehat p_a(x)-p_a(x)}{\widehat p_a(x)}
\\u_a(x)-\mu_a(x)\\,\qquad a=d(x).\\

For example, sufficient rate conditions with a fixed number of folds of
comparable sizes, bounded conditional outcome variances and assignment
probabilities bounded away from zero, including their estimates, are
consistency of both nuisance estimates in mean square and

\\\\\widehat p_a-p_a\\\_2\\\\u_a-\mu_a\\\_2=o_p(n_S^{-1/2})\\

for each treatment and fold. Here the norm is the root mean squared
error over the subgroup covariate distribution. With known probabilities
the bias term vanishes. Cross-fitting alone does not ensure the required
rates.

### Balancing weights and the choice of target

In the earlier example we computed the target weights from the observed
frequencies of \\X\\ to give the three covariate values equal mass. For
this target we can condition on the evaluation covariates and treatment
assignments. We estimate the mean of the conditional treatment effects
over the observed target distribution. We use the same random seed as in
the [point estimate](#value-balance) to retain the folds for fitting and
tuning the outcome regression. Thus the point estimate is unchanged when
we request a conditional interval.

``` r
set.seed(595)
equal.gain <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                           weights = balance, target.weights = target,
                           outcome.mean = outcome.model, comparator = 0,
                           inference = "conditional")
round(c(gain = equal.gain$estimate, equal.gain$conf.int), 3)
```

    ##  gain lower upper 
    ## 1.304 1.203 1.406

For the study population we give each patient equal target mass. Within
each treatment we weight patients with covariate value \\x\\ by the
number of patients with that value divided by the number receiving the
treatment at \\x\\. In repeated samples the proportions at \\-1\\, 0 and
1 now vary. The population interval accounts for this additional source
of variation.

``` r
study.weights <- function(x, trt) {
    n.x <- ave(rep(1, nrow(x)), x[, 1], FUN = sum)
    n.x * balance(x, trt)
}
set.seed(595)
study.gain <- policy.value(y.obs, a.obs, rule = fit, newx = x.obs,
                           weights = study.weights, outcome.mean = outcome.model,
                           comparator = 0, inference = "population")
round(c(gain = study.gain$estimate, study.gain$conf.int), 3)
```

    ##  gain lower upper 
    ## 0.879 0.786 0.972

``` r
round(study.gain$variance.components, 5)
```

    ##   residual covariates 
    ##    0.00138    0.00086

The two population gains are \\4/3\\ and \\0.9\\, respectively. The
change in the point estimate reflects the different weights assigned to
the three values of \\X\\. For a population with covariate density
proportional to \\b(x)\\ times the study density, we supply the values
of a prespecified function \\b\\ in `target.weights` and balancing
weights for that population. This formula assumes \\b\\ is fixed. If we
estimate \\b\\ from the evaluation sample, changes in the estimated
function can affect the variance. We omit the population interval when
the weight function returns the target weights.

### Variance of the augmented estimator with balancing weights

For a single rule, let \\m_i=u\_{d_i}(X_i)\\ and let \\r_i\\ be the
coefficient of the observed residual in the [augmented
estimator](#value-balance). Thus \\r_i=Q_a w_i/\sum\_{j\in G_a}w_j\\ for
\\i\in G_a\\ and zero otherwise. For two rules we take the difference in
their \\m_i\\ and the difference in their \\r_i\\ before computing
either variance component. This accounts for patients who contribute to
both estimates.

Write \\\widehat\theta\\ for the estimated value or difference in values
and \\e_i=Y_i-u\_{A_i}(X_i)\\. The variance estimates are

\\\widehat V\_{\mathrm{conditional}}=\sum_i r_i^2 e_i^2,\qquad \widehat
V\_{\mathrm{population}}=\widehat V\_{\mathrm{conditional}} +\sum_i
q_i^2(m_i-\widehat\theta)^2.\\

The first term estimates the variability in the observed outcomes given
the covariates and assignments. The second estimates the variability due
to sampling the covariates for a fixed target weight function. [Athey,
Imbens and Wager (2018, Corollary
6)](https://arxiv.org/pdf/1604.07125#page=14) use squared weighted
residuals for a treatment comparison under a particular balancing
procedure. With user-supplied weights the following conditions require
separate consideration.

For a single rule let \\\delta\_{ia}=u_a(X_i)-\mu_a(X_i)\\. The error
due to imbalance in the outcome prediction errors is

\\\sum_i q_i\delta\_{i,d_i}-\sum_i r_i\delta\_{i,A_i}.\\

We require this term to be \\o_p(n_S^{-1/2})\\ for each rule. We also
require consistency of the outcome predictions in mean square under the
squared residual weights and, for the population interval, under the
squared target weights. For example, the former requires \\n_S\sum_i
r_i^2\delta\_{i,A_i}^2=o_p(1)\\. Prediction errors may vary across folds
even among patients with identical covariates.

Sufficient conditions for the residual term include bounded conditional
fourth moments, \\\sqrt{n_S}\max_i\|r_i\|=o_p(1)\\ and convergence of
\\n_S\sum_i r_i^2\operatorname{Var}(Y_i\mid X_i,A_i)\\ to a finite
positive constant. For population inference we also assume a bounded,
nonnegative target weight function with positive mean in the subgroup.
The function omits the interval if only one patient contributes positive
agreement weight for a recommendation with positive target mass. A small
effective sample size or marked imbalance within a recommendation group
can indicate poor performance of the interval. Agreement of selected
covariate means alone cannot establish the required bound on prediction
error imbalance.

## Internal validation

### Value of cross-fitted rules

In
[`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
the rule used for patient \\i\\ is estimated without the fold containing
that patient. The training samples differ across folds. We average the
contributions for the omitted observations, giving each rule weight
proportional to the number of patients in its evaluation fold. With a
subgroup restriction these counts refer to subgroup members. [Montoya et
al. (2023, Section 2.2)](https://doi.org/10.1515/ijb-2020-0128)
distinguish this target from the value of the rule estimated on all the
observations.

``` r
set.seed(592)
cv.rule <- crossfit.subgroup(fit, nfolds = 3)
cv.gain <- policy.value(train$y, train$a, cv.rule, pi.x = 0.5,
                        outcome.mean = outcome.model, comparator = 0,
                        newx = train$x)
round(cv.gain$estimate, 2)
```

    ## [1] 1.34

``` r
cv.gain$interval.unavailable
```

    ## [1] "cross-fitted rule"

Passing the complete
[`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
result preserves the fold assignments for estimating treatment
probabilities and outcome means. The training samples overlap across
folds. Consequently, the standard error for a fixed rule evaluated on
independent observations does not apply. When the recommendations are
supplied as a vector,
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
cannot determine which observations were used to estimate the rule. For
recommendations estimated using the evaluation sample,
`conf.level = NULL` omits the interval.

### Repeated sample splitting and bootstrap bias correction

When we use the same outcomes to identify subgroups and estimate
treatment effects within them, the estimated benefit can be optimistic.
The component `fit$subgroup.trt.effects` uses the training sample. With
`crossfit.subgroup(fit)` we obtain a score and recommendation for each
patient from a rule fitted without that patient’s fold. Within each
training sample we estimate the nuisance functions, select the tuning
parameters for the benefit score and estimate the cutoff. Cross-fitting
the [nuisance
functions](https://jaredhuling.org/personalized/articles/methods.html#augmentation-model)
alone leaves the patient’s outcome in the estimation of the benefit
score.

The function
[`validate.subgroup()`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
assesses subgroup estimates after refitting the rule.

- With `method = "training_test_replication"` we repeatedly fit the rule
  in a training sample and estimate subgroup effects in the remaining
  observations. The rule can change from split to split, and each fit
  uses fewer observations than the full sample fit.
- With `method = "boot_bias_correction"` we fit the rule in each
  bootstrap sample. We estimate optimism by subtracting the estimate in
  the original sample from that in the bootstrap sample for the same
  refitted rule. We subtract the average optimism from the original
  estimate. All copies of a patient in a bootstrap sample belong to the
  same fold when we select tuning parameters. See [Harrell, Lee and Mark
  (1996)](https://pubmed.ncbi.nlm.nih.gov/8668867/) and [Huling and Yu
  (2021)](https://doi.org/10.18637/jss.v098.i05).

The training sample determines the cutoff in each replication. With
propensity scores we retain the original analysis weights for the
evaluation observations. With balancing weights,
[`validate.subgroup()`](https://jaredhuling.org/personalized/reference/validate.subgroup.md)
requires a weight function. For repeated sample splitting we compute the
weights separately in the training and test samples. For bootstrap
correction we recompute the weights in each bootstrap sample and retain
the original weights for the original sample. Likewise,
[`crossfit.subgroup()`](https://jaredhuling.org/personalized/reference/crossfit.subgroup.md)
calls the weight function once per outer training sample. It returns
predictions of the score and recommendation for the omitted patients.
Evaluation with balancing weights in
[`policy.value()`](https://jaredhuling.org/personalized/reference/policy.value.md)
requires a fixed rule.

The component `valid.replicates` gives the number of usable estimates
for each subgroup effect. The standard deviations across replications
describe variation with resampling. They do not provide confidence
intervals for the value of the fitted rule.

In the trial each replication uses a new training sample to estimate a
rule. We report the numbers of usable estimates since, for example, a
rule may recommend the same treatment to all patients in a test sample.
We use a small number of replications here to illustrate the
calculation.

``` r
set.seed(315)
split.fit <- validate.subgroup(fit, method = "training_test_replication",
                               train.fraction = 0.75, B = 10)
boot.fit <- validate.subgroup(fit, method = "boot_bias_correction", B = 10)
split.fit$valid.replicates
```

    ## Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
    ##                                         10 
    ## Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
    ##                                         10

``` r
boot.fit$valid.replicates
```

    ## Est of E[Y|T=0,Recom=0]-E[Y|T=/=0,Recom=0] 
    ##                                         10 
    ## Est of E[Y|T=1,Recom=1]-E[Y|T=/=1,Recom=1] 
    ##                                         10

[Methods for subgroup identification and treatment
selection](https://jaredhuling.org/personalized/articles/methods.html#index)
