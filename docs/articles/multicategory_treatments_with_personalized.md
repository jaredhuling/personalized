# Benefit scores for three or more treatments

For \\K\\ treatments, let \\\mu_a(x)\\ denote the conditional mean
outcome under treatment \\a\\. If larger outcomes are preferable, we
wish to recommend the treatment with the largest mean. To make this
comparison we need only \\K-1\\ differences relative to a common
reference. For example, with three treatments and treatment 3 as the
reference, we compare \\\mu_1(x)-\mu_3(x)\\, \\\mu_2(x)-\mu_3(x)\\ and
zero. If both differences are negative, treatment 3 is preferable.

Several methods in `personalized` yield estimates of these same
differences. With squared error loss, the methods differ in how the
treatments enter the fitting criterion and which coefficients can be
selected jointly.

| `model` | Response and treatment coding | Selection of effect modifiers |
|:---|:---|:---|
| [`"linear"`](#reference) | Observed outcome with a separate modified covariate for each comparison | Individual coefficients |
| [`"multivariate"`](#angle-based-direct-learning) | Vector formed by multiplying the outcome by the treatment coding vector | Joint selection across treatments |
| [`"angle"`](#scalar) | Single outcome with treatment coding in the design matrix | Joint selection across treatments, including [spline terms and interactions](#terms) |
| [`"gam"`](#additive-comparisons) | Single outcome with additive smooth functions and treatment coding in the design matrix | Selection of entire covariate contributions |

``` r
library(personalized)
```

    ## Warning: package 'Matrix' was built under R version 4.5.2

    ## Warning: package 'ggplot2' was built under R version 4.5.2

``` r
fits <- score.options(n.trts = 3, loss = "squared")
fits[c("model", "penalty", "id", "alpha")]
```

    ##           model     penalty                  id alpha
    ## 1        linear       lasso       sq_loss_lasso   1.0
    ## 2        linear       ridge       sq_loss_lasso   0.0
    ## 3        linear elastic_net       sq_loss_lasso   0.5
    ## 4           gam                     sq_loss_gam    NA
    ## 5  multivariate group_lasso       sq_loss_angle   1.0
    ## 6  multivariate       ridge       sq_loss_angle   0.0
    ## 7  multivariate   group_net       sq_loss_angle   0.5
    ## 8         angle       ridge    sq_loss_rd_angle    NA
    ## 9         angle group_lasso sq_loss_group_angle   1.0
    ## 10        angle   group_net sq_loss_group_angle   0.5

For example, `penalty = "group_lasso"` is available for both
`model = "multivariate"` and `model = "angle"`. In the former the
response has \\K-1\\ coordinates. In the latter it is scalar. The group
in the penalty consists of coefficients for a covariate across the
\\K-1\\ coordinates in either case. See the [population
scores](https://jaredhuling.org/personalized/articles/methods.html#angle-multivariate)
for the relation between the two criteria.

## Treatment comparisons in a three-arm study

We simulate an observational study with three treatments. Treatment
assignment depends on the observed covariates, and there is no
unmeasured confounding.

``` r
set.seed(123)
n.obs  <- 250
n.vars <- 10
x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)

# Treatment assignment under a multinomial logistic model
xbetat_1 <- 0.1 + 0.5 * x[,1]  - 0.25 * x[,5]
xbetat_2 <- 0.1 - 0.5 * x[,9] + 0.25 * x[,5]
trt.1.prob <- exp(xbetat_1) / (1 + exp(xbetat_1) + exp(xbetat_2))
trt.2.prob <- exp(xbetat_2) / (1 + exp(xbetat_1) + exp(xbetat_2))
trt.3.prob <- 1 - (trt.1.prob + trt.2.prob)

prob.mat <- cbind(trt.1.prob, trt.2.prob, trt.3.prob)
trt.mat <- apply(prob.mat, 1, function(rr) rmultinom(1, 1, prob = rr))
trt.num <- apply(trt.mat, 2, function(rr) which(rr == 1))
trt <- as.factor(paste0("Trt_", trt.num))

# simulate response

# conditional mean under treatment 1 minus the average across treatments
delta1 <- 2 * (0.5 + x[,2] - 2 * x[,3]  )
# conditional mean under treatment 2 minus the average across treatments
delta2 <- (0.5 + x[,6] - 2 * x[,5] )

# main covariate effects with nonlinearities
xbeta <- x[,1] + x[,9] - 2 * x[,4]^2 + x[,4] +
    0.5 * x[,5] ^ 2 + 2 * x[,2] - 3 * x[,5]

# create entire functional form of E(Y|T,X)
xbeta <- xbeta +
    delta1 * ((trt.num == 1) - (trt.num == 3) ) +
    delta2 * ((trt.num == 2) - (trt.num == 3) )

# Observed outcomes
y <- xbeta + rnorm(n.obs, sd = 2)
```

The treatment labels are stored in the factor `trt`. The integer vector
`trt.num` gives the same treatment assignments.

``` r
trt[1:5]
```

    ## [1] Trt_3 Trt_3 Trt_1 Trt_1 Trt_1
    ## Levels: Trt_1 Trt_2 Trt_3

``` r
table(trt)
```

    ## trt
    ## Trt_1 Trt_2 Trt_3 
    ##    97    86    67

The quantities `delta1` and `delta2` are deviations from the mean across
the three treatments. The third deviation is
\\-(\mathtt{delta1}+\mathtt{delta2})\\. Consequently the differences
relative to treatment 3 are \\2\\\mathtt{delta1}+\mathtt{delta2}\\ and
\\\mathtt{delta1}+2\\\mathtt{delta2}\\.

### Propensity scores for multiple treatments

We estimate the three assignment probabilities by cross-fitted
multinomial logistic regression. Each row of the resulting matrix gives
the probabilities of the three treatments for one patient. For
population weighting we need only the entry for the treatment received.
For overlap weighting we need all three entries.

``` r
ps <- create.propensity.function(nfolds.crossfit = 3,
                                  cv.glmnet.args = list(nfolds = 3))
assignment <- fit.nuisance(ps, x, trt)
p <- predict(assignment)
observed <- p[cbind(seq_len(nrow(p)), match(trt, colnames(p)))]
head(round(cbind(p, observed), 3))
```

    ##      Trt_1 Trt_2 Trt_3 observed
    ## [1,] 0.358 0.421 0.221    0.221
    ## [2,] 0.583 0.138 0.279    0.279
    ## [3,] 0.855 0.098 0.047    0.855
    ## [4,] 0.476 0.100 0.424    0.476
    ## [5,] 0.822 0.035 0.143    0.822
    ## [6,] 0.577 0.351 0.072    0.577

A user-specified function of `x` and `trt` can likewise return a vector
of observed probabilities for population weighting or a matrix of
probabilities with columns named by treatment. For two treatments a
vector has a different meaning. It gives the probability of the second
treatment level for every patient.

We assume \\0\<P(T=t\mid X=x)\<1\\ for each treatment \\t\\ and
covariate value \\x\\ in the target population. We can use
[`check.overlap()`](https://jaredhuling.org/personalized/reference/check.overlap.md)
to look for regions with little empirical overlap. This diagnostic
cannot establish positivity.

``` r
check.overlap(x = x, trt = trt, ps)
```

![Propensity score overlap plot for multi-category treatment
data.](multicategory_treatments_with_personalized_files/figure-html/check_overlap_multitreat-1.png)

Propensity score overlap plot for multi-category treatment data.

Each panel shows the distribution of the three estimated assignment
probabilities among patients who received a given treatment.

### Contrasts with a reference treatment

We use the weighting method and fit linear benefit scores by penalized
least squares. We specify treatment 3 as the reference so that the two
scores estimate differences in means relative to treatment 3. The
[methods
index](https://jaredhuling.org/personalized/articles/methods.html#multiple)
describes the treatment coding for each fit.

``` r
set.seed(123)
subgrp.multi <- fit.subgroup(x = x, y = y,
    trt = trt, propensity.func = ps,
    reference.trt = "Trt_3",
    loss = "squared", model = "linear", penalty = "lasso",
    nfolds = 3)

pred <- predict(subgrp.multi, x)
head(round(cbind(pred, truth.1 = 2*delta1 + delta2,
                 truth.2 = delta1 + 2*delta2), 2))
```

    ##      Trt_1-vs-Trt_3 Trt_2-vs-Trt_3 truth.1 truth.2
    ## [1,]           9.43          39.07   21.57   25.23
    ## [2,]          17.21          12.70   27.71   26.77
    ## [3,]         -17.38           8.52  -24.86   -9.57
    ## [4,]           3.80         -24.50  -12.49   -2.57
    ## [5,]          34.09          38.76   77.07   68.04
    ## [6,]         -11.70         -35.98   -5.53  -15.89

``` r
table(received = trt, recommended = predict(subgrp.multi, x, type = "trt.group"))
```

    ##         recommended
    ## received Trt_1 Trt_2 Trt_3
    ##    Trt_1    44    27    26
    ##    Trt_2    49    19    18
    ##    Trt_3    40     9    18

The first two columns are fitted mean differences for the training
observations. The last two give their population counterparts. The table
cross-classifies patients by treatment received and treatment
recommended. We can use
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) to compare
observed outcomes across treatments within each subgroup and modify the
resulting `ggplot` object.

``` r
pl <- plot(subgrp.multi)
pl + theme(axis.text.x = element_text(angle = 90, hjust = 1))
```

![Individual outcome observations by treatment group and
subgroup.](multicategory_treatments_with_personalized_files/figure-html/plot_multi_trt_model-1.png)

Individual outcome observations by treatment group and subgroup.

To estimate the subgroup effects in held-out observations, we use
repeated training and test splits. We use four replications here for
illustration.

``` r
set.seed(123)
validation.multi <- validate.subgroup(subgrp.multi,
    B = 4,
    method = "training_test_replication",
    train.fraction = 0.5)

print(validation.multi, digits = 2, sample.pct = TRUE)
```

    ## Target population  population 
    ## family:  gaussian 
    ## loss:    sq_loss_lasso 
    ## method:  weighting 
    ## 
    ## validation method:  training_test_replication 
    ## cutpoint:           0 
    ## replications:       4 
    ## 
    ## benefit score: f_Trt_1(x): Trt_1 vs Trt_3,  f_Trt_2(x): Trt_2 vs Trt_3 
    ##                f_Trt_3(x): 0 
    ## maxval = max(f_Trt_1(x), f_Trt_2(x)) 
    ## which.max(maxval) = The trt level which maximizes maxval
    ## Trt recom = which.max(maxval)*I(maxval > c) + Trt_3*I(maxval <= c) where c is 'cutpoint'
    ## 
    ## Average Test Set Outcomes:
    ##                                   Recommended Trt_1
    ## Received Trt_1  -7.42 (resampling SD = 3.22, 28.4%)
    ## Received Trt_2 -31.67 (resampling SD = 4.56, 27.8%)
    ## Received Trt_3 -18.47 (resampling SD = 6.37, 22.6%)
    ##                                Recommended Trt_2
    ## Received Trt_1 -7.72 (resampling SD = 20.69, 5%)
    ## Received Trt_2 1.94 (resampling SD = 6.76, 2.2%)
    ## Received Trt_3 -35.69 (resampling SD = 8.52, 1%)
    ##                                   Recommended Trt_3
    ## Received Trt_1   -7.75 (resampling SD = 0.39, 6.2%)
    ## Received Trt_2 -25.23 (resampling SD = 16.63, 3.8%)
    ## Received Trt_3      5.11 (resampling SD = 2.59, 3%)
    ## 
    ## Treatment effects conditional on subgroups:
    ## Est of E[Y|T=Trt_1,Recom=Trt_1]-E[Y|T=/=Trt_1,Recom=Trt_1] 
    ##                        16.99 (resampling SD = 4.76, 78.8%) 
    ## Est of E[Y|T=Trt_2,Recom=Trt_2]-E[Y|T=/=Trt_2,Recom=Trt_2] 
    ##                        19.82 (resampling SD = 19.24, 8.2%) 
    ## Est of E[Y|T=Trt_3,Recom=Trt_3]-E[Y|T=/=Trt_3,Recom=Trt_3] 
    ##                         22.11 (resampling SD = 13.76, 13%) 
    ## 
    ## Est of 
    ## E[Y|Trt received = Trt recom] - E[Y|Trt received =/= Trt recom]:                             
    ## 17.34 (resampling SD = 4.53)

With `sample.pct = TRUE` the output gives the average percentage of
patients in each subgroup. We plot the estimated outcomes by treatment
received within each subgroup.

``` r
plv <- plot(validation.multi)
plv + theme(axis.text.x = element_text(angle = 90, hjust = 1))
```

![Validation results for multi-category treatment
data.](multicategory_treatments_with_personalized_files/figure-html/plotcomparemultivalidated-1.png)

Validation results for multi-category treatment data.

## Angle-based direct learning

In a penalized regression with a reference treatment, the choice of
reference can affect which covariates are selected. In the angle-based
formulation of [Qi, Liu, Fu and Liu (2020, equations 10 to
14)](https://doi.org/10.1080/01621459.2018.1529597), we estimate the
scores jointly and choose a reference only for reporting contrasts. We
represent the \\K\\ treatments by the vertices of a regular simplex in
\\K-1\\ dimensions. Let \\w_j\\ denote the vertex for treatment \\j\\.
For a patient who received treatment \\j\\ and had outcome \\Y\\, the
multivariate response is \\K Y w_j\\. We obtain the estimated mean
differences by projecting the fitted values onto the treatment vectors
and rescaling the differences by \\(K-1)/K\\.

``` r
set.seed(832)
angle <- fit.subgroup(x, y, trt, propensity.func = ps, loss = "sq_loss_angle",
                      nfolds = 3, target = "overlap")
angle$weight.diagnostics
```

    ##   treatment  n    total       max      ess
    ## 1     Trt_1 97 15.41824 0.5945643 50.24849
    ## 2     Trt_2 86 14.91506 0.8065657 47.04198
    ## 3     Trt_3 67 15.98231 0.6590173 48.83092

``` r
head(predict(angle, x, type = "trt.group"))
```

    ## [1] "Trt_2" "Trt_1" "Trt_2" "Trt_1" "Trt_2" "Trt_3"

``` r
head(treatment.effects(angle)$delta)
```

    ##      Trt_2-vs-Trt_1 Trt_3-vs-Trt_1
    ## [1,]      48.652900     -0.9891112
    ## [2,]      -2.246668    -17.9250945
    ## [3,]      30.837880     18.4966305
    ## [4,]     -28.735096     -0.1446242
    ## [5,]      23.827217    -27.8408805
    ## [6,]     -12.850428     17.4975745

For the angle-based fits below we report differences relative to
treatment 1, the first factor level. We use the [generalized overlap
weights of Li and Li (2019)](https://doi.org/10.1214/19-AOAS1282) to
place more emphasis on patients for whom each treatment option is
reasonably likely. Since this changes the population to which the
subgroup treatment effects pertain, we would use the same weighting
scheme to compare the two approaches. For example, for patients
recommended treatment 2 we compare their weighted mean outcome under
treatment 2 with the weighted mean outcome pooled across the remaining
treatments. To compare treatment 2 specifically with treatment 1, we can
use the corresponding two entries of
`angle$subgroup.trt.effects$avg.outcomes`.

### Scalar response

In the scalar regression, we first subtract the average of the estimated
conditional means across the \\K\\ treatments from the observed outcome.
We then regress this residual on the covariates using the vertex for the
treatment received to construct the design matrix. For the scalar
regression see [Qi et al. (2020, equation
16)](https://doi.org/10.1080/01621459.2018.1529597). We use the residual
squared error criterion in equation (6) of [Meng and Qiao
(2022)](https://doi.org/10.1214/22-EJS2025) with a ridge penalty on the
interactions. In this formulation, if we estimate the average of the
conditional means well, the treatment effects can be estimated well even
with a misspecified propensity score model, provided our model for the
treatment effects is sufficiently flexible and the amount of
regularization is small.

``` r
g <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                    cv.glmnet.args = list(nfolds = 3))
rd <- fit.subgroup(x, y, trt, propensity.func = ps, augment.func = g,
                   loss = "sq_loss_rd_angle", nfolds = 3, target = "overlap")
head(treatment.effects(rd)$delta)
```

    ##      Trt_2-vs-Trt_1 Trt_3-vs-Trt_1
    ## [1,]      28.126405      -6.108388
    ## [2,]      -9.361053     -18.503184
    ## [3,]      15.794200      15.931951
    ## [4,]     -17.499086       4.042308
    ## [5,]      -2.051093     -40.033084
    ## [6,]     -22.983738       7.370230

For binary and count outcomes we can also use simplex coding in the
modified covariates regression in Section 2.4 of [Huling and Yu
(2021)](https://doi.org/10.18637/jss.v098.i05). For the logistic loss
see [Qi et al. (2020, equations 18 and
22)](https://doi.org/10.1080/01621459.2018.1529597). The options
`logistic_loss_angle` and `poisson_loss_angle` use a ridge penalty. The
corresponding options for joint selection of treatment effect modifiers
are `logistic_loss_group_angle` and `poisson_loss_group_angle`. In these
models a difference between arm scores is on the scale of the linear
predictor. We use
[`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
to obtain differences on the outcome scale.

### Estimation of risk differences with linear augmentation

Suppose we are interested in differences in the probabilities of a
positive response under the three treatments. With `logistic_loss_angle`
and `augment.func = TRUE` we first estimate each patient’s response
probability under each treatment. For fitted probabilities
\\u_1,u_2,u_3\\, the default correction \\c\\ solves

\\\sum\_{a=1}^3 \mathrm{logit}(u_a-c)=0.\\

This equation follows from the constraint that the three treatment
scores sum to zero. We subtract \\c\\ from the observed binary outcome
in the logistic loss and hold it fixed when estimating the scores. The
correction is common to all treatments, so it cancels from the
differences in the conditional means. The adjusted response may lie
outside the unit interval. We use a ridge penalty on all coefficients,
including treatment main effects. In the following example we specify
the outcome regression to use three folds for cross-fitting and fix the
ridge penalty at 1.

``` r
set.seed(812)
event <- as.integer(y > 0)
prob <- create.augmentation.function("binomial", scale = "arm.means",
                                      nfolds.crossfit = 3,
                                      cv.glmnet.args = list(nfolds = 3))
binary <- fit.subgroup(x, event, trt, propensity.func = ps,
                       loss = "logistic_loss_angle", augment.func = prob,
                       lambda = 1, target = "overlap")
head(treatment.effects(binary)$delta)
```

    ##      Trt_2-vs-Trt_1 Trt_3-vs-Trt_1
    ## [1,]     0.52464235   -0.069049353
    ## [2,]     0.39444993   -0.234133350
    ## [3,]     0.14983193    0.114639745
    ## [4,]    -0.07042802    0.007832417
    ## [5,]     0.24184469   -0.690339623
    ## [6,]    -0.46821034    0.182443318

The two columns give estimated differences in response probabilities
relative to the first treatment. If \\s_a\\ is the centered score for
treatment \\a\\, the comparison with treatment 1 is
\\\mathrm{expit}(s_a)-\mathrm{expit}(s_1)\\. No outcome regression is
needed to evaluate this difference for a new patient. See
[`?linear_augmentation`](https://jaredhuling.org/personalized/reference/linear_augmentation.md)
for the extension of the two-treatment correction of [Chen et al. (2017,
Web Appendix B)](https://doi.org/10.1111/biom.12676).

## Selection of treatment effect modifiers

With three treatments, each covariate has two coefficients in the scalar
regression. The [group lasso penalty of Yuan and Lin
(2006)](https://doi.org/10.1111/j.1467-9868.2005.00532.x) on the
Euclidean norm of each pair of coefficients allows us to select
covariates jointly across treatment comparisons. This norm is unchanged
by a rotation of the simplex, so the penalty does not depend on the
choice of reference treatment.

For \\K\\ treatments denote the vector of \\K-1\\ coefficients for
covariate \\j\\ by \\\beta_j\\. Let \\R_i\\ be the outcome after
subtracting the estimated average of the conditional means across
treatments, and let \\q_i\\ denote the observation weight. We minimize
\\ \frac{\sum_i q_i \left\[R_i-w\_{A_i}^{\mathsf T} \\\beta_0+\sum_j
x\_{ij}\beta_j\\\right\]^2}{2\sum_i q_i}
+\lambda\sum\_{j=1}^p\\\beta_j\\\_2. \\ We leave the treatment main
effects \\\beta_0\\ unpenalized. Since the units in which a covariate is
measured can affect its selection, we standardize the covariates in each
training sample before forming the interactions with treatment.

``` r
set.seed(466)
group.fit <- fit.subgroup(x, y, trt, propensity.func = ps, augment.func = g,
                          loss = "squared", model = "angle",
                          penalty = "group_lasso", target = "overlap",
                          standardize = TRUE, nfolds = 3)
group.fit$model$lambda.min
```

    ## [1] 1.714594

``` r
beta <- group.fit$arm.coefficients[-1, , drop = FALSE]
beta[rowSums(abs(beta)) > 0, , drop = FALSE]
```

    ##         Trt_1      Trt_2      Trt_3
    ## V2  0.6509146  0.4620167 -1.1129312
    ## V3 -1.5741853 -0.1605349  1.7347202
    ## V4 -2.3547951  2.1751266  0.1796684
    ## V5  0.3454064 -1.4912255  1.1458191
    ## V9  0.9198107 -2.5715711  1.6517605

Each row gives the coefficients for a selected covariate on its original
scale. The difference between two columns gives the estimated change in
the treatment contrast per unit increase in the covariate, holding the
remaining covariates fixed.

To select the penalty we minimize the weighted mean squared prediction
error for the treatment each patient received. We refit the outcome
regression on each training sample and predict the common mean for
patients in the corresponding validation fold. The treatment weights are
held fixed during tuning. A user-supplied augmentation function must
accept `newx` for these predictions. If we specify a single positive
`lambda`, the penalty is fixed and we only need the common mean for the
patients used to fit the rule.

### Nonlinear treatment contrasts for a binary outcome

In the example above, the fourth covariate has a quadratic effect on the
conditional mean of the continuous outcome under all three treatments.
This effect cancels from differences in conditional means. After
dichotomizing the outcome at zero, however, the probability of exceeding
zero depends on how close the mean is to zero. Thus the risk difference
between two treatments can vary with the fourth covariate.

We allow this dependence to vary smoothly by including a natural cubic
spline in `V4`, the fourth column of `x`. We also include the product of
the second and third covariates. The spline has three basis functions.
With three treatments the six coefficients of these basis functions
constitute a single group, and the two coefficients of the product
constitute another group.

``` r
set.seed(261)
rule <- fit.subgroup(x, event, trt, propensity.func = ps, target = "overlap",
                     loss = "logistic", penalty = "group_lasso", augment.func = prob,
                     score.formula = ~ V2 * V3 + splines::ns(V4, df = 3) + V5 + V6,
                     standardize = TRUE, nfolds = 3, nlambda = 10)
rule$model$lambda.min
```

    ## [1] 0.01356764

``` r
table(rule$model$groups)
```

    ## 
    ## splines::ns(V4, df = 3)                      V2                   V2:V3 
    ##                       3                       1                       1 
    ##                      V3                      V5                      V6 
    ##                       1                       1                       1

``` r
head(treatment.effects(rule, newx = x)$delta)
```

    ##   Trt_2-vs-Trt_1 Trt_3-vs-Trt_1
    ## 1     0.24093750    -0.04445468
    ## 2     0.15665907    -0.17134245
    ## 3    -0.03001602     0.24705685
    ## 4    -0.06071816     0.05655820
    ## 5     0.14133531    -0.62044962
    ## 6    -0.31321449    -0.15633392

The table gives the number of design columns for each candidate term. We
estimate the spline knots in each training sample and use those knots
for the patients omitted from that sample. The models for the treatment
probabilities and the outcome use all ten original covariates. The last
two columns of output give the estimated risk differences for treatments
2 and 3 relative to treatment 1.

The [group lasso](https://doi.org/10.1111/j.1467-9868.2007.00627.x)
allows the entire spline to be excluded from the fitted score. The
additional ridge penalty on all coefficients ensures a finite minimizer
of the corrected loss. With `poisson_loss_group_angle` the same grouping
applies and
[`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
gives differences in mean counts. See the [methods
vignette](https://jaredhuling.org/personalized/articles/methods.html#angle-glm)
for the two penalties and the validation criteria.

#### Penalties for individual terms

Suppose that the second and third covariates are of particular interest
and that we wish to retain both main terms regardless of whether we
select their interaction. We set the penalty factors for `V2` and `V3`
to zero and assign a factor of one to each remaining term. With the
[group elastic
net](https://jaredhuling.org/personalized/articles/methods.html#group-net)
we estimate the following model.

``` r
terms <- unique(rule$model$groups)
factors <- setNames(rep(1, length(terms)), terms)
factors[c("V2", "V3")] <- 0
set.seed(261)
net <- fit.subgroup(x, event, trt, propensity.func = ps, target = "overlap",
                    loss = "logistic", model = "angle", penalty = "group_net",
                    alpha = 0.5, augment.func = prob, penalty.factor = factors,
                    score.formula = ~ V2 * V3 + splines::ns(V4, df = 3) + V5 + V6,
                    standardize = "group", nfolds = 3, nlambda = 10)
net$model$penalty.factor
```

    ##                      V2                      V3 splines::ns(V4, df = 3) 
    ##                       0                       0                       1 
    ##                      V5                      V6                   V2:V3 
    ##                       1                       1                       1

``` r
net$arm.coefficients
```

    ##                                Trt_1       Trt_2      Trt_3
    ## (Intercept)               0.24306328 -0.12529584 -0.1177674
    ## V2                        0.19817698  0.01012474 -0.2083017
    ## V3                       -0.15964588 -0.05254038  0.2121863
    ## splines::ns(V4, df = 3)1  0.16814115 -0.55691774  0.3887766
    ## splines::ns(V4, df = 3)2 -0.26323956  0.69621386 -0.4329743
    ## splines::ns(V4, df = 3)3 -0.39557424  0.67670180 -0.2811276
    ## V5                        0.06513852 -0.11279293  0.0476544
    ## V6                        0.00000000  0.00000000  0.0000000
    ## V2:V3                     0.00000000  0.00000000  0.0000000

The two main terms remain subject to the additional ridge penalty for
logistic loss. The product `V2:V3` can be excluded. With
`standardize = "group"` the penalty on the spline depends on the
variation in its fitted contribution across patients. The reported
coefficients correspond to the original basis.

## Additive treatment comparisons

For a second example, consider a randomized study with a continuous
baseline marker \\U\\ and an indicator \\B\\ of prior treatment. Suppose
that the conditional mean differences relative to treatment 1 are

\\ \Delta\_{21}(u,b)=1.5-u^2,\qquad \Delta\_{31}(u,b)=0.9u+b-0.5. \\

For a patient without prior treatment, treatment 1 is preferable at
\\u=-2\\, treatment 2 at \\u=0\\ and treatment 3 at \\u=2\\. Prior
treatment increases the benefit of treatment 3 by one unit at each value
of the marker. The benefit of treatment 2 relative to treatment 1 is the
same with and without prior treatment.

``` r
set.seed(281)
n <- 360
u <- runif(n, -2, 2)
b <- rbinom(n, 1, 0.5)
covariates <- cbind(marker = u, prior = b)
a <- sample(rep(1:3, each = n / 3))
outcome <- 2 + u + (a == 2) * (1.5 - u^2) +
    (a == 3) * (0.9 * u + b - 0.5) + rnorm(n, sd = 0.6)
design <- create.propensity.function(probabilities = c("1" = 1/3, "2" = 1/3, "3" = 1/3))
```

We fit an [additive benefit
score](https://jaredhuling.org/personalized/articles/methods.html#angle-gam)
with a smooth function of the marker and a linear term for prior
treatment. With `k = 7` we use six coefficients per simplex coordinate
for the marker after centering. The two coordinates share the smoothing
parameter for curvature. With `select = "all"` we also estimate one
parameter for shrinkage of the linear component of the marker and one
for the two coefficients of prior treatment.

``` r
additive <- fit.subgroup(covariates, outcome, a, propensity.func = design,
                         loss = "squared", model = "gam", k = 7,
                         select = "all", augment.func = TRUE)
patients <- cbind(marker = c(-2, 0, 2), prior = 0)
round(predict(additive, patients), 2)
```

    ##      2-vs-1 3-vs-1
    ## [1,]  -1.88  -2.47
    ## [2,]   1.54  -0.30
    ## [3,]  -2.28   1.04
    ## attr(,"comparison.trts")
    ## [1] 2 3
    ## attr(,"reference.trt")
    ## [1] 1
    ## attr(,"trts")
    ## [1] 1 2 3

``` r
predict(additive, patients, type = "trt.group")
```

    ## [1] 1 2 3
    ## attr(,"comparison.trts")
    ## [1] 2 3
    ## attr(,"reference.trt")
    ## [1] 1
    ## attr(,"trts")
    ## [1] 1 2 3

For a patient with a marker value of 1 and prior treatment, we can
separate the contribution of each covariate to each estimated
difference. The first row below gives the average fitted difference over
the training sample. The second and third rows give the changes
associated with the marker and prior treatment relative to their average
contributions. Each column sums to the estimated mean difference for
this patient.

``` r
patient <- cbind(marker = 1, prior = 1)
parts <- predict(additive, patient, type = "terms")[1, , ]
round(rbind(parts, Total = colSums(parts)), 2)
```

    ##             2-vs-1 3-vs-1
    ## (Intercept)   0.16   0.00
    ## marker        0.37   0.97
    ## prior        -0.02   0.53
    ## Total         0.51   1.49

The dashed curves in the figure give the two conditional mean
differences used to generate the outcomes. The horizontal line at zero
represents treatment 1. For each value of the marker the highest of the
three solid lines indicates the recommended treatment.

``` r
grid <- expand.grid(marker = seq(-2, 2, length.out = 121), prior = 0:1)
est <- predict(additive, as.matrix(grid))
curves <- rbind(
    data.frame(grid, comparison = "2 vs. 1", estimate = est[, 1],
               truth = 1.5 - grid$marker^2),
    data.frame(grid, comparison = "3 vs. 1", estimate = est[, 2],
               truth = 0.9 * grid$marker + grid$prior - 0.5)
)
curves$prior <- factor(curves$prior, labels = c("No prior treatment", "Prior treatment"))
ggplot(curves, aes(marker, colour = comparison)) +
    geom_hline(yintercept = 0, colour = "grey35") +
    geom_line(aes(y = truth, linetype = "True"), linewidth = 0.7) +
    geom_line(aes(y = estimate, linetype = "Estimated"), linewidth = 0.9) +
    facet_wrap(~ prior) +
    scale_colour_manual(values = c("#1065B3", "#C44A1B")) +
    scale_linetype_manual(values = c(Estimated = "solid", True = "dashed")) +
    labs(x = "Baseline marker", y = "Conditional mean difference",
         colour = NULL, linetype = NULL) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
```

![Estimated and true treatment differences by marker value and prior
treatment. The preferred treatment changes from 1 to 2 to 3 as the
marker
increases.](multicategory_treatments_with_personalized_files/figure-html/additive-curves-1.png)

For logistic and Poisson losses the same calculation gives contributions
to a contrast on the linear predictor scale. The corresponding
differences in probabilities or mean counts are obtained from
[`treatment.effects()`](https://jaredhuling.org/personalized/reference/treatment.effects.md)
after including any common offset.

For an analysis with [balancing
weights](https://jaredhuling.org/personalized/articles/balancing_weights.html#score)
the same terms can be used to assess covariate balance before and after
weighting. For a prespecified pair of treatments,
[`subgroup.compare()`](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#subgroup-compare)
estimates the same contrast in each subgroup. The arguments `treatment`
and `comparator` determine the order of subtraction independently of the
reference used to report fitted scores.
