# Boosted trees for estimation of benefit scores

Suppose the effect of treatment increases with one marker for patients
with high values of a second marker and decreases with it for the
remaining patients. A linear score with only main terms in the markers
may then have little association with the treatment effect. With a tree,
a split on the first marker can depend on the value of the second.

We use [XGBoost (Chen and Guestrin,
2016)](https://doi.org/10.1145/2939672.2939785) to estimate a benefit
score for two treatments. The loss determines the relation of the score
to the treatment contrast. The following choices are available with both
weighting and A-learning.

``` r
library(personalized)
```

    ## Warning: package 'Matrix' was built under R version 4.5.2

    ## Warning: package 'ggplot2' was built under R version 4.5.2

``` r
trees <- score.options(n.trts = 2, model = "xgboost")
trees[c("loss", "id", "correction")]
```

    ##       loss                    id correction
    ## 1  squared       sq_loss_xgboost      FALSE
    ## 2 logistic logistic_loss_xgboost       TRUE
    ## 3  poisson  poisson_loss_xgboost       TRUE

Here `model = "xgboost"` specifies the form of the benefit score. A
[boosted tree nuisance
model](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.html#learners)
can be used for the propensity score or the outcome regression
independently of this choice.

## Treatment effects involving two markers

Let \\X_1\\ and \\X_2\\ be independent standard normal markers and \\A\\
a randomized treatment with \\P(A=1)=1/2\\. The conditional mean under
treatment \\a\\ is

\\\mu_a(x)=3+x_1+x_2+(2a-1)(0.25+x_1 x_2).\\

The conditional mean difference is \\\Delta(x)=0.5+2x_1x_2\\. For a
given value \\x_2\\, the slope of the treatment effect as a function of
the first marker is \\2x_2\\. Averaging over the second marker gives a
treatment effect of 0.5 at *every* value of the first marker. The same
holds with the roles of the markers reversed.

``` r
trial <- function(n) {
    x <- cbind(first = rnorm(n), second = rnorm(n))
    a <- rbinom(n, 1, 0.5)
    delta <- 0.5 + 2*x[, 1]*x[, 2]
    y <- 3 + rowSums(x) + (a - 0.5)*delta + rnorm(n)
    list(x = x, y = y, a = a, delta = delta)
}
set.seed(431)
train <- trial(1200)
test <- trial(2000)
assignment <- create.propensity.function(probabilities = 0.5)
outcome <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                         cv.glmnet.args = list(nfolds = 3))
```

## Estimation of the benefit score with XGBoost

We use weighting and squared error loss for both fits. The population
score is \\\Delta(x)/2\\. We first restrict the score to a linear
combination of the two markers and an intercept.

``` r
linear <- fit.subgroup(train$x, train$y, train$a, propensity.func = assignment,
                       augment.func = outcome, loss = "squared",
                       model = "linear", penalty = "lasso", nfolds = 3)
```

For the boosted score we allow splits on both markers within a tree. We
fix the maximum depth at three and the learning rate at 0.05. For this
choice of tree parameters, we use three-fold cross-validation to select
the number of iterations, up to a maximum of 200. The argument
`early_stopping_rounds` limits the number of successive iterations
without improvement in the validation criterion.

``` r
params <- list(max_depth = 3, eta = 0.05, nthread = 1)
boosted <- fit.subgroup(train$x, train$y, train$a, propensity.func = assignment,
                        augment.func = outcome, loss = "squared",
                        model = "xgboost", params = params, nfold = 3,
                        nrounds = 200, early_stopping_rounds = 15, verbose = 0)
boosted$best.iter
```

    ## [1] 169

For a known interaction we could include the product of the two markers
as a column of the linear design matrix. The comparison here illustrates
the consequences of omitting this interaction from the linear model.

### Conditional mean differences

We hold the second marker fixed at \\-1\\ or 1 and vary the first
marker. The solid curves are estimated from the training data. The
dashed line in each panel is the true mean difference.

``` r
grid <- expand.grid(first = seq(-1.8, 1.8, length.out = 101), second = c(-1, 1))
contrast <- function(fit) treatment.effects(fit, newx = as.matrix(grid))$delta
curves <- rbind(data.frame(grid, model = "Linear", effect = contrast(linear)),
                data.frame(grid, model = "Boosted trees", effect = contrast(boosted)))
ggplot(curves, aes(first, effect)) +
    geom_hline(yintercept = 0, colour = "grey70") +
    geom_line(aes(colour = model), linewidth = 0.9) +
    geom_line(data = grid, aes(y = 0.5 + 2*first*second), linetype = 2) +
    facet_wrap(~ second, labeller = label_both) +
    scale_colour_manual(values = c("Boosted trees" = "#0072B2", Linear = "#C54D00")) +
    labs(x = "First marker", y = "Mean difference", colour = NULL) +
    theme_bw() + theme(legend.position = "bottom")
```

![The true treatment effect decreases with the first marker when the
second equals minus one and increases when the second equals
one.](fitting_itrs_with_xgboost_files/figure-html/contrasts-1.png)

## Comparison in an independent randomized sample

Since the conditional means are known in this example, we can compare
the estimated differences with the true differences at the covariate
values in the evaluation sample. We also calculate the proportion of
patients for whom the fitted rule recommends the inferior treatment and
the mean loss in outcome relative to the optimal rule. A recommendation
error at \\x\\ costs \\\|\Delta(x)\|\\ units of the outcome.

``` r
performance <- function(fit) {
    difference <- treatment.effects(fit, newx = test$x)$delta
    rule <- predict(fit, test$x, type = "trt.group")
    wrong <- rule != as.integer(test$delta > 0)
    c(rmse = sqrt(mean((difference - test$delta)^2)),
      error = mean(wrong), loss = mean(abs(test$delta)*wrong))
}
round(rbind(linear = performance(linear), trees = performance(boosted)), 3)
```

    ##         rmse error  loss
    ## linear 1.933 0.298 0.408
    ## trees  0.623 0.082 0.020

In an application, only the outcome under the treatment received is
observed. We can use the known assignment probabilities in the
evaluation trial to estimate the gain in mean outcome under each rule
relative to assigning treatment 1 to all patients. We use a single
outcome regression estimated in the training sample for both
comparisons.

``` r
reg <- fit.nuisance(outcome, train$x, train$a, train$y)
rules <- list(treat.all = 1, linear = linear, trees = boosted)
comparison <- policy.compare(test$y, test$a, rules, reference = "treat.all",
                             newx = test$x, pi.x = 0.5, outcome.mean = reg)
comparison$comparisons
```

    ##     rule reference  estimate  std.error     lower     upper
    ## 1 linear treat.all 0.0000000         NA        NA        NA
    ## 2  trees treat.all 0.3845067 0.03389261 0.3085397 0.4604737
    ##   interval.unavailable
    ## 1    degenerate scores
    ## 2                 <NA>

Positive estimates favor the fitted rule. Here the linear rule
recommends treatment 1 to every evaluation patient. The contribution to
the estimated gain is then zero for every patient. The entry
`degenerate scores` indicates that the estimated variance is zero and a
normal interval is unavailable. To estimate the difference between the
two fitted rules directly, we can specify one as the comparator in
[`policy.value()`](https://jaredhuling.org/personalized/articles/treatment_rule_evaluation.html#value).

## Binary and count outcomes

For a binary outcome we estimate a risk difference. We define the event
as an improvement exceeding 3. With `augment.func = TRUE` and logistic
loss, the default [linear
correction](https://jaredhuling.org/personalized/articles/methods.html#logistic-augmented)
under weighting is \\c=(u_0+u_1-1)/2\\, where \\u_a\\ denotes the
estimated probability under treatment \\a\\. We replace \\Y\\ by \\Y-c\\
in the first derivative of the loss. The second derivative is unchanged.
The observation weights enter both derivatives and the validation
criterion.

``` r
set.seed(413)
event <- as.integer(train$y > 3)
binary <- fit.subgroup(train$x, event, train$a, propensity.func = assignment,
                       loss = "logistic", model = "xgboost", augment.func = TRUE,
                       params = params, nfold = 3, nrounds = 50,
                       early_stopping_rounds = 5, verbose = 0)
head(treatment.effects(binary, newx = test$x)$delta)
```

    ## [1]  0.13571795  0.21155245 -0.09614979 -0.33211178  0.04273462  0.02342957

For a count outcome, suppose the conditional log mean under treatment
\\a\\ is \\0.25+(2a-1)\tanh(x_1x_2)\\. The Poisson loss allows us to
estimate a difference in expected counts. With weighting and the [pilot
correction](https://jaredhuling.org/personalized/articles/methods.html#poisson-augmented),
a fitted score of \\f\\ corresponds to a mean difference of
\\\exp(f)-\exp(-f)\\.

``` r
log.mean <- 0.25 + (2*train$a - 1)*tanh(train$x[, 1]*train$x[, 2])
count <- rpois(length(log.mean), exp(log.mean))
poisson <- fit.subgroup(train$x, count, train$a, propensity.func = assignment,
                        loss = "poisson", model = "xgboost", augment.func = TRUE,
                        params = params, nfold = 3, nrounds = 50,
                        early_stopping_rounds = 5, verbose = 0)
head(treatment.effects(poisson, newx = test$x)$delta)
```

    ## [1]  1.24626599 -0.09603257 -0.51606544 -0.60051744 -0.24095685 -0.45350688

For both losses we re-estimate the outcome regression within each
training fold and use the original outcomes in the validation criterion.
No correction is required to transform the fitted score for a new
patient. With a [common
offset](https://jaredhuling.org/personalized/articles/efficiency_augmentation_personalized.html#choosing-an-augmentation-scale),
the transformation also depends on the estimated offset for that
patient.
