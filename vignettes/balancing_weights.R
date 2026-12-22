## ----study--------------------------------------------------------------------
library(personalized)
set.seed(315)
n <- 360
x <- cbind(marker = runif(n, -1, 1), prior = rbinom(n, 1, 0.4))
z <- x[, "marker"]
b <- x[, "prior"]
odds <- cbind(1, exp(0.8*z - 0.4*b), exp(-0.6*z + 0.4*b))
a <- apply(odds, 1, function(p) sample(1:3, 1, prob = p))
table(a)
tapply(z, a, mean)
mean(z)


## ----constraints, eval=requireNamespace("optweight", quietly=TRUE) && requireNamespace("osqp", quietly=TRUE)----
w <- create.balancing.function("stable", target = ~ marker + prior,
                               balance = ~ I(marker^2) + marker:prior,
                               balance.tol = 0.05)
d <- covariate.balance(x, a, weights = w)
d$constraints$by.treatment[c("treatment", "variable", "target.mean",
                             "mean", "weighted.mean")]
d$constraints$pairwise[c("first", "second", "variable", "tol",
                         "achieved", "within.tol")]
d$weight.diagnostics[c("treatment", "n", "ess")]


## ----weight-comparison, eval=requireNamespace("optweight", quietly=TRUE) && requireNamespace("osqp", quietly=TRUE) && requireNamespace("WeightIt", quietly=TRUE)----
spec <- list(stable = w,
             entropy = create.balancing.function("ebal"),
             energy = create.balancing.function("energy", improved = TRUE),
             kernel = create.balancing.function("kernel", improved = TRUE))
checks <- lapply(spec, function(fun)
    covariate.balance(x, a, weights = fun,
                      formula = ~ marker * prior + I(marker^2),
                      energy = TRUE, kernel = TRUE))
summarize.balance <- function(obj) {
    c(max.smd = max(abs(obj$by.treatment$weighted.smd)),
      energy = max(obj$energy$by.treatment$weighted.distance),
      kernel = max(obj$kernel$by.treatment$weighted.distance),
      min.ess = min(obj$weight.diagnostics$ess))
}
round(t(vapply(checks, summarize.balance, numeric(4))), 5)


## ----score-fit, eval=requireNamespace("optweight", quietly=TRUE) && requireNamespace("osqp", quietly=TRUE)----
y <- 4 + b + z^2 + (a == 2)*(2*z - 0.4) -
    (a == 3)*(2*z + 0.4) + rnorm(n, sd = 0.5)
outcome <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                         cv.glmnet.args = list(nfolds = 3))
fit <- fit.subgroup(x, y, a, weights = w, augment.func = outcome,
                    loss = "squared", model = "angle", penalty = "group_lasso",
                    score.formula = ~ splines::ns(marker, 3) + prior, nfolds = 3)
s <- covariate.balance(fit, score = TRUE)
s$terms$by.treatment


## ----recommendation-groups, eval=requireNamespace("optweight", quietly=TRUE) && requireNamespace("osqp", quietly=TRUE)----
table(assigned = a, recommended = fit$recommended.trts)
groups <- covariate.balance(fit, subgroup = "recommended")
groups[["2"]]$by.treatment[c("treatment", "variable", "target.mean",
                              "weighted.mean", "weighted.smd")]


## ----balance-plot, fig.width=6.6, fig.height=2.65, fig.retina=2, fig.alt="After weighting the proportion with elevated blood pressure agrees with the target in both treatments. Differences in the product of age and elevated blood pressure remain in both groups."----
x.bp <- cbind(age = c(42, 45, 53, 64, 50, 55, 39, 51, 58, 63, 67, 70),
              elevated = c(0, 0, 0, 0, 1, 1, 0, 0, 1, 1, 1, 1))
a.bp <- rep(0:1, each = 6)
w.bp <- 1 / ave(a.bp, a.bp, x.bp[, "elevated"], FUN = length)
d.bp <- covariate.balance(x.bp, a.bp, w.bp, formula = ~ age * elevated)
plotBalance(d.bp)


## ----balance-moments----------------------------------------------------------
values <- c(-2, -1, 1, 2)
z <- cbind(x = c(rep(values, c(5, 45, 45, 5)), rep(values, c(30, 20, 20, 30))))
a <- rep(0:1, each = 100)
moments <- ~ x + I(x^2)
covariate.balance(z, a, formula = moments)$pairwise


## ----balance-path, eval=requireNamespace("optweight", quietly=TRUE) && requireNamespace("osqp", quietly=TRUE)----
compare.balance <- function(delta) {
    w <- create.balancing.function("stable", formula = moments,
                                   tol = c(0, delta))
    covariate.balance(z, a, weights = w, formula = moments)
}
delta <- seq(0, 0.55, by = 0.025)
path <- setNames(lapply(delta, compare.balance), delta)


## ----balance-figure, eval=requireNamespace("optweight", quietly=TRUE) && requireNamespace("osqp", quietly=TRUE), fig.width=6.5, fig.height=3.5, fig.retina=2, fig.alt="With exact balance of the first two moments, the effective sample sizes are about 59 and 79. Both approach 100 as the permitted difference increases."----
plotBalance(path, type = "tradeoff", connect = TRUE)


## ----balance-between-means, eval=requireNamespace("optweight", quietly=TRUE) && requireNamespace("osqp", quietly=TRUE)----
w <- create.balancing.function("stable", target = ~ x, balance = ~ I(x^2))
d <- covariate.balance(z, a, weights = w, formula = moments)
d$by.treatment[d$by.treatment$variable == "I(x^2)",
               c("treatment", "target.mean", "mean", "weighted.mean")]
d$weight.diagnostics[, c("treatment", "ess")]


## ----balance-check-bounds, eval=requireNamespace("optweight", quietly=TRUE) && requireNamespace("osqp", quietly=TRUE), fig.width=6.8, fig.height=2.3, fig.retina=2, fig.alt="Both treatment means of X agree with the target. The standardized difference in the means of squared X falls from 1.05 to the specified bound of 0.05."----
w <- create.balancing.function("stable", target = ~ x,
                               balance = ~ I(x^2), balance.tol = 0.05)
d <- covariate.balance(z, a, weights = w)
d$constraints$pairwise[, c("variable", "tol", "achieved", "within.tol")]
plotBalance(d, type = "constraints")


## ----discrete-----------------------------------------------------------------
set.seed(591)
x.obs <- cbind(x = sample(-1:1, 1500, replace = TRUE, prob = c(.5, .3, .2)))
z <- x.obs[, 1]
a.obs <- rbinom(length(z), 1, 0.5 + 0.2 * z)
y.obs <- 5 - z + a.obs * (1 + 2*z) + rnorm(length(z))

balance <- function(x, trt) {
    1 / ave(rep(1, nrow(x)), x[, 1], trt, FUN = sum)
}

outcome.model <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                               cv.glmnet.args = list(nfolds = 3))


## ----balancing-fit------------------------------------------------------------
design <- function(x, trt) {
    n.x <- ave(rep(1, nrow(x)), x[, 1], FUN = sum)
    list(weights = balance(x, trt), target.weights = 1 / n.x)
}
set.seed(593)
weighted.fit <- fit.subgroup(x.obs, y.obs, a.obs, weights = design,
                             augment.func = outcome.model, nfolds = 3)
bal <- covariate.balance(weighted.fit)
bal$by.treatment
bal$pairwise


## ----balancing-subgroup-------------------------------------------------------
by.group <- covariate.balance(weighted.fit, subgroup = "recommended")
by.group[["1"]]$by.treatment
