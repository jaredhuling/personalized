## ----sim_data_1, message = FALSE----------------------------------------------
library(personalized)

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


## -----------------------------------------------------------------------------
prop.func <- create.propensity.function(crossfit = TRUE,
                                        nfolds.crossfit = 4,
                                        cv.glmnet.args = list(nfolds = 3))


## ----overlap, fig.alt="Estimated treatment probabilities by treatment received in the observational sample."----
check.overlap(x, trt, prop.func)


## -----------------------------------------------------------------------------
subgrp.model <- fit.subgroup(x = x, y = y,
                             trt = trt,
                             propensity.func = prop.func,
                             loss = "squared", model = "linear", penalty = "lasso",
                             nfolds = 3)

subgrp.model$weight.diagnostics


## -----------------------------------------------------------------------------
aug.func <- create.augmentation.function(family = "gaussian",
                                         crossfit = TRUE,
                                         nfolds.crossfit = 4,
                                         cv.glmnet.args = list(type.measure = "mae", nfolds = 3))


## -----------------------------------------------------------------------------
subgrp.model.aug <- fit.subgroup(x = x, y = y,
                             trt = trt,
                             propensity.func = prop.func,
                             augment.func = aug.func,
                             loss = "squared", model = "linear", penalty = "lasso",
                             nfolds = 3)


## ----fitted-differences-------------------------------------------------------
head(round(cbind(truth = 2*delta,
                 unaugmented = treatment.effects(subgrp.model)$delta,
                 augmented = treatment.effects(subgrp.model.aug)$delta), 2))


## ----binary-offset------------------------------------------------------------
set.seed(101)
event <- as.integer(y > 0)
g <- create.augmentation.function("binomial", nfolds.crossfit = 3,
                                   cv.glmnet.args = list(nfolds = 3))
binary.fit <- fit.subgroup(x, event, trt, propensity.func = prop.func,
                           loss = "logistic_loss_lasso", augment.func = g, nfolds = 3)
head(treatment.effects(binary.fit)$delta)


## ----linear-logistic----------------------------------------------------------
set.seed(317)
adjusted <- fit.subgroup(x, event, trt, propensity.func = prop.func,
                         loss = "logistic_loss_lasso", augment.func = TRUE,
                         nfolds = 3, nlambda = 12)
u <- predict(adjusted$nuisance$outcome)
head(cbind(u, correction = adjusted$linear.correction,
           risk.difference = treatment.effects(adjusted)$delta))


## ----linear-poisson-----------------------------------------------------------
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
head(treatment.effects(count.fit, newx = x[1:6, ])$delta)


## ----new-patients-------------------------------------------------------------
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


## ----verify-risk-differences, include=FALSE-----------------------------------
stopifnot(isTRUE(all.equal(as.numeric(rd),
    as.numeric(plogis(g.new + f) - plogis(g.new - f)))))


## ----training-predictions-----------------------------------------------------
head(cbind(fold = outcome$foldid,
           omitted = predict(outcome)[, "1"],
           full = predict(outcome, x)[, "1"]))


## ----flexible-nuisance--------------------------------------------------------
set.seed(521)
folds <- sample(rep(1:3, length.out = nrow(x)))
gam.outcome <- create.augmentation.function("binomial", learner = "gam",
    learner.args = list(k = 4, linear = 1:2), scale = "arm.means", foldid.crossfit = folds)
gam.fit <- fit.nuisance(gam.outcome, x, trt, event)
head(predict(gam.fit))


## ----tree-nuisance------------------------------------------------------------
tree.outcome <- create.augmentation.function("binomial", learner = "xgboost",
    learner.args = list(nrounds = c(20, 40, 60), nfolds = 3, max_depth = 2),
    scale = "arm.means", foldid.crossfit = folds)
tree.fit <- fit.nuisance(tree.outcome, x, trt, event)
tree.fit$tuning$folds[[1]]
tree.fit$tuning$full


## ----new-tree-predictions-----------------------------------------------------
round(cbind(gam = predict(gam.fit, newx)[, "1"],
            trees = predict(tree.fit, newx)[, "1"]), 3)


## ----custom-outcome-----------------------------------------------------------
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


## ----rule-predictions---------------------------------------------------------
set.seed(919)
cv <- crossfit.subgroup(binary.fit, foldid = fold)
head(data.frame(fold = cv$foldid, risk.difference = cv$delta,
                treatment = cv$recommended.trts))
