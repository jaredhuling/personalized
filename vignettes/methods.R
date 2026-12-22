## ----setup, include=FALSE-----------------------------------------------------
library(personalized)




## ----logistic-options---------------------------------------------------------
fits <- score.options(n.trts = 3, loss = "logistic")
fits[c("model", "penalty", "id", "alpha")]


## ----group-options------------------------------------------------------------
fits <- score.options(n.trts = 3, loss = "squared", penalty = "group_lasso")
fits[c("model", "id")]


## ----joint-balance------------------------------------------------------------
z <- cbind(x1 = c(-1, 1, -1, 1), x2 = c(-1, 1, 1, -1))
a <- c(0, 0, 1, 1)
covariate.balance(z, a, formula = ~ x1 * x2)$pairwise
covariate.balance(z, a, energy = TRUE)$energy$pairwise


## ----score-example------------------------------------------------------------
c(weighting = treat.effects(1.5, "sq_loss_lasso", "weighting")$delta,
  a_learning = treat.effects(3, "sq_loss_lasso", "a_learning")$delta)


## ----risk-example-------------------------------------------------------------
treat.effects(c(1, 1), "logistic_loss_lasso", offset = c(0, -3))$delta


## ----fit-example--------------------------------------------------------------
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
                                method = "weighting", loss = "sq_loss_lasso"))
profiles <- cbind(x = -1:1)
est <- data.frame(x = profiles[, 1],
                  score = predict(fit, profiles),
                  delta = treatment.effects(fit, newx = profiles)$delta,
                  rule = predict(fit, profiles, type = "trt.group"))
round(est, 2)


## ----simplex-example----------------------------------------------------------
mu <- c(4, 7, 10)
V <- rbind(c(1, 0), c(-1/2, sqrt(3)/2), c(-1/2, -sqrt(3)/2))
G <- crossprod(V, mu)
F <- qr.solve(V, mu - mean(mu))
scores <- cbind(multivariate = drop(2/3 * V %*% G), scalar = drop(V %*% F))
round(scores, 3)
stopifnot(max(abs(scores - (mu - mean(mu)))) < 1e-12)


## ----subgroup-example---------------------------------------------------------
set.seed(74)
test <- trial(3000)
score <- predict(fit, test$x)
rule <- predict(fit, test$x, type = "trt.group")
eff <- subgroup.effects(score, test$y, test$a, pi.x = 0.5,
                        cutpoint = fit$threshold)
round(eff$avg.outcomes, 2)
round(unname(eff$subgroup.effects), 2)
round(eff$overall.subgroup.effect, 2)
