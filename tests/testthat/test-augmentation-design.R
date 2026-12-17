test_that("the selected logistic or Poisson lasso retains its sparsity penalty", {
    set.seed(571)
    n <- 120
    x <- matrix(rnorm(n * 6), n)
    trt <- rep(0:1, 60)
    p <- function(x, trt) plogis(.3 * x[, 1] - .6)
    u <- function(x, y) cbind("1" = plogis(.3 + x[, 2]), "0" = plogis(x[, 1]))
    for (fam in c("logistic", "poisson")) for (method in c("weighting", "a_learning")) {
        y <- if (fam == "logistic") rbinom(n, 1, .3) else rpois(n, 1.1)
        loss <- paste0(fam, "_loss_lasso")
        f <- fit.subgroup(x, y, trt, p, loss, method, augment.func = u, correction = "zero",
                          lambda = .03, alpha = .8, ridge = 2, standardize = FALSE)
        expect_identical(f$loss, loss)
        expect_s3_class(f$model, "corrected_lasso")
        expect_null(f$augmentation)
        mu0 <- if (fam == "logistic") .5 else 1
        r <- p(x, trt)
        adj <- (1 - r) * u(x, y)[, "1"] + r * u(x, y)[, "0"] - mu0
        expect_equal(f$linear.correction, adj)
        m <- if (method == "a_learning") trt - r else 2 * trt - 1
        w <- if (method == "a_learning") rep(1, n) else f$weights
        z <- cbind(1, x) * m
        b <- f$coefficients
        v <- drop(z %*% b)
        mu <- if (fam == "logistic") plogis(v) else exp(v)
        g <- drop(crossprod(z, w * (mu - y + adj)) + 2 * b) / sum(w)
        g[-1] <- g[-1] + .03 * .2 * b[-1]
        expect_lt(abs(g[1]), 1.1e-7)
        expect_lt(max(abs(g[-1] - pmin(.024, pmax(-.024, g[-1])))), 1.1e-7)
        active <- which(b != 0 & seq_along(b) != 1L)
        expect_true(all(abs(g[active] + .024 * sign(b[active])) < 1.1e-7))
        large <- fit.subgroup(x, y, trt, p, loss, method, augment.func = u, lambda = 10)
        expect_true(all(large$coefficients[-1] == 0))
        expect_output(summary(large), "0 of 6")
    }
})

test_that("corrected lasso and angle tuning refit the outcome learner", {
    set.seed(572)
    x <- cbind(x = rnorm(180), z = rnorm(180))
    y <- rbinom(180, 1, .5)
    folds <- rep(1:3, each = 60)
    learner <- function(x, y, trt) {
        u <- tapply(y, trt, mean)
        function(newx) matrix(u, nrow(newx), length(u), byrow = TRUE,
                              dimnames = list(NULL, names(u)))
    }
    aug <- create.augmentation.function("binomial", scale = "arm.means", learner = learner,
                                         foldid.crossfit = rep(1:5, each = 6, length.out = 180))
    for (k in 2:3) for (loss in c("logistic_loss_lasso", if (k > 2) "logistic_loss_angle")) {
        a <- factor(rep(1:k, length.out = 180))
        fit <- function(y) fit.subgroup(x, y, a, loss = loss, augment.func = aug,
            foldid = folds, nlambda = 4, reference.trt = "2")
        f <- fit(y)
        yy <- y
        yy[folds == 1] <- 1 - yy[folds == 1]
        g <- fit(yy)
        expect_identical(f$model$fit.preval[folds == 1, ], g$model$fit.preval[folds == 1, ])
        expect_equal(f$model$fold.lambda[1, ], g$model$fold.lambda[1, ])
        expect_equal(f$model$foldid, folds)
        eta <- f$model$fit.preval
        expect_equal(f$model$cvm, colMeans(log1p(exp(eta)) - y * eta))
        expect_true(all(is.finite(treatment.effects(f, x)$delta)))
        expect_equal(NCOL(f$benefit.scores), k - 1L)
        if (k == 3L && endsWith(loss, "_lasso"))
            expect_equal(rownames(f$contrast.coefficients), c("(Intercept)", "x", "z"))
        expect_output(summary(f), "coefficients")
    }
})

test_that("automatic augmentation follows the loss and leaves offsets available", {
    set.seed(573)
    x <- matrix(rnorm(540), 180)
    a <- rep(0:1, 90)
    y <- rbinom(180, 1, .45)
    f <- fit.subgroup(x, y, a, loss = "logistic_loss_lasso", augment.func = TRUE,
                      lambda = .01, keep.nuisance = TRUE)
    expect_identical(f$correction, "pilot")
    expect_equal(f$linear.correction, rowMeans(predict(f$nuisance$outcome)) - .5)
    expect_null(f$augmentation)
    expect_true(all(is.finite(treatment.effects(f, x)$delta)))
    h <- create.augmentation.function("binomial", nfolds.crossfit = 3,
                                      cv.glmnet.args = list(nfolds = 3))
    g <- fit.subgroup(x, y, a, loss = "logistic_loss_lasso", augment.func = h, nfolds = 3)
    expect_null(g$linear.correction)
    expect_equal(g$augmentation, rowMeans(predict(g$nuisance$outcome, type = "link")))
    g <- fit.subgroup(x, y, a, loss = "logistic_loss_lasso", augment.func = h,
                      correction = "pilot", lambda = .05)
    expect_equal(g$linear.correction, rowMeans(predict(g$nuisance$outcome)) - .5)
    q <- fit.subgroup(x, y, a, loss = "sq_loss_lasso", augment.func = TRUE, nfolds = 3)
    expect_equal(q$augmentation, rowMeans(predict(q$nuisance$outcome)))
    expect_null(q$linear.correction)
    expect_error(fit.subgroup(x, y, a, correction = "pilot"), "linear correction")
    expect_error(fit.subgroup(x, y, a, loss = "logistic_loss_gam", correction = "zero"),
                 "linear correction")
    expect_error(fit.subgroup(x, y, a, loss = "logistic_loss_lasso", weights = rep(1, 180),
                              augment.func = TRUE, correction = "zero"), "assignment")
})

test_that("count outcomes use the shifted geometric mean with three arms", {
    set.seed(574)
    x <- matrix(rnorm(360), 120)
    a <- rep(1:3, 40)
    y <- rpois(120, 1.4)
    u <- function(x, y) cbind("3" = .8, "1" = exp(.4 * x[, 1]), "2" = .4)
    f <- fit.subgroup(x, y, a, loss = "poisson_loss_angle", augment.func = u, lambda = 1)
    expect_lt(max(abs(rowSums(log(u(x, y) - f$linear.correction)))), 1e-10)
    eta <- cbind(1, x) %*% f$arm.coefficients
    expect_equal(as.numeric(treatment.effects(f)$delta), as.numeric(exp(eta[, -1]) - exp(eta[, 1])))
    expect_equal(f$loss, "poisson_loss_angle")
    expect_equal(f$correction, "pilot")
})

test_that("XGBoost consumes corrected responses with zero offset", {
    set.seed(575)
    x <- matrix(rnorm(270), 90)
    a <- rep(0:1, 45)
    arm <- function(x, y) {
        sizes <<- c(sizes, nrow(x))
        cbind("0" = plogis(x[, 1]), "1" = .2)
    }
    for (family in c("logistic", "poisson")) {
        y <- if (family == "logistic") rbinom(90, 1, .3) else rpois(90, .7)
        loss <- paste0(family, "_loss_xgboost")
        sizes <- integer()
        f <- fit.subgroup(x, y, a, loss = loss, augment.func = arm, nrounds = 4,
                          nfold = 3, early_stopping_rounds = 2,
                          params = list(nthread = 1, max_depth = 1, eta = .1))
        expect_equal(f$loss, loss)
        expect_equal(length(f$linear.correction), 90L)
        expect_equal(sizes, c(90L, 60L, 60L, 60L))
        expect_true(all(is.finite(treatment.effects(f)$delta)))
        expect_null(f$augmentation)
        expect_true(all(is.finite(f$evaluation.log$test_benefit_mean)))
    }
})

test_that("a zero slope penalty reproduces the fixed ridge specification", {
    set.seed(576)
    x <- matrix(rnorm(480), 120)
    a <- rep(0:1, 60)
    u <- function(x, y) cbind("0" = plogis(x[, 1]), "1" = plogis(x[, 2]))
    for (family in c("logistic", "poisson")) {
        y <- if (family == "logistic") rbinom(120, 1, .4) else rpois(120, .7)
        old <- fit.subgroup(x, y, a, loss = paste0(family, "_loss_augmented"),
                            augment.func = u, lambda = 3)
        fit <- fit.subgroup(x, y, a, loss = paste0(family, "_loss_lasso"),
                            augment.func = u, lambda = 0, ridge = 3, standardize = FALSE)
        expect_equal(fit$benefit.scores, old$benefit.scores)
        expect_equal(treatment.effects(fit), treatment.effects(old))
        expect_lt(fit$model$kkt, 1e-7)
    }
})
