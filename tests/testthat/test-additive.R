test_that("the treatment main effect and centered smooths are separately identified", {
    set.seed(610)
    n <- 168
    a <- rep(0:1, n / 2)
    x <- cbind(u = runif(n), b = rbinom(n, 1, .5), z = sample(1:5, n, TRUE), constant = 2)
    y <- x[, 1] + (2 * a - 1) * (cos(5 * x[, 1]) + x[, 2]) + rnorm(n)
    for (method in c("weighting", "a_learning")) {
        f <- fit.subgroup(x, y, a, function(x, trt) .4, method = method, model = "gam",
                          k = 6, method.gam = "REML", augment.func = function(x, y) x[, 1])
        design <- model.matrix(f$model)
        expect_equal(qr(design)$rank, ncol(design))
        expect_equal(ncol(design), 1L + 1L + 5L + 4L)
        terms <- predict(f, x, type = "terms")
        expect_identical(colnames(terms), c("(Intercept)", colnames(x)))
        expect_lt(max(abs(colMeans(terms[, -1]))), 1e-8)
        expect_true(all(terms[, "constant"] == 0))
        expect_equal(rowSums(terms), as.numeric(f$benefit.scores), tolerance = 1e-8)
        d <- if (method == "weighting") 2 * a - 1 else a - .4
        expect_equal(as.numeric(fitted(f$model)), x[, 1] + d * rowSums(terms), tolerance = 1e-7)
        one <- predict(f, x[3, , drop = FALSE], type = "terms")
        expect_equal(one, terms[3, , drop = FALSE], tolerance = 1e-8)
    }
})

test_that("additive scores use shared penalties and sum to zero across treatments", {
    set.seed(709)
    a <- rep(1:3, 60)
    x <- cbind(u = rnorm(180), b = rbinom(180, 1, .5), z = sample(1:5, 180, TRUE))
    y <- (a - 2) * (sin(2 * x[, 1]) + x[, 2]) + rnorm(180)
    f <- fit.subgroup(x, y, a, loss = "squared", model = "gam", select = "all", k = 5)
    expect_identical(f$loss, "sq_loss_gam")
    expect_identical(f$model$method, "REML")
    expect_length(f$model$sp, 5L)
    # One penalty for b and two for each smooth, shared across coordinates.
    sp <- unname(f$model$full.sp)
    expect_equal(sp, unname(f$model$sp)[c(1, 2, 3, 2, 3, 4, 5, 4, 5)])
    b <- predict(f, x)
    terms <- predict(f, x, type = "terms")
    expect_identical(dimnames(terms)[[3L]], colnames(b))
    expect_lt(max(abs(colMeans(terms[, -1, ]))), 1e-8)
    expect_lt(max(abs(apply(terms, c(1, 3), sum) - b)), 1e-8)
    expect_equal(predict(f, x[2, , drop = FALSE], type = "terms"),
                 terms[2, , , drop = FALSE], tolerance = 1e-8)
    arm <- cbind(0, b) - rowSums(b) / 3
    expect_equal(as.numeric(fitted(f$model)), arm[cbind(seq_along(a), a)], tolerance = 1e-7)
    expect_equal(as.numeric(f$recommended.trts), as.numeric(max.col(arm)))
    expect_equal(predict(do.call(fit.subgroup, f$call), x), b)
    g <- fit.subgroup(x, y, a, loss = "sq_loss_gam", select = "all", k = 5, reference.trt = 2)
    expect_lt(max(abs(g$benefit.scores - (arm[, c(1, 3)] - arm[, 2]))), 1e-7)
    expect_identical(as.vector(g$recommended.trts), as.vector(f$recommended.trts))
})

test_that("a rotation preserves the fitted rule at fixed smoothing parameters", {
    set.seed(92)
    x <- cbind(z = rnorm(160), b = rbinom(160, 1, .5))
    y <- 2 * x[, 1] + rnorm(160)
    a <- rep(1:4, 40)
    v <- simplex_vertices(4)
    rotation <- qr.Q(qr(matrix(rnorm(9), 3)))
    fit <- function(u) fit_additive(x, y, 1 + x[, 2], "gaussian", u[a, ],
        list(k = 5, select = "all", sp = c(.1, .5, 1)), vertices = u, reference = 3L)
    f <- fit(v)
    g <- fit(v %*% rotation)
    z <- cbind(z = c(-2, 0, 1), b = c(1, 0, 1))
    expect_equal(f$predict(z, terms = TRUE), g$predict(z, terms = TRUE), tolerance = 1e-7)
    # Compare to the weighted normal equations with separate penalties.
    X <- model.matrix(f$model)
    H <- crossprod(X, (1 + x[, 2]) * X)
    for (sm in f$model$smooth) {
        idx <- sm$first.para:sm$last.para
        pen <- if (sm$term == "z3") .1 * diag(3) else .5 * sm$S[[1]] + sm$S[[2]]
        H[idx, idx] <- H[idx, idx] + pen
    }
    beta <- solve(H, crossprod(X, (1 + x[, 2]) * y))
    expect_equal(as.numeric(coef(f$model)), as.numeric(beta), tolerance = 1e-7)
})

test_that("link offsets enter the treatment means and cancel in score contrasts", {
    set.seed(91)
    a <- rep(1:3, 50)
    x <- cbind(u = rnorm(150), z = rbinom(150, 1, .5))
    off <- x[, 1] / 4
    for (loss in c("logistic", "poisson")) {
        y <- if (loss == "logistic") rbinom(150, 1, .5) else rpois(150, 2)
        f <- fit.subgroup(x, y, a, loss = loss, model = "gam", k = 5, select = TRUE,
                          reference.trt = 2, augment.func = function(x, y) x[, 1] / 4)
        b <- predict(f, x)
        eta <- cbind(b[, 1], 0, b[, 2]) - rowSums(b) / 3 + off
        expect_lt(max(abs(f$model$linear.predictors - eta[cbind(seq_along(a), a)])), 1e-6)
        mu <- if (loss == "logistic") plogis(eta) else exp(eta)
        delta <- mu[, c(1, 3)] - mu[, 2]
        expect_lt(max(abs(treatment.effects(f)$delta - delta)), 1e-7)
        expect_lt(max(abs(treatment.effects(f, x, offset = off)$delta - delta)), 1e-7)
    }
})

test_that("cross-fitting estimates centering and balancing weights in each training sample", {
    set.seed(347)
    x <- cbind(u = runif(144), z = rbinom(144, 1, .5))
    a <- rep(1:3, 48)
    y <- (a - 2) * sin(7 * x[, 1]) + rnorm(144)
    id <- rep(1:3, each = 48)
    weight <- function(x, trt) 1 + x[, 1]
    fit <- function(y) fit.subgroup(x, y, a, weights = weight, model = "gam", k = 5,
                                    select = "all", sp = c(1, 1, 1))
    cv <- crossfit.subgroup(fit(y), foldid = id)
    expect_null(cv$propensity)
    test <- id == 2
    full <- fit.subgroup(x[!test, ], y[!test], a[!test], weights = weight,
                         model = "gam", k = 5, select = "all", sp = c(1, 1, 1))
    b <- predict(full, x[test, ])
    expect_lt(max(abs(cv$benefit.scores[test, ] - b)), 1e-8)
    y[test] <- 100
    cv2 <- crossfit.subgroup(fit(y), foldid = id)
    expect_equal(cv$benefit.scores[test, ], cv2$benefit.scores[test, ])
})

test_that("GAM controls respect the design and available sample size", {
    x <- matrix(1:90, 30)
    y <- sin(x[, 1])
    a <- rep(1:3, 10)
    expect_error(fit.subgroup(x, y, a, model = "gam"), "Reduce k")
    expect_error(fit.subgroup(x, y, a, model = "gam", k = 2L), "at least 3")
    expect_error(fit.subgroup(x, y, a, model = "gam", method = "a_learning"), "two treatments")
    expect_error(fit.subgroup(x, y, a, loss = "sq_loss_lasso_gam"), "multiple treatments")
    expect_error(fit.subgroup(x, y, a, model = "gam", k = 4, paraPen = list()), "paraPen")
    expect_error(fit.subgroup(x, y, a, model = "gam", k = 4, sp = 1), "3 shared")
    expect_equal(nrow(score.options(a, model = "gam", correction = "pilot")), 0L)
})

test_that("the additive model reuses training smooths and nuisance models for new patients", {
    set.seed(141)
    x <- cbind(u = runif(180), z = rnorm(180))
    a <- factor(rep(letters[1:3], 60), levels = c("b", "c", "a"))
    y <- rpois(180, 2)
    outcome <- create.augmentation.function("poisson", nfolds.crossfit = 3,
                                              cv.glmnet.args = list(nfolds = 3))
    f <- fit.subgroup(x, y, a, model = "gam", loss = "poisson", k = 5,
                      augment.func = outcome, reference.trt = "a")
    z <- cbind(u = c(.2, .4), z = c(-.3, .5))
    p <- predict(f, z)
    expect_identical(colnames(p), c("b-vs-a", "c-vs-a"))
    offset <- rowMeans(predict(f$nuisance$outcome, z, type = "link"))
    ref <- exp(offset - rowSums(p) / 3)
    expect_lt(max(abs(treatment.effects(f, z)$delta - ref * (exp(p) - 1))), 1e-7)
    expect_equal(predict(unserialize(serialize(f, NULL)), z), p)
    expect_equal(predict(f, z[1, , drop = FALSE])[1, ], p[1, ], tolerance = 1e-7)
})
