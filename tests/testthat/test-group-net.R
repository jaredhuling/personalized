test_that("the scalar group elastic net uses the requested penalty in fitting and refitting", {
    set.seed(285)
    x <- cbind(u = rnorm(120), z = rnorm(120))
    a <- rep(1:3, 40)
    y <- sin(x[, 1]) * a + rnorm(120)
    f <- fit.subgroup(x, y, a, model = "angle", penalty = "group_net", lambda = .02)
    g <- fit.subgroup(x, y, a, loss = "sq_loss_group_angle", alpha = .5, lambda = .02)
    expect_equal(f$benefit.scores, g$benefit.scores)
    expect_identical(f$call$alpha, .5)
    expect_equal(do.call(fit.subgroup, f$call)$benefit.scores, f$benefit.scores)
    expect_output(print(f), "Group elastic net penalty with alpha = 0.5")
    expect_identical(fit.subgroup(x, y, a, penalty = "group_net", nfolds = 3)$loss,
                     "sq_loss_angle")
    tab <- score.options(1:3, model = "angle", penalty = "group_net", alpha = .3)
    expect_setequal(tab$loss, c("squared", "logistic", "poisson"))
    expect_true(all(tab$formula & tab$alpha == .3))
    expect_equal(nrow(score.options(1:2, penalty = "group_net")), 0L)
    h <- fit.subgroup(x, y, a, score.formula = ~ splines::ns(u, 3) + z,
                      penalty = "group_net", alpha = .25, penalty.factor = c(1, 0),
                      lambda = .01, standardize = "group")
    expect_identical(h$model$alpha, .25)
    lin <- fit.subgroup(x, y > 1, a, loss = "logistic", alpha = .3, nfolds = 3)
    expect_identical(lin$loss, "logistic_loss_lasso")
    expect_equal(predict(h, x), predict(do.call(fit.subgroup, h$call), x))
})

test_that("a change of basis within a group preserves standardized contrasts", {
    set.seed(1467)
    n <- 144
    x <- cbind(a = rnorm(n), b = runif(n), c = rnorm(n), d = rnorm(n))
    z <- x
    z[, c(1, 3)] <- x[, c(1, 3)] %*% matrix(c(2, 1, -1, 3), 2) + 4
    a <- rep(1:3, 48)
    id <- rep(1:3, each = 48)
    for (loss in c("squared", "logistic", "poisson")) {
        eta <- (a - 2) * (x[, 1] + x[, 2])
        y <- switch(loss, squared = eta + rnorm(n), logistic = rbinom(n, 1, plogis(eta)),
                    poisson = rpois(n, exp(.4 * eta)))
        run <- function(x, y, labels = a) fit.subgroup(x, y, labels, loss = loss, model = "angle",
            penalty = "group_net", alpha = .4, standardize = "group", scale.groups = TRUE,
            group = c("u", "v", "u", "w"), penalty.factor = c(w = 1.3, u = .7, v = 0),
            foldid = id, nlambda = 4, thresh = 1e-9, reference.trt = 1)
        f <- run(x, y)
        g <- run(z, y, factor(a, levels = c(2, 3, 1)))
        expect_equal(unname(f$model$penalty.factor), c(.7, 0, 1.3))
        expect_lt(max(f$model$kkt), 1e-8)
        expect_equal(f$model$lambda, g$model$lambda, tolerance = 1e-7)
        expect_lt(max(abs(f$model$fit.preval - g$model$fit.preval)), 1e-6)
        expect_lt(max(abs(f$benefit.scores - g$benefit.scores)), 1e-6)
        b <- matrix(f$model$beta[, 1L], ncol = 2L)
        expect_true(all(b[c(2, 4, 5), ] == 0))
        expect_true(any(b[3L, ] != 0))
        y[id == 1] <- 0
        other <- run(x, y)
        expect_identical(f$model$fit.preval[id == 1, ], other$model$fit.preval[id == 1, ])
    }
})

test_that("size adjustment and group factors enter the block optimality equations", {
    set.seed(213)
    x <- matrix(rnorm(480), 120)
    a <- rep(1:4, 30)
    group <- c(1, 2, 1, 3)
    for (loss in c("squared", "logistic", "poisson")) {
        y <- switch(loss, squared = rnorm(120), logistic = rbinom(120, 1, .5), poisson = rpois(120, 2))
        f <- fit.subgroup(x, y, a, loss = loss, model = "angle", penalty = "group_net",
                          group = group, penalty.factor = c(.75, 0, 1.5), alpha = .4,
                          scale.groups = TRUE, lambda = .04, thresh = 1e-8)
        v <- f$vertices[a, ]
        z <- do.call(cbind, lapply(1:3, function(j) cbind(1, x) * v[, j]))
        b <- f$coefficients
        eta <- drop(z %*% b)
        mu <- switch(loss, squared = eta, logistic = plogis(eta), poisson = exp(eta))
        grad <- drop(crossprod(z, f$weights * (mu - y)))
        if (loss != "squared") grad <- grad + b
        grad <- grad / sum(f$weights)
        id <- rep(c(0, group), 3L)
        expect_lt(max(abs(grad[id %in% c(0, 2)])), 1e-7)
        for (j in c(1, 3)) {
            r <- id == j
            l <- .04 * if (j == 1) .75 else 1.5
            threshold <- l * .4 * sqrt(sum(group == j))
            g <- grad[r] + l * .6 * b[r]
            norm <- sqrt(sum(b[r]^2))
            if (norm == 0) expect_lte(sqrt(sum(g^2)), threshold + 1e-7)
            else expect_lt(max(abs(g + threshold * b[r] / norm)), 1e-7)
        }
    }
})

test_that("group controls reject incompatible dimensions, factors and rank", {
    x <- cbind(u = 1:60, z = (1:60)^2)
    fit <- function(...) fit.subgroup(x, sin(x[, 1]), rep(1:3, 20), loss = "sq_loss_group_angle",
                                      lambda = .01, ...)
    expect_error(fit(alpha = 0), "alpha")
    expect_error(fit(penalty.factor = c(1, -1)), "nonnegative")
    expect_error(fit(penalty.factor = c(1, 1), group = c(1, 1)), "per group")
    expect_error(fit(penalty.factor = c(u = 1, v = 1)), "labels")
    expect_error(fit(scale.groups = NA), "scale.groups")
    expect_error(fit(standardize = "group", score.formula = ~ u + I(z * 0)), "rank")
})
