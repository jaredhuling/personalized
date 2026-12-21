test_that("group penalties satisfy the block optimality conditions across treatments", {
    set.seed(248)
    x <- matrix(rnorm(480), 120)
    a <- rep(1:4, 30)
    w <- runif(120)
    w[1:4] <- 0
    group <- c("A", "B", "A", "C")
    offset <- function(x, y) x[, 2L] / 5
    for (family in c("sq", "logistic", "poisson")) {
        y <- switch(family, sq = rnorm(120), logistic = rbinom(120, 1, .5), poisson = rpois(120, 2))
        loss <- paste0(family, "_loss_group_angle")
        f <- fit.subgroup(x, y, a, weights = w, loss = loss, group = group, augment.func = offset,
                          lambda = .02, thresh = 1e-8)
        v <- f$vertices[a, ]
        z <- do.call(cbind, lapply(1:3, function(j) cbind(1, x) * v[, j]))
        b <- f$coefficients
        eta <- drop(z %*% b) + offset(x, y)
        mu <- switch(family, sq = eta, logistic = plogis(eta), poisson = exp(eta))
        gradient <- drop(crossprod(z, f$weights * (mu - y)))
        if (family != "sq") gradient <- gradient + b
        gradient <- gradient / sum(f$weights)
        labels <- rep(c("", group), 3)
        expect_lt(max(abs(gradient[labels == ""])), 2e-8)
        for (g in unique(group)) {
            j <- labels == g
            norm <- sqrt(sum(b[j]^2))
            if (norm == 0) expect_lte(sqrt(sum(gradient[j]^2)), .02 + 2e-8)
            else expect_lt(max(abs(gradient[j] + .02 * b[j] / norm)), 2e-8)
        }
        h <- fit.subgroup(x, y, factor(a, levels = c(4, 2, 1, 3)), weights = w, loss = loss,
                          group = group, augment.func = offset, lambda = .02, thresh = 1e-8)
        expect_equal(f$arm.coefficients, h$arm.coefficients[, as.character(1:4)], tolerance = 1e-6)
        expect_equal(as.character(h$recommended.trts), as.character(f$recommended.trts))
    }
})

test_that("canonical group fits reduce to corrected ridge and refit corrections during tuning", {
    set.seed(154)
    n <- 120L
    x <- cbind(u = rnorm(n), z = rnorm(n))
    a <- rep(1:3, 40)
    id <- rep(1:4, each = 30)
    for (family in c("logistic", "poisson")) {
        y <- if (family == "logistic") rbinom(n, 1, .5) else rpois(n, 2)
        loss <- paste0(family, "_loss_group_angle")
        means <- function(x, y, trt) {
            u <- tapply(y, trt, mean)
            matrix(rep(u, each = nrow(x)), nrow(x), dimnames = list(NULL, names(u)))
        }
        fit <- function(y, ...) fit.subgroup(x, y, a, loss = loss, augment.func = means, ...)
        ridge <- fit.subgroup(x, y, a, loss = paste0(family, "_loss_angle"),
                              augment.func = means, lambda = 2)
        f <- fit(y, lambda = 0, ridge = 2, thresh = 1e-9)
        expect_equal(f$arm.coefficients, ridge$arm.coefficients, tolerance = 1e-6)
        expect_equal(f$individual.trt.effects$delta, ridge$individual.trt.effects$delta, tolerance = 1e-6)
        expect_identical(f$correction, "pilot")
        f <- fit(y, foldid = id, nlambda = 4)
        expect_true(all(f$model$kkt <= 1e-7))
        expect_true(all(matrix(f$model$beta[, 1], ncol = 2)[-1, ] == 0))
        pred <- f$model$fit.preval
        loss.val <- if (family == "logistic") log1p(exp(pred)) else exp(pred)
        expect_equal(f$model$cvm, colMeans(loss.val - y * pred))
        y[id == 2] <- 0
        other <- fit(y, foldid = id, nlambda = 4)
        expect_identical(pred[id == 2, ], other$model$fit.preval[id == 2, ])
        expect_identical(f$model$fold.lambda[2, ], other$model$fold.lambda[2, ])
        expect_error(fit(y, ridge = 0), "positive ridge")
        expect_error(fit(y, lambda = .001, maxit = 1L, thresh = 1e-12), "did not converge")
    }
})

test_that("spline groups use the training knots and original columns for nuisance models", {
    set.seed(334)
    n <- 120L
    a <- rep(1:3, 40)
    x <- cbind(u = runif(n), z = rnorm(n), other = rnorm(n))
    id <- rep(1:4, each = 30)
    test <- id == 1
    x[test, 1L] <- x[test, 1L] + 1
    y <- as.integer((a - 2) * sin(5 * x[, 1L]) + rnorm(n) > 0)
    formula <- ~ splines::ns(u, df = 3) * z
    offset <- function(x, y, newx = NULL) {
        stopifnot(identical(colnames(x), c("u", "z", "other")))
        if (!is.null(newx)) x <- newx
        x[, "other"] / 4
    }
    f <- fit.subgroup(x, y, a, loss = "logistic_loss_group_angle", score.formula = formula,
                      augment.func = offset, lambda = c(.03, .01), standardize = TRUE, foldid = id)
    expect_identical(as.integer(table(f$model$groups)), c(3L, 3L, 1L))
    expect_identical(f$call$x, x)
    expect_equal(as.numeric(predict(f, x[1, , drop = FALSE])), as.numeric(f$benefit.scores[1, ]))
    expect_equal(predict(unserialize(serialize(f, NULL)), x), f$benefit.scores)
    basis <- splines::ns(x[!test, 1L], df = 3)
    design <- function(b, z) cbind(b, z, b * z)
    z <- design(basis, x[!test, 2L])
    newz <- design(predict(basis, x[test, 1L]), x[test, 2L])
    train.offset <- function(x, y) offset(f$call$x[!test, , drop = FALSE], y)
    h <- fit.subgroup(z, y[!test], a[!test], loss = f$loss, lambda = .01, standardize = TRUE,
                      group = c(1, 1, 1, 2, 3, 3, 3), augment.func = train.offset)
    expected <- cbind(1, newz) %*% h$arm.coefficients
    observed <- expected[cbind(seq_len(sum(test)), a[test])] + x[test, "other"] / 4
    expect_equal(unname(f$model$fit.preval[test, 2L]), unname(observed), tolerance = 1e-6)
    cv <- crossfit.subgroup(f, foldid = id)
    expect_true(all(is.finite(cv$benefit.scores)))
    expect_error(fit.subgroup(x, y, a, loss = f$loss, group = 1:2, lambda = .1), "group label")
    expect_error(fit.subgroup(x, y, a, loss = f$loss, score.formula = y ~ z, lambda = .1), "one-sided")
    expect_error(fit.subgroup(x, y, a, loss = f$loss, score.formula = ~ u + y, lambda = .1),
                 "Unsupported")
    expect_error(fit.subgroup(x, y, a, loss = "logistic_loss_angle", score.formula = formula),
                 "group angle")
})
