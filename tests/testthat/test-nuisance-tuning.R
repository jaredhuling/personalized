test_that("additive nuisance models allow prespecified linear terms", {
    set.seed(517)
    x <- cbind("log age" = rnorm(120), z = rnorm(120))
    a <- rep(0:1, 60)
    y <- 2 * x[, 1] + x[, 2]^2 + rnorm(120)
    f <- function(linear) create.augmentation.function("gaussian", FALSE, learner = "gam",
                                                         learner.args = list(linear = linear))
    m <- fit.nuisance(f("log age"), x, a, y)
    expect_identical(m$model$fits[[1]]$smooth[[1]]$term, "z2")
    expect_length(m$model$fits[[2]]$smooth, 1L)
    expect_equal(predict(m), predict(fit.nuisance(f(1), x, a, y)))
    linear <- fit.nuisance(f(1:2), x, a, y)
    for (j in 0:1) {
        z <- cbind(1, x)
        ref <- lm.fit(z[a == j, ], y[a == j])$coefficients
        expect_equal(predict(linear)[, j + 1L], drop(z %*% ref))
    }
    p <- create.propensity.function(FALSE, learner = "gam", learner.args = list(linear = 1:2))
    expected <- glm.fit(cbind(1, x), a, family = binomial())$fitted.values
    expect_equal(p(x, a), unname(expected), tolerance = 1e-6)
    expect_error(f("other")(x, y, a), "Unknown predictor")
    expect_error(f(3)(x, y, a), "Unknown predictor")
    expect_error(f(0), "linear")
})

test_that("nested tuning uses only training rows and refits the selected tree counts", {
    set.seed(810)
    x <- cbind(z = rnorm(120), w = rnorm(120))
    a <- rep(0:1, 60)
    y <- 2 * x[, 1] * (1 - a) + rnorm(120)
    outer <- rep(1:3, each = 40)
    inner <- rep(rep(1:3, c(8, 14, 18)), 3)
    helper <- function(id, fold, rounds) create.augmentation.function("gaussian",
        learner = "xgboost", crossfit = !is.null(id), foldid.crossfit = id,
        learner.args = if (is.null(fold)) list(nrounds = rounds) else list(nrounds = rounds, foldid = fold))
    grid <- c(1L, 4L, 8L)
    f <- helper(outer, inner, rev(grid))
    fit <- fit.nuisance(f, x, a, y, match.id = rep(1:60, each = 2))
    expect_length(fit$tuning$folds, 3)
    expect_identical(fit$foldid, outer)
    for (i in 1:3) {
        keep <- outer != i
        model <- fit.nuisance(helper(NULL, inner[keep], grid), x[keep, ], a[keep], y[keep])
        expect_identical(fit$tuning$folds[[i]], model$tuning$full)
        expect_equal(predict(fit)[!keep, ], predict(model, x[!keep, ]))
    }
    changed <- fit.nuisance(f, x, a, y + 100 * (outer == 1))
    expect_identical(changed$tuning$folds[[1]], fit$tuning$folds[[1]])
    expect_identical(predict(changed)[outer == 1, ], predict(fit)[outer == 1, ])
    for (j in 0:1) {
        cv <- subset(fit$tuning$full, model == as.character(j))
        errors <- sapply(grid, function(r) {
            mod <- helper(inner, NULL, r)
            pred <- predict(fit.nuisance(mod, x, a, y))[, j + 1L]
            mean((y - pred)[a == j]^2)
        })
        expect_equal(cv$loss, errors, tolerance = 1e-6)
        r <- cv$nrounds[cv$selected]
        expect_equal(r, grid[which.min(errors)])
        chosen <- fit.nuisance(helper(NULL, NULL, r), x, a, y)
        expect_equal(predict(fit, x)[, j+1], predict(chosen)[, j+1])
        expect_null(chosen$tuning)
    }
    smaller <- subset_nuisance(f, 1:80)
    expect_identical(attr(smaller, "nuisance")$args$foldid, inner[1:80])
    expect_error(fit.nuisance(f, x[1:80, ], a[1:80], y[1:80]), "foldid.crossfit")
    expect_error(fit.nuisance(f, x, a, y, match.id = rep(1:3, each = 40)), "single fold")
})

test_that("XGBoost tuning uses binary, multinomial and count losses on held-out observations", {
    set.seed(1234)
    x <- cbind(z = rnorm(90))
    id <- rep(1:3, c(21, 30, 39))
    rounds <- c(1L, 4L)
    for (k in 2:3) {
        a <- factor(rep(1:k, 90/k), levels = k:1)
        f <- create.propensity.function(FALSE, learner = "xgboost",
            learner.args = list(nrounds = rounds, foldid = id))
        model <- fit.nuisance(f, x, a)
        loss <- sapply(rounds, function(r) {
            fixed <- create.propensity.function(learner = "xgboost", foldid.crossfit = id,
                                                 learner.args = list(nrounds = r))
            p <- predict(fit.nuisance(fixed, x, a))
            -mean(log(p[cbind(seq_along(a), as.integer(a))]))
        })
        expect_equal(model$tuning$full$loss, loss, tolerance = 1e-6)
        expect_identical(model$tuning$full$selected, loss == min(loss))
    }
    y <- rpois(90, 1.5)
    f <- create.augmentation.function("poisson", FALSE, learner = "xgboost",
        learner.args = list(nrounds = rounds, foldid = id))
    model <- fit.nuisance(f, x, a, y)
    for (r in rounds) {
        fixed <- create.augmentation.function("poisson", learner = "xgboost", foldid.crossfit = id,
                                              learner.args = list(nrounds = r))
        pred <- predict(fit.nuisance(fixed, x, a, y))
        loss <- vapply(levels(a), function(l) {
            mu <- pred[a == l, l]
            mean(mu - y[a == l] * log(mu))
        }, numeric(1))
        tab <- model$tuning$full
        expect_equal(tab$loss[tab$nrounds == r], unname(loss), tolerance = 1e-6)
    }
    p <- create.propensity.function(learner = "xgboost", foldid.crossfit = id,
                                     learner.args = list(nrounds = rounds, nfolds = 2))
    val <- subgroup.compare(y, a, list(all = id > 0, late = id > 1), "3", "1", newx = x,
                            pi.x = p, outcome.mean = create.augmentation.function("poisson",
                            learner = "xgboost", learner.args = list(nrounds = rounds, nfolds = 3)),
                            inference = "population")
    expect_identical(val$foldid, id)
    expect_true(is.finite(val$comparisons$std.error))
})

test_that("XGBoost rejects invalid or unsupported tuning folds", {
    f <- function(...) create.propensity.function(FALSE, learner = "xgboost", learner.args = list(...))
    expect_error(f(nrounds = c(3, 0)), "nrounds")
    expect_error(f(nrounds = c(3, 3)), "nrounds")
    expect_error(f(nrounds = 2, nfolds = 3), "multiple")
    expect_error(f(nrounds = 1:2, nfolds = 1), "nfolds")
    expect_error(f(nrounds = 1:2, nfolds = 2, foldid = 1:2), "only one")
    x <- cbind(z = 1:24)
    a <- rep(0:1, 12)
    expect_error(f(nrounds = 1:2, foldid = a)(x, a), "class")
    expect_error(f(nrounds = 1:2, foldid = 1:3)(x, a), "cover")
})
