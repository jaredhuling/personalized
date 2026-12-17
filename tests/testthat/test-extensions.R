test_that("linear Poisson corrections reproduce the penalized estimating equations", {
    set.seed(147)
    x <- matrix(rnorm(270), 90)
    a <- factor(rep(c("b", "a"), 45), levels = c("b", "a"))
    p <- function(x, trt) plogis(.6 * x[, 1] + .2)
    means <- function(x, y) cbind(a = exp(1 + .2 * x[, 1]), b = exp(.9 - .1 * x[, 2]))
    y <- rpois(90, 2)
    u <- means(x, y)
    r <- p(x, a)
    for (method in c("weighting", "a_learning")) for (correction in c("pilot", "zero")) {
        fit <- function(ref) fit.subgroup(x, y, a, p, "poisson_loss_augmented", method,
            augment.func = means, reference.trt = ref, lambda = 1.7, correction = correction)
        f <- fit("b")
        g <- fit("a")
        b <- as.numeric(f$benefit.scores)
        w <- if (method == "weighting") f$weights else rep(1, nrow(x))
        m1 <- if (method == "weighting") rep(1, nrow(x)) else 1 - r
        m0 <- if (method == "weighting") rep(-1, nrow(x)) else -r
        z <- cbind(1, x) * ifelse(a == "a", m1, m0)
        adj <- f$linear.correction
        if (correction == "zero") {
            expect_equal(adj, (1 - r) * u[, 1] + r * u[, 2] - 1)
        } else {
            expect_equal(log(u[, 1] - adj) / m1, log(u[, 2] - adj) / m0, tolerance = 1e-8)
        }
        expect_true(any(y - adj < 0))
        gradient <- crossprod(z, w * (exp(drop(z %*% f$coefficients)) - y + adj))
        expect_lt(max(abs(drop(gradient) + 1.7 * f$coefficients)) / nrow(x), 1e-8)
        expected <- exp(m1 * b) - exp(m0 * b)
        expect_equal(as.numeric(treatment.effects(f)$delta), expected)
        expect_equal(as.numeric(treatment.effects(g, x, pi.x = r)$delta), -expected)
        expect_equal(as.character(f$recommended.trts), as.character(g$recommended.trts))
        expect_null(f$augmentation)
        expect_error(treatment.effects(f, x, offset = 1, pi.x = r), "offset")
        if (method == "a_learning") expect_error(treatment.effects(f, x), "pi.x")
    }
})

test_that("the count helper predicts both arms and excludes each assessment set", {
    set.seed(223)
    x <- matrix(rnorm(360), 180)
    a <- rep(0:1, 90)
    y <- rpois(180, exp(.25 * x[, 1] + a))
    id <- rep(1:90, each = 2)
    g <- create.augmentation.function("poisson", nfolds.crossfit = 3,
                                      cv.glmnet.args = list(nfolds = 3), scale = "arm.means")
    set.seed(18)
    held <- nuisance_folds(180, TRUE, 3, id)[[1]]
    changed <- y
    changed[held] <- 20
    set.seed(18)
    u <- g(x, y, a, match.id = id)
    set.seed(18)
    v <- g(x, changed, a, match.id = id)
    expect_identical(u[held, ], v[held, ])
    expect_identical(colnames(u), c("0", "1"))
    expect_equal(dim(g(x, y, a, newx = x[1, , drop = FALSE])), c(1L, 2L))
    fit <- fit.subgroup(x, y, a, loss = "poisson_loss_augmented", match.id = id,
                        augment.func = g, target = "overlap")
    expect_equal(as.numeric(predict(unserialize(serialize(fit, NULL)), x)),
                 as.numeric(fit$benefit.scores))
    expect_equal(dim(validate.subgroup(fit, B = 2)$boot.results$coefficients), c(3L, 2L))
    expect_true(length(utils::capture.output(summary(fit))) > 0)
    expect_error(fit.subgroup(x, y, a, loss = "poisson_loss_augmented",
                              augment.func = function(x, y) cbind(y, y)), "named")
    expect_error(fit.subgroup(x, y, a, loss = "poisson_loss_augmented",
                              augment.func = create.augmentation.function("poisson")), "arm.means")
    expect_error(fit.subgroup(x, y, rep(1:3, 60), loss = "poisson_loss_augmented"), "two treatments")
    expect_error(augmented_ridge(cbind(1, x), y, rep(1, 180), 1, 1e-12, 1, "poisson"), "converge")
})

test_that("group lasso agrees with the orthogonal simplex solution", {
    for (k in 3:6) {
        a <- rep(seq_len(k), each = 12)
        v <- simplex_vertices(k)
        x <- matrix(rep(c(-1, 1), 6 * k), ncol = 1)
        y <- 1.5 * v[a, 2] + 3 * x[, 1] * v[a, 1]
        f <- fit.subgroup(x, y, a, loss = "sq_loss_group_angle", lambda = .2)
        expect_equal(unname(f$arm.coefficients[1, ]), 1.5 * unname(v[, 2]))
        expect_equal(unname(f$arm.coefficients[2, ]), (3 - (k - 1) * .2) * unname(v[, 1]))
        high <- fit.subgroup(x, y, a, loss = "sq_loss_group_angle", lambda = 3)
        expect_equal(unname(high$arm.coefficients[2, ]), rep(0, k))
        expect_equal(nrow(predict(f, x[1, , drop = FALSE])), 1L)
    }
})

test_that("group selection respects arm permutations and weighted optimality conditions", {
    set.seed(119)
    n <- 180
    x <- matrix(rnorm(n * 7), n)
    a <- factor(rep(letters[1:3], 60))
    y <- 2 + x[, 1] * (as.numeric(a) - 2) + rnorm(n, sd = .3)
    p <- function(x, trt) cbind(a = .25, b = .25, c = rep(.5, nrow(x)))
    fit <- function(trt, ref) fit.subgroup(x, y, trt, p, "sq_loss_group_angle",
        reference.trt = ref, target = "overlap", lambda = .06, thresh = 1e-9,
        augment.func = function(x, y) rep(2, nrow(x)))
    f <- fit(a, "a")
    g <- fit(factor(a, levels = c("b", "a", "c")), "c")
    expect_equal(f$arm.coefficients, g$arm.coefficients[, f$trts], tolerance = 1e-7)
    expect_equal(as.character(f$recommended.trts), as.character(g$recommended.trts))
    expect_equal(as.numeric(treatment.effects(g)$delta[, 2]), -as.numeric(f$benefit.scores[, 2]))
    expect_equal(unname(rowSums(f$arm.coefficients)), rep(0, 8), tolerance = 1e-10)
    expect_true(any(rowSums(abs(f$arm.coefficients[-1, ])) == 0))
    V <- f$vertices[as.character(a), ]
    B <- matrix(f$coefficients, ncol = 2)
    residual <- rowSums((cbind(1, x) %*% B) * V) - (y - 2)
    G <- crossprod(cbind(1, x), V * (residual * f$weights / sum(f$weights)))
    expect_lt(max(abs(G[1, ])), 1e-8)
    for (j in 2:8) {
        r <- sqrt(sum(B[j, ]^2))
        if (r == 0) expect_lte(sqrt(sum(G[j, ]^2)), .06 + 1e-8)
        else expect_lt(max(abs(G[j, ] + .06 * B[j, ] / r)), 1e-8)
    }
    expect_error(fit.subgroup(x, y, a, loss = "sq_loss_group_angle", lambda = 0), "positive")
    expect_error(fit.subgroup(x, y, a, loss = "sq_loss_group_angle", lambda = .001, maxit = 1),
                 "converge")
})

test_that("angle tuning isolates outcomes and reproduces the selected fit", {
    set.seed(21)
    x <- matrix(rnorm(540), 180)
    a <- rep(1:3, 60)
    y <- rnorm(180) + x[, 1] * a
    id <- rep(1:60, each = 3)
    g <- create.augmentation.function("gaussian", nfolds.crossfit = 3,
                                      cv.glmnet.args = list(nfolds = 3))
    fit <- function(y) {
        set.seed(82)
        fit.subgroup(x, y, a, loss = "sq_loss_group_angle", match.id = id,
                     augment.func = g, nfolds = 3, nlambda = 6)
    }
    f <- fit(y)
    m <- f$model
    expect_true(all(vapply(split(m$foldid, id), function(v) length(unique(v)) == 1L, logical(1))))
    held <- m$foldid == 1
    y[held] <- y[held] + 8
    changed <- fit(y)
    expect_equal(changed$model$fit.preval[held, ], m$fit.preval[held, ])
    expect_equal(changed$model$fold.lambda[1, ], m$fold.lambda[1, ])
    expect_equal(m$cvm, colMeans((f$y - m$fit.preval)^2))
    expect_equal(m$lambda.min, m$lambda[which.min(m$cvm)])
    direct <- fit.subgroup(x, f$y, a, loss = "sq_loss_group_angle", lambda = m$lambda.min,
                           augment.func = function(x, y) f$augmentation)
    expect_equal(f$arm.coefficients, direct$arm.coefficients, tolerance = 1e-5)
    expect_true(length(utils::capture.output(summary(f))) > 0)
    expect_equal(predict(unserialize(serialize(f, NULL)), x), predict(f, x))
    expect_equal(dim(validate.subgroup(f, B = 2)$boot.results$coefficients), c(8L, 2L))
    expect_error(fit.subgroup(x, y, a, loss = "sq_loss_group_angle",
                              augment.func = function(x, y) y), "newx")
})

test_that("group scaling is invariant to changes of units and uses the training fold", {
    set.seed(700)
    x <- cbind(matrix(rnorm(360),120), 5)
    a <- rep(1:3,40)
    y <- 3 * (a - 2) * x[, 1] + rnorm(120)
    folds <- rep(1:4,30)
    fit <- function(z) fit.subgroup(z, y, a, loss = "sq_loss_group_angle",
        foldid = folds, nlambda = 8, standardize = TRUE)
    f <- fit(x)
    xx <- x
    xx[, 1] <- 5 + 12 * x[, 1]
    g <- fit(xx)
    expect_equal(predict(f, x), predict(g, xx), tolerance = 1e-6)
    expect_equal(f$model$fit.preval, g$model$fit.preval, tolerance = 1e-6)
    expect_equal(as.numeric(g$arm.coefficients[5, ]), rep(0, 3))
    train <- folds != 1
    z <- scale(x[train, 1:3])
    h <- fit.subgroup(z, y[train], a[train], loss = "sq_loss_group_angle",
        lambda = f$model$fold.lambda[1, 4])
    ztest <- scale(x[!train, 1:3], center = attr(z,"scaled:center"), scale = attr(z,"scaled:scale"))
    pred <- cbind(1,ztest) %*% h$arm.coefficients
    expect_equal(f$model$fit.preval[!train, 4], pred[cbind(1:30, a[!train])], tolerance = 1e-5)
})
