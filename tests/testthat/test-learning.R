test_that("boosting derivatives are those of the weighted modified losses", {
    w <- c(1.2, 5, 2.4)
    m <- c(-.8, .5, .2)
    g <- c(.3, 1, -2)
    y <- c(0, 1, 1)
    f <- c(-.3, .1, .4)
    for (family in c("gaussian", "binomial", "poisson")) {
        risk <- function(b) {
            v <- g + m * b
            w * switch(family, gaussian = (v - y)^2/2, binomial = log1p(exp(v)) - y*v,
                       poisson = exp(v) - y*v)
        }
        obj <- boost_loss(f, y, m, w, g, family)
        eps <- 1e-4
        expect_equal(obj$grad, (risk(f + eps) - risk(f - eps)) / (2 * eps), tolerance = 1e-7)
        expect_equal(obj$hess, (risk(f + eps) + risk(f - eps) - 2 * risk(f)) / eps^2,
                     tolerance = 1e-6)
        value <- sum(risk(f)) / sum(w)
        if (family == "gaussian") value <- sqrt(2 * value)
        expect_equal(boost_loss(f, y, m, w, g, family, TRUE)$value, value)
    }
})

test_that("one boosting leaf agrees with the analytical weighted update", {
    x <- matrix(1, 60L, 1L)
    trt <- rep(0:1, 30)
    # Constant features force one leaf, unequal probabilities distinguish IPW.
    y <- rep(c(0, 1, 1, 1), 15L)
    for (family in c("gaussian", "binomial", "poisson")) {
        for (method in c("weighting", "a_learning")) {
            loss <- switch(family, gaussian = "sq_loss_xgboost", binomial = "logistic_loss_xgboost",
                           poisson = "poisson_loss_xgboost")
            model <- fit.subgroup(x, y, trt, function(x, trt) .3, loss, method,
                                  augment.func = function(x, y) rep(.25, length(y)),
                                  params = list(nthread = 1, eta = 1, lambda = 0, min_child_weight = 0,
                                                max_delta_step = 0, max_depth = 1),
                                  match.id = rep(1:30, each = 2), nrounds = 1,
                                  nfold = 3, early_stopping_rounds = NULL)
            m <- if (method == "weighting") 2 * trt - 1 else trt - .3
            w <- if (method == "weighting") 1 / ifelse(trt == 1, .3, .7) else 1
            mu <- switch(family, gaussian = .25, binomial = plogis(.25), poisson = exp(.25))
            h <- switch(family, gaussian = 1, binomial = mu * (1 - mu), poisson = mu)
            answer <- sum(w * m * (y - mu)) / sum(w * h * m^2)
            expect_equal(as.numeric(model$benefit.scores), rep(answer, 60), tolerance = 1e-5)
            expect_true(all(model$foldid[trt == 0] == model$foldid[trt == 1]))
        }
    }
})

test_that("reversing the binary reference reverses A-learning and its fitted risk contrast", {
    set.seed(103)
    x <- matrix(rnorm(480), 240, dimnames = list(NULL, c("a", "b")))
    a <- rep(0:1, 120)
    y <- rbinom(240, 1, plogis(.4 + a * x[, 1]))
    fit <- function(ref) fit.subgroup(x, y, a, function(x, trt) .3,
                                      "logistic_loss_lasso", "a_learning",
                                      augment.func = function(x, y) rep(.4, length(y)),
                                      reference.trt = ref, foldid = rep(1:3, 80))
    forward <- fit(0)
    reverse <- fit(1)
    expect_equal(as.numeric(treatment.effects(forward)$delta),
                 -as.numeric(treatment.effects(reverse)$delta), tolerance = 1e-6)
    b <- as.numeric(forward$benefit.scores)
    expect_equal(as.numeric(treatment.effects(forward)$delta), plogis(.4 + .7*b) - plogis(.4 - .3*b))
    z <- x[1:2, ]
    p <- c(.2, .6)
    g <- c(.1, .8)
    direct <- plogis(g + (1-p)*b[1:2]) - plogis(g - p*b[1:2])
    expect_equal(as.numeric(treatment.effects(forward, z, pi.x = p, offset = g)$delta), direct)
    expect_equal(as.numeric(treatment.effects(reverse, z, pi.x = p, offset = g)$delta), -direct,
                 tolerance = 1e-6)
    expect_error(treatment.effects(reverse, z), "common link")
    expect_error(treatment.effects(reverse, z, offset = g), "pi.x")
    expect_error(treatment.effects(reverse, offset = g), "stored")
    expect_error(predict(forward, z[, 2:1]), "original order")
})

test_that("validation handles one predictor, fixed cutoffs and held-out outcomes", {
    set.seed(75)
    x <- matrix(rnorm(120), ncol = 1)
    a <- rep(0:1, 60)
    y <- (2 * a - 1) * x[, 1] + rnorm(120, sd = .02)
    fit <- fit.subgroup(x, y, a, cutpoint = "quant75", nfolds = 3, target = "overlap")
    expect_equal(as.numeric(predict(fit, x[1:5, , drop = FALSE], "trt.group")),
                 as.numeric(fit$recommended.trts[1:5]))
    set.seed(72)
    held <- setdiff(1:120, sample.int(120, 90))
    set.seed(72)
    v <- validate.subgroup(fit, B = 2, benefit.score.quantiles = .75)
    y[held] <- y[held] + 20
    fit2 <- fit.subgroup(x, y, a, cutpoint = "quant75", nfolds = 3, target = "overlap")
    set.seed(72)
    v2 <- validate.subgroup(fit2, B = 2, benefit.score.quantiles = .75)
    expect_equal(v$boot.results$coefficients[, 1], v2$boot.results$coefficients[, 1])
    expect_equal(v$boot.results$sample.sizes[1,,], v2$boot.results$sample.sizes[1,,])
    expect_equal(v$avg.results, v$avg.quantile.results[[1]])
    expect_equal(v$target, "overlap")
    expect_equal(v$se.results$SE.overall.subgroup.effect, sd(v$boot.results$overall.subgroup.effect))
    expect_equal(dim(validate.subgroup(fit, B = 2, method = "boot")$boot.results$avg.outcomes),
                 c(2L, 2L, 2L))
})

test_that("angle fits survive resampling and changing the reporting reference", {
    set.seed(87)
    x <- matrix(rnorm(600), 200)
    a <- factor(rep(c("b", "a", "c", "d"), 50), levels = c("b", "d", "c", "a"))
    y <- as.numeric(a) * x[, 1] + rnorm(200)
    fit <- function(ref) fit.subgroup(x, y, a, reference.trt = ref,
                                      loss = "sq_loss_angle", foldid = rep(1:5, 40))
    b <- fit("b")
    cfit <- fit("c")
    expect_equal(as.character(b$recommended.trts), as.character(cfit$recommended.trts))
    expect_equal(as.numeric(b$benefit.scores[, 2]), -as.numeric(cfit$benefit.scores[, 1]))
    expect_equal(dim(validate.subgroup(b, B = 2)$boot.results$avg.outcomes), c(2L, 4L, 4L))
    expect_true(length(utils::capture.output(summary(b))) > 0L)
})

test_that("simplex canonical losses fit the observed-arm predictor and link contrasts", {
    set.seed(511)
    n <- 180
    x <- matrix(rnorm(3 * n), nrow = n)
    a <- rep(1:3, 60L)
    g <- .3 + .2 * x[, 1L]
    for (loss in c("logistic_loss_angle", "poisson_loss_angle")) {
        y <- if (loss == "logistic_loss_angle") rbinom(n, 1, plogis(g)) else rpois(n, exp(g))
        fit <- fit.subgroup(x, y, a, loss = loss, reference.trt = 2L,
                            augment.func = function(x, y) .3 + .2 * x[, 1L], nfolds = 3L)
        eta <- cbind(1, x) %*% fit$arm.coefficients
        expect_equal(rowSums(eta), numeric(n), tolerance = 1e-10)
        h <- if (loss == "logistic_loss_angle") plogis else exp
        expect_equal(as.numeric(treatment.effects(fit)$delta),
                     as.numeric(h(g + eta[, c(1, 3)]) - h(g + eta[, 2])))
        V <- fit$vertices
        design <- do.call(cbind, lapply(1:2, function(j) cbind(1, x) * V[a, j]))
        fitted <- predict(fit$model, newx = design, s = "lambda.min", newoffset = g)
        expect_equal(as.numeric(fitted), g + eta[cbind(1:n, a)])
        expect_equal(nrow(plot(fit, type = "conditional")$data), 2 * n)
    }
})

test_that("binary A-learning averages the arm links using assignment probabilities", {
    set.seed(73)
    x <- matrix(rnorm(360), 180)
    a <- rep(0:1, 90)
    y <- rpois(180, exp(.4 + a + .2 * x[, 1]))
    args <- list(foldid = rep(1:3, 60))
    g <- create.augmentation.function("poisson", FALSE, cv.glmnet.args = args)
    equal <- g(x, y, a)
    low <- g(x, y, a, pi.x = .2)
    high <- g(x, y, a, pi.x = .8)
    expect_equal((low + high) / 2, equal)
    expect_true(mean(high) > mean(low))
    fit <- fit.subgroup(x, y, a, function(x, trt) .2, "poisson_loss_lasso", "a_learning",
                        augment.func = g, nfolds = 3)
    expect_equal(fit$augmentation, low)
    id <- rep(seq_len(90), each = 2)
    folds <- nuisance_folds(180, TRUE, 3, id)
    expect_true(all(vapply(folds, function(idx) !any(id[idx] %in% id[-idx]), logical(1))))
})

test_that("GAM smooths use centered treatment multipliers and exclude offsets when predicting", {
    set.seed(97)
    x <- matrix(runif(300), 150)
    a <- rep(0:1, 75)
    g <- 2 + x[, 1]
    y <- g + (a - .25) * (3 + sin(x[, 1] * 5))
    fit <- fit.subgroup(x, y, a, function(x, trt) .25, "sq_loss_gam", "a_learning",
                        augment.func = function(x, y) 2 + x[, 1])
    b <- as.numeric(fit$benefit.scores)
    expect_equal(as.numeric(fitted(fit$model)), g + (a - .25) * b, tolerance = 1e-6)
})

test_that("scalar residual angle regression uses the observed arm even with incorrect weights", {
    # The prognostic term is the exact mean across arms. Within each arm
    # the residual is constant, so the unpenalized main effects recover it.
    x <- as.matrix(expand.grid(z = -2:2, w = -1:1, id = 1:12))
    a <- rep(c(1, 2, 3), c(45, 60, 75))
    x <- x[, 1:2]
    g <- function(x, y) 5 + x[, 1]^2 - x[, 2]
    y <- g(x) + c(1, -3, 2)[a]
    fit <- fit.subgroup(x, y, a, function(x, trt) 1/3, loss = "sq_loss_rd_angle",
                        augment.func = g, foldid = rep(1:3, 60), reference.trt = 3,
                        thresh = 1e-12)
    expect_equal(as.numeric(treatment.effects(fit)$delta), rep(c(-1, -5), each = 180),
                 tolerance = 1e-4)
    expect_true(all(fit$recommended.trts == 3))
    expect_equal(unname(rowSums(fit$arm.coefficients)), c(0, 0, 0),
                 tolerance = 1e-10)
    expect_equal(nrow(predict(fit, x[1,,drop = FALSE])), 1L)
})
