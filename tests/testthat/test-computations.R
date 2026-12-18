test_that("projected group lasso products agree with the full weighted design", {
    set.seed(831)
    n <- 84L
    a <- rep(1:4, each = n / 4L)
    v <- simplex_vertices(4L)[a, , drop = FALSE]
    w <- runif(n)
    w[1:3] <- 0
    y <- rnorm(n)
    sw <- sqrt(w / sum(w))
    main <- qr(v * sw)
    for (p in c(1L, 9L, 40L)) {
        x <- matrix(rnorm(n * p), n)
        fit <- angle_problem(x, y, v, w)
        z <- angle_blocks(x, v * sw)
        projected <- qr.resid(main, z)
        expected <- drop(crossprod(projected, qr.resid(main, y * sw)))
        expect_equal(fit$score, expected, tolerance = 0)
        expect_equal(fit$adjust, unname(qr.coef(main, z)), tolerance = 0)
        b <- rnorm(ncol(z))
        expect_equal(fit$times(b), drop(crossprod(projected, projected %*% b)),
                     tolerance = 1e-12)
        expect_equal(group_norms(b, p, 3L), sqrt(rowSums(matrix(b, p)^2)), tolerance = 0)
    }
})

test_that("treatment-specific predictions agree with separate glmnet predictions", {
    set.seed(832)
    n <- 180
    x <- matrix(rnorm(n * 4), n)
    a <- factor(rep(letters[1:3], n / 3), levels = c("c", "a", "b"))
    outcomes <- list(gaussian = rnorm(n) + x[, 1], binomial = rbinom(n, 1, .55),
                     poisson = rpois(n, 2), cox = survival::Surv(rexp(n), rbinom(n, 1, .65)))
    for (family in names(outcomes)) {
        scale <- if (family == "cox") "link" else "arm.means"
        h <- create.augmentation.function(family, crossfit = FALSE, scale = scale,
            cv.glmnet.args = list(nfolds = 3, alpha = .2, nlambda = 12))
        f <- fit.nuisance(h, x, a, outcomes[[family]])
        type <- if (family == "cox") "link" else "response"
        expected <- vapply(levels(a), function(arm) {
            design <- nuisance_design(x, rep(arm, n), levels(a))
            as.numeric(predict(f$model, newx = design, s = "lambda.min", type = type))
        }, numeric(n))
        expect_identical(predict(f), expected)
        expect_identical(predict(f, x[1, , drop = FALSE]), expected[1, , drop = FALSE])
    }
})

test_that("stored predictors reproduce glmnet scores after serialization", {
    set.seed(833)
    x <- matrix(rnorm(600), 150, dimnames = list(paste0("i", 1:150), NULL))
    y <- rnorm(150)
    for (k in 2:3) {
        a <- rep(seq_len(k), length.out = 150)
        loss <- if (k == 2L) "sq_loss_lasso" else "sq_loss_angle"
        f <- fit.subgroup(x, y, a, loss = loss, retcall = FALSE, nfolds = 3)
        stored <- unserialize(serialize(f, NULL))
        for (idx in list(1L, 1:11)) {
            z <- x[idx, , drop = FALSE]
            if (k == 2L) {
                expected <- drop(predict(f$model, newx = cbind(1, z), s = "lambda.min"))
            } else {
                b <- predict(f$model, newx = z, s = "lambda.min")
                scores <- (k - 1) / k * matrix(b, nrow(z)) %*% t(f$vertices)
                expected <- scores[, -1, drop = FALSE] - scores[, 1]
            }
            expect_identical(stored$predict(z), expected)
        }
        expect_identical(predict(stored, x, type = "trt.group"), f$recommended.trts)
        if (k > 2L) {
            # Older predictors may drop the matrix dimensions for one patient.
            z <- x[1, , drop = FALSE]
            stored$predict <- function(x) as.numeric(f$predict(x))
            expect_identical(predict(stored, z), predict(f, z))
        }
    }
})

test_that("subgroup cells include zero weights in counts and preserve pooling order", {
    a <- factor(rep(c("A", "B", "C"), 4L), levels = c("C", "A", "B"))
    rec <- rep(c("A", "C"), each = 6L)
    b <- cbind(as.numeric(rec == "A"), 0)
    y <- c(1e12, -1e12, 2, 0, 3, 8, 4, 2, -1, 1, 5, 4)
    w <- c(0, 1, 5, 0, 2, 3, 7, 1, 2, 1, 3, 4)
    fit <- subgroup.effects(b, y, a, weights = w)
    avg <- function(index) weighted.mean(y[index], w[index])
    for (j in seq_along(levels(a))) {
        group <- rec == levels(a)[j]
        for (i in seq_along(levels(a))) {
            rows <- group & a == levels(a)[i]
            expect_equal(fit$sample.sizes[i, j], sum(rows))
            expect_identical(fit$avg.outcomes[i, j], avg(rows))
        }
        expect_identical(unname(fit$subgroup.effects[j]),
                         avg(group & a == rec) - avg(group & a != rec))
    }
    expect_identical(fit$overall.subgroup.effect, avg(a == rec) - avg(a != rec))
})
