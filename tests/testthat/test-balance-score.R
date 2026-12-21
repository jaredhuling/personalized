test_that("the term discrepancy depends only on the centered span", {
    set.seed(503)
    z <- matrix(rnorm(60), 30, 2)
    a <- rep(0:2, 10)
    w <- runif(30)
    b <- 1:30
    fit <- function(x) covariate.balance(x, a, w, b, group = rep("g", ncol(x)))$terms
    d <- fit(z)
    change <- z %*% matrix(c(1, -4, 5, 0), 2)
    expect_equal(fit(cbind(3 + change, z[, 1], 1)), d, tolerance = 1e-10)
    expect_equal(d$by.treatment$rank, rep(2L, 3))
    diff <- colSums(z * w * (a == 1)) / sum(w[a == 1]) - colSums(z * b) / sum(b)
    expect_equal(d$by.treatment$weighted.distance[2], sqrt(sum(diff * solve(cov(z), diff))))
    g <- covariate.balance(z, a, w, b, group = c("x", "y"))
    expect_equal(g$terms$pairwise$distance, abs(g$pairwise$smd[c(1, 3, 5, 2, 4, 6)]))
    w[a == 0] <- 0
    expect_true(is.na(fit(z)$by.treatment$weighted.distance[1]))
    expect_true(all(is.na(fit(z)$pairwise$weighted.distance[1:2])))
    expect_true(all(is.na(fit(z * 0)$by.treatment$distance)))
    expect_error(covariate.balance(z, a, score = TRUE), "fitted")
    expect_error(covariate.balance(z, a, subgroup = "recommended"), "fitted")
})

test_that("balance uses training spline knots and the fitted groups within recommendations", {
    set.seed(177)
    a <- factor(rep(c("B", "C", "A"), 40), levels = c("C", "A", "B"))
    x <- cbind(z = rnorm(120), b = rbinom(120, 1, .4))
    y <- (as.integer(a) - 2) * x[, 1] + rnorm(120, sd = .4)
    form <- ~ splines::ns(z, 4) * b
    f <- fit.subgroup(x, y, a, loss = "sq_loss_group_angle", score.formula = form,
                      weights = 1:120, lambda = .01)
    d <- covariate.balance(f, score = TRUE)
    expect_equal(d, covariate.balance(f, formula = form))
    each <- covariate.balance(f, score = TRUE, subgroup = "recommended")
    expect_identical(names(each), levels(a))
    expect_equal(sum(vapply(each, function(t) sum(t$target.mass), numeric(1))), 1)
    for (i in names(each)) {
        rows <- f$recommended.trts == i
        if (!any(rows)) expect_null(each[[i]]) else
            expect_equal(each[[i]], covariate.balance(f, formula = form, subgroup = rows))
    }
    one <- covariate.balance(f, score = TRUE, subgroup = seq_along(a) == 1)
    expect_true(all(one$terms$pairwise$rank == 0))
    expect_true(all(is.na(one$terms$by.treatment$distance)))
    expect_error(covariate.balance(f, score = TRUE, formula = ~ z), "fitted terms")
    g <- fit.subgroup(x, y, a, loss = "sq_loss_group_angle", group = c(3, 3), lambda = .01)
    expect_equal(covariate.balance(g, score = TRUE), covariate.balance(g, group = c(3, 3)))
})

test_that("balance for an additive score uses marginal smooths before treatment coding", {
    set.seed(151)
    x <- cbind(u = rnorm(120), b = rep(c(1, 0, 1, 1, 0), 24), fixed = 1)
    for (k in 2:3) {
        a <- rep(seq_len(k), length.out = 120)
        y <- sin(x[, 1]) * a + rnorm(120)
        f <- fit.subgroup(x, y, a, model = "gam", k = 5, select = "all")
        d <- covariate.balance(f, score = TRUE)
        tab <- d$terms$by.treatment
        expect_equal(tab$rank, rep(c(4L, 1L), each = k))
        expect_equal(tab$term, rep(c("u", "b"), each = k))
        expect_equal(tab$distance[tab$term == "b"],
                     abs(subset(covariate.balance(f)$by.treatment, variable == "b")$smd))
        if (k == 2L) {
            X <- model.matrix(f$model)[, 3:6] * (2 * a - 3)
            ref <- covariate.balance(X, a, group = rep("u", 4))
            expect_equal(tab$distance[1:2], ref$terms$by.treatment$distance)
        }
    }
})

test_that("equal covariate means can yield a nonzero squared error slope under the null", {
    x <- c(-1, 1, -1, 1, -2, 2, -1, 1, -2, 2, -2, 2)
    a <- rep(0:1, each = 6)
    z <- cbind(x = x)
    expect_equal(covariate.balance(z, a)$pairwise$smd, 0)
    slope <- function(w) sum(w * (2 * a - 1) * x^2) / sum(w * x^2)
    expect_equal(slope(rep(1, 12)), .2)
    expect_equal(slope(1 / ave(x, a, abs(x), FUN = length)), 0)
})
