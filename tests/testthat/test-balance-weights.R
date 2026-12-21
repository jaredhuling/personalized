test_that("stable and entropy constraints use the diagnostic scale for binary columns", {
    skip_if_not_installed("optweight", "1.0.0")
    skip_if_not_installed("osqp")
    skip_if_not_installed("clarabel")
    a <- rep(1:3, each = 6)
    z <- c(0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1)
    x <- cbind(z = z, constant = 3)
    b <- rep(c(1, 2, 0, 1, 1, 2), 3)
    p <- weighted.mean(z, b)
    for (method in c("stable", "ebal")) {
        balance <- create.balancing.function(method, tol = c(constant = 0, z = .05))
        w <- balance(x, a, b)
        expect_true(all(w[b == 0] == 0))
        for (j in 1:3) {
            q <- weighted.mean(z[a == j], b[a == j])
            expected <- min(max(q, p - .05 * sd(z)), p + .05 * sd(z))
            expect_equal(weighted.mean(z[a == j], w[a == j]), expected, tolerance = 1e-6)
        }
        expect_equal(w, balance(x, a, 2 * b), tolerance = 1e-6)
        expect_equal(w, balance(cbind(z = 8 - 3 * z, constant = 3), a, b), tolerance = 1e-4)
        expect_equal(create.balancing.function(method, tol = 2)(x, a, b), b / mean(b))
    }
})

test_that("exact and approximate stable weights balance the requested terms", {
    skip_if_not_installed("optweight", "1.0.0")
    skip_if_not_installed("osqp")
    x <- cbind(z = c(-1, 1, -1, 1, -2, 2, -1, 1, -2, 2, -2, 2))
    a <- rep(0:1, each = 6)
    form <- ~ z + I(z^2)
    exact <- create.balancing.function("stable", form)
    w <- exact(x, a)
    expect_equal(w, c(rep(.75, 4), rep(1.5, 4), rep(.75, 4)), tolerance = 1e-6)
    loose <- create.balancing.function("stable", form, tol = c(0, .1))
    d <- covariate.balance(x, a, weights = loose, formula = form)
    expect_equal(d$by.treatment$weighted.smd, c(0, -.1, 0, .1), tolerance = 1e-6)
    expect_true(all(d$weight.diagnostics$ess > 1 / sum((w[1:6] / 6)^2)))
    expect_error(suppressWarnings(exact(cbind(z = a), a)), "treatment")
    expect_error(exact(x, a, c(1, rep(0, 5), rep(1, 6))), "Infeasible")
})

test_that("stable weights recover feasible means with little variation in one treatment", {
    skip_if_not_installed("optweight", "1.0.0")
    skip_if_not_installed("osqp")
    a <- rep(0:1, each = 4)
    x <- cbind(z = c(0, 0, 0, 1, -1000, 1000, 1, 2))

    # The target mean is 0.5. In treatment 0 the mean is the mass on row 4.
    # With a bound of 0.1 the closest feasible mean to the original 0.25 is 0.4.
    for (bound in c(0, 0.1)) {
        balance <- create.balancing.function("stable", tol = bound / sd(x[, 1]))
        expect_warning(w <- balance(x, a), NA)
        expect_true(all(w >= 0))
        expect_equal(as.numeric(tapply(w, a, sum)), c(4, 4), tolerance = 1e-6)
        mass <- 0.5 - bound
        expect_equal(w[1:4] / sum(w[1:4]), c(rep((1 - mass) / 3, 3), mass),
                     tolerance = 1e-6)
    }
})

test_that("a stable weight retry cannot relax jointly infeasible constraints", {
    skip_if_not_installed("optweight", "1.0.0")
    skip_if_not_installed("osqp")
    a <- rep(0:1, each = 3)
    # Each target lies in the range of its column, but the two means must
    # agree in treatment 0 and differ in the full sample.
    x <- cbind(u = c(0, 1, 2, 0, 1, 2), v = c(0, 1, 2, 0, 2, 2))
    balance <- create.balancing.function("stable", tol = 0.01)
    expect_error(suppressWarnings(balance(x, a)), "treatment 0")
})

test_that("kernel discrepancies use the same scale and bandwidth as the weights", {
    x <- cbind(z = c(0, 0, 0, 1, 0, 1, 1, 1), constant = 2)
    a <- rep(0:1, each = 4)
    b <- c(0, 1, 1, 2, 1, 1, 2, 3)
    h <- 1.4
    g <- covariate.balance(x, a, target.weights = b, kernel = h)$kernel
    p <- weighted.mean(x[, 1], b)
    r <- exp(-.5 / (sd(x[, 1]) * h)^2)
    expect_equal(g$by.treatment$distance, 2 * (1 - r) * (c(.25, .75) - p)^2)
    expect_equal(g$pairwise$distance, 2 * (1 - r) * .5^2)
    expect_equal(covariate.balance(x, a, kernel = TRUE)$kernel$bandwidth, 1 / sd(x[, 1]))
    one <- covariate.balance(x, a, subgroup = 1:8 == 1, kernel = TRUE)
    expect_equal(one$kernel$by.treatment$distance, c(0, NA))
    skip_if_not_installed("osqp")
    weight <- create.balancing.function("kernel", bandwidth = h, lambda = .2)
    expect_equal(weight(x * 0, a, b), c(0, rep(4/3, 3), rep(1, 4)))
    w <- weight(x, a, b)
    expect_equal(w[1], 0)
    # Minimize 2(1-r)(q-p)^2 + lambda ((1-q)^2/2 + q^2) in arm 0.
    expect_equal(weighted.mean(x[1:4, 1], w[1:4]),
                 (2 * (1 - r) * p + .1) / (2 * (1 - r) + .3), tolerance = 1e-7)
    expect_equal(weight(x, a, 4 * b), w, tolerance = 1e-7)
    d <- covariate.balance(x, a, weights = weight, target.weights = b, kernel = h)
    expect_true(all(d$kernel$by.treatment$weighted.distance < g$by.treatment$distance))
})

test_that("the kernel penalty and pairwise objective apply across treatments", {
    skip_if_not_installed("osqp")
    set.seed(548)
    x <- matrix(rnorm(120), 60)
    a <- rep(1:3, 20)
    check <- function(lambda, pair) {
        w <- create.balancing.function("kernel", lambda = lambda, improved = pair)
        covariate.balance(x, a, weights = w, kernel = TRUE)
    }
    d <- check(.1, FALSE)
    e <- check(.1, TRUE)
    f <- check(10, FALSE)
    expect_lt(sum(e$kernel$pairwise$weighted.distance), sum(d$kernel$pairwise$weighted.distance))
    expect_gt(sum(f$weight.diagnostics$ess), sum(d$weight.diagnostics$ess))
    expect_lt(sum(d$kernel$by.treatment$weighted.distance), sum(f$kernel$by.treatment$weighted.distance))
})

test_that("incompatible controls and incomplete tolerance vectors are rejected", {
    x <- matrix(1:12, 6)
    a <- rep(0:1, 3)
    expect_error(create.balancing.function("kernel", tol = .1), "tol")
    expect_error(create.balancing.function("stable", lambda = .1), "lambda")
    expect_error(create.balancing.function("ebal", tol = -1), "nonnegative")
    expect_error(create.balancing.function("energy", bandwidth = 3), "bandwidth")
    expect_error(create.balancing.function("stable", tol = c(x = .1, y = 0))(x, a), "matching")
    expect_error(covariate.balance(x, a, kernel = 0), "bandwidth")
})
