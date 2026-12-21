test_that("energy distances compare joint distributions with a common target", {
    x <- cbind(z = c(-1, 1, -1, 1, -1, 1), u = c(-1, 1, 1, -1, 1, 1), constant = 1)
    a <- rep(1:3, each = 2)
    w <- c(1, 1, 2, 3, 0, 0)
    b <- c(1, 1, 0, 2, 1, 3)
    expect_null(covariate.balance(x, a)$energy)
    d <- covariate.balance(x, a, w, b, energy = TRUE)
    expect_true(all(d$pairwise$difference[d$pairwise$first == 1 & d$pairwise$second == 2] == 0))
    expect_gt(d$energy$pairwise$distance[1L], 0)
    z <- scale(x[, 1:2])
    distance <- function(u, v) {
        d <- as.matrix(dist(z))
        u <- u / sum(u)
        v <- v / sum(v)
        sum(d * (2 * outer(u, v) - outer(u, u) - outer(v, v)))
    }
    expect_equal(d$energy$by.treatment$weighted.distance[1L], distance(w * (a == 1), b))
    expect_equal(d$energy$pairwise$weighted.distance[1L], distance(w * (a == 1), w * (a == 2)))
    expect_true(all(is.na(d$energy$pairwise$weighted.distance[2:3])))
    part <- covariate.balance(x, a, subgroup = seq_along(a) == 1L, energy = TRUE)
    expect_equal(part$energy$by.treatment$distance, c(0, NA, NA))
    expect_error(covariate.balance(x, a, energy = 1), "TRUE or FALSE")
})

test_that("entropy balancing incorporates target mass once and refits on the current sample", {
    skip_if_not_installed("WeightIt", "1.6.0")
    set.seed(142)
    n <- 120
    x <- cbind(z = rnorm(n), b = rbinom(n, 1, .5))
    form <- ~ z * b
    balance <- create.balancing.function("ebal", formula = form)
    b <- rep(1:6, n / 6)
    b[1:4] <- 0
    for (k in 2:3) {
        a <- factor(rep(letters[1:k], length.out = n))
        w <- balance(x, a, b)
        expect_true(all(w[b == 0] == 0))
        d <- covariate.balance(x, a, w, b, formula = form)
        expect_lt(max(abs(d$by.treatment$weighted.smd)), 1e-5)
        expect_equal(unique(d$by.treatment$variable), c("z", "b", "z:b"))
    }
    y <- rpois(n, 1)
    f <- fit.subgroup(x, y, a, loss = "poisson_loss_group_angle", lambda = .01,
                      weights = balance, target.weights = b)
    expect_equal(f$weight.diagnostics$total, rep(n, k))
    expect_equal(f$weights, n * w / ave(w, a, FUN = sum))
    expect_null(f$pi.x)
    expect_null(crossfit.subgroup(f, foldid = rep(1:3, each = 40))$propensity)
    value <- policy.value(y, a, "c", newx = x, weights = balance, target.weights = b)
    expect_equal(value$estimate, weighted.mean(y[a == "c"], w[a == "c"]))
    expect_error(balance(x, a, as.numeric(a == "a")), "positive total")
    expect_error(create.balancing.function("ebal", lambda = 1), "energy")
    expect_error(create.balancing.function("energy")(x, a, b), "equal target")
})

test_that("energy balancing uses the full sample for binary and multilevel treatments", {
    skip_if_not_installed("WeightIt", "1.6.0")
    skip_if_not_installed("osqp")
    set.seed(72)
    n <- 36L
    x <- cbind(x1 = rnorm(n), x2 = rnorm(n))
    balance <- create.balancing.function("energy")
    for (k in 2:3) {
        a <- factor(rep(0:(k - 1), length.out = n))
        ref <- WeightIt::weightit(a ~ ., data = data.frame(x, a), method = "energy",
                                  estimand = "ATE", improved = FALSE, lambda = 1e-4,
                                  adaptive_rho = FALSE)
        w <- balance(x, a)
        expect_equal(w, unname(ref$weights), tolerance = 1e-6)
        expect_true(all(is.finite(w) & w >= 0))
    }
    expect_error(create.balancing.function("energy", lambda = -1), "nonnegative")
})
