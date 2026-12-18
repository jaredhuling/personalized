test_that("the compiled group penalty reproduces the R updates along the path", {
    set.seed(971)
    n <- 72L
    a <- rep(1:4, length.out = n)
    v <- simplex_vertices(4L)[a, , drop = FALSE]
    w <- runif(n)
    w[1:5] <- 0
    for (p in c(1L, 8L, 32L)) {
        x <- matrix(rnorm(n * p), n)
        if (p > 1L) {
            x[, 2L] <- x[, 1L]
            x[, 3L] <- 1
        }
        y <- a * x[, 1L] + rnorm(n)
        problem <- angle_problem(x, y, v, w)
        expect_identical(problem$gram, p * ncol(v) <= n)
        b <- numeric(p * ncol(v))
        for (lambda in problem$max * c(.8, .4, .25)) {
            initial <- b + 0
            ref <- angle_solve_r(problem, b, lambda, 1e-8, 5000L)
            fit <- angle_solve(problem, b, lambda, 1e-8, 5000L)
            expect_identical(b, initial)
            expect_identical(fit$iterations, ref$iterations)
            expect_identical(fit$beta, ref$beta)
            expect_identical(fit$kkt, ref$kkt)
            b <- fit$beta
        }
        zero <- angle_solve(problem, b, problem$max, 1e-8, 5000L)
        expect_identical(zero$iterations, 0L)
        expect_true(all(zero$beta == 0))
        expect_error(angle_solve(problem, b, problem$max / 2, 1e-12, 1L),
                     "did not converge within maxit iterations at lambda")
    }
})

test_that("the group solver honors internal matrix multiplication", {
    saved <- options(matprod = "internal")
    on.exit(options(saved))
    set.seed(972)
    x <- matrix(rnorm(180), 60)
    v <- simplex_vertices(3L)[rep(1:3, 20), , drop = FALSE]
    problem <- angle_problem(x, rnorm(60), v, rep(1, 60))
    start <- numeric(6)
    lambda <- problem$max / 2
    expect_identical(angle_solve(problem, start, lambda, 1e-8, 1000L),
                     angle_solve_r(problem, start, lambda, 1e-8, 1000L))
})

test_that("invalid group dimensions are rejected before matrix multiplication", {
    expect_error(.Call(C_angle_solve, matrix(0, 4, 3), TRUE, 1L, numeric(3),
                       numeric(3), 1, .2, 1e-8, 10L), "Incompatible")
    expect_error(.Call(C_angle_solve, matrix(0, 4, 3), FALSE, 1L, numeric(3),
                       numeric(2), 1, .2, 1e-8, 10L), "Incompatible")
})

test_that("a zero group can re-enter and a borderline KKT residual uses the full check", {
    # The first column has squared norm 1/4. The second sets L = 1.
    # At lambda = 1 the first step from zero is 1 and its residual is 3/4.
    p <- 32L
    z <- matrix(0, 48L, 2L * p)
    z[1L, 1L] <- 0.5
    z[2L, 2L] <- 1
    b <- numeric(ncol(z))
    s <- b
    s[1L] <- 2
    problem <- list(z = z, gram = FALSE, p = p, q = 2L, score = s,
                    times = angle_product(z, FALSE), curvature = 1, max = 2)
    one <- angle_solve(problem, b, 1, .75, 1L)
    expect_identical(one$kkt, .75)
    expect_identical(one$beta[1L], 1)
    expect_error(angle_solve(problem, b, 1, .75 - .Machine$double.eps, 1L),
                 "did not converge")

    # A negative starting value produces a zero first iterate. The first
    # group must enter again at the next iteration.
    b[1L] <- -2.5
    fit <- angle_solve(problem, b, 1, 1e-10, 1000L)
    expect_identical(fit, angle_solve_r(problem, b, 1, 1e-10, 1000L))
    expect_equal(fit$beta[1L], 4, tolerance = 1e-9)
})

test_that("sparse and dense steps give the same solution path as full products", {
    set.seed(974)
    n <- 112L
    p <- 96L
    v <- simplex_vertices(4L)[rep(1:4, length.out = n), , drop = FALSE]
    x <- matrix(rnorm(n * p), n)
    x[, 2L] <- x[, 1L] + .05 * x[, 2L]
    w <- runif(n)
    w[1:4] <- 0
    problem <- angle_problem(x, x[, 1L] * v[, 1L] + rnorm(n), v, w)
    b <- numeric(p * 3L)
    active <- integer(3L)
    for (i in seq_along(active)) {
        lambda <- problem$max * c(.95, .5, .12)[i]
        fit <- angle_solve(problem, b, lambda, 1e-8, 5000L)
        ref <- angle_solve_r(problem, b, lambda, 1e-8, 5000L)
        expect_identical(fit, ref)
        b <- fit$beta
        active[i] <- sum(group_norms(b, p, 3L) > 0)
    }
    expect_lt(active[1L], p / 8)
    expect_gt(active[3L], p / 8)
})
