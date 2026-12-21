#' Balancing weights for two or more treatments
#'
#' @description Creates a function that estimates weights for each treatment
#' group relative to a common target distribution of the covariates.
#' @param method \code{"energy"} for energy balancing, \code{"ebal"} for
#' entropy balancing, \code{"stable"} for stable balancing weights or
#' \code{"kernel"} for balancing with a Gaussian kernel.
#' @param formula Optional one-sided formula for the covariates to balance.
#' The default includes all columns of \code{x}. For example,
#' \code{~ age * stage + I(age^2)} includes age, stage, their product and
#' squared age. The terms have the same specification as \code{score.formula}
#' in \code{\link{fit.subgroup}} and can differ from those in the benefit score.
#' @param improved For energy and kernel balancing, include the discrepancy
#' between each pair of weighted treatment groups in the objective.
#' @param lambda Nonnegative penalty on weight variability. Energy balancing
#' uses the scale of \pkg{WeightIt}. Kernel balancing penalizes the sum of
#' squared weights after normalization to sum to one within each treatment.
#' @param tol For stable and entropy balancing, the largest allowed absolute
#' difference between a treatment mean and the target mean, in units of the
#' unweighted sample standard deviation. The default is exact balance.
#' Supply one number or one per column after expansion of \code{formula},
#' in column order or named by column. The same convention applies to binary
#' covariates. Constant columns impose no constraint.
#' @param bandwidth Positive bandwidth of the Gaussian kernel. The default
#' is the median positive distance between observations after division of
#' each nonconstant column by its sample standard deviation.
#' @details
#' \strong{Balance of means.} For treatment \eqn{a}, let \eqn{q_i} denote
#' the target weights normalized to sum to one among patients receiving
#' \eqn{a}. Write the normalized analysis weights as \eqn{q_i r_i}. Subject
#' to the bounds on the differences in means, stable balancing minimizes
#' \eqn{\sum_i q_i(r_i-1)^2} and entropy balancing minimizes
#' \eqn{\sum_i q_i r_i \log r_i} within each treatment. With equal target
#' weights the former maximizes the effective sample size. A tolerance
#' of 0.05 permits two treatment means to differ by up to 0.10 sample
#' standard deviations. Estimation stops if the solver fails or a bound
#' is exceeded by more than \eqn{10^{-5}} sample standard deviations.
#'
#' Exact entropy balancing uses \pkg{WeightIt}. Stable balancing and
#' approximate entropy balancing use \code{\link[optweight:optweight.svy]{optweight.svy.fit}}
#' with \pkg{osqp} and \pkg{clarabel}, respectively.
#'
#' \strong{Balance of distributions.} Energy balancing minimizes the sum
#' of energy distances between the weighted treatment groups and the full
#' sample, with a quadratic penalty on the weights. This option requires
#' equal target weights and uses \pkg{WeightIt}. Kernel balancing uses the
#' squared maximum mean discrepancy for the Gaussian kernel in place of
#' the energy distance. Both methods require \pkg{osqp} and storage
#' proportional to the square of the sample size. See
#' \code{\link{covariate.balance}} for the definitions of both discrepancies.
#'
#' The default target assigns equal mass to each patient. With unequal
#' \code{target.weights}, the analysis weights already account for the
#' target. Patients with zero target weight receive zero analysis weight.
#'
#' The weights depend on the covariates and treatments of all patients in
#' the current sample. In \code{\link{validate.subgroup}} the training and
#' test samples each have their own weights. Cross-fitting the outcome
#' regression leaves the weights fixed.
#' @return A function of \code{x}, \code{trt} and optional \code{target.weights}
#' returning a vector of analysis weights. Pass the function to \code{weights}
#' in \code{\link{fit.subgroup}}, \code{\link{covariate.balance}} or
#' \code{\link{policy.value}}. The fitting procedure normalizes the weights
#' to have the same total in each treatment group.
#' @references
#' Huling JD and Mak S (2024). Energy balancing of covariate distributions.
#' \doi{10.1515/jci-2022-0029}.
#'
#' Hainmueller J (2012). Entropy balancing for causal effects.
#' \doi{10.1093/pan/mpr025}.
#'
#' Zubizarreta JR (2015). Stable weights that balance covariates for
#' estimation with incomplete outcome data. \doi{10.1080/01621459.2015.1023805}.
#'
#' Wang Y and Zubizarreta JR (2020). Minimal dispersion approximately
#' balancing weights. \doi{10.1093/biomet/asz050}.
#'
#' Kallus N (2020). Generalized optimal matching methods for causal inference,
#' Definition 14 and Proposition 15. \url{https://jmlr.org/papers/v21/19-120.html}.
#' @seealso \link{method_weighting}, \code{\link[WeightIt]{method_energy}},
#' \code{\link[WeightIt]{method_ebal}}
#' @examples
#' if (requireNamespace("WeightIt", quietly = TRUE)) {
#'     x <- cbind(z = c(0, 0, 1, 0, 1, 1))
#'     a <- rep(0:1, each = 3)
#'     balance <- create.balancing.function("ebal")
#'     covariate.balance(x, a, weights = balance)$by.treatment
#' }
#' if (requireNamespace("optweight", quietly = TRUE) &&
#'     requireNamespace("osqp", quietly = TRUE)) {
#'     x <- cbind(z = c(0, 0, 1, 0, 1, 1))
#'     a <- rep(0:1, each = 3)
#'     stable <- create.balancing.function("stable", tol = 0.05)
#'     covariate.balance(x, a, weights = stable)$by.treatment
#' }
#' @export
create.balancing.function <- function(method = c("energy", "ebal", "stable", "kernel"),
                                      formula = NULL, improved = FALSE, lambda = 1e-4,
                                      tol = 0, bandwidth = NULL) {
    method <- match.arg(method)
    moments <- method %in% c("stable", "ebal")
    if (moments && (!missing(improved) || !missing(lambda)))
        stop("improved and lambda are options for energy and kernel balancing")
    if (!moments && !missing(tol))
        stop("tol is an option for stable and entropy balancing")
    if (!is.numeric(tol) || !length(tol) || !is.null(dim(tol)) ||
        any(!is.finite(tol)) || any(tol < 0))
        stop("tol must contain finite nonnegative tolerances")
    if (!is.null(bandwidth)) {
        if (method != "kernel") stop("bandwidth is an option for kernel balancing")
        check_bandwidth(bandwidth)
    }
    if (!is.logical(improved) || length(improved) != 1L || is.na(improved))
        stop("improved must be TRUE or FALSE")
    if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda < 0)
        stop("lambda must be finite and nonnegative")
    force(formula)
    function(x, trt, target.weights = NULL) {
        x <- as.matrix(nuisance_x(x))
        arms <- treatment_levels(trt)
        n <- nrow(x)
        if (length(arms) < 2L || length(trt) != n)
            stop("Supply one treatment per row and at least two treatments")
        a <- match(trt, arms)
        b <- if (is.null(target.weights)) rep(1, n) else
            check_balance_weights(target.weights, n, "target.weights")
        if (method == "energy" && any(b != b[1L]))
            stop("Energy balancing requires equal target weights")
        if (any(tabulate(a[b > 0], length(arms)) == 0L))
            stop("Each treatment must have positive total sampling weight")
        if (!is.null(formula)) x <- score_design(x, formula, NULL)$x
        spread <- apply(x, 2L, stats::sd)
        keep <- spread > 0
        if (moments) limits <- balance_limits(tol, x)[keep]
        if (!any(keep)) {
            # All kernel discrepancies vanish. Equal mass on the eligible
            # observations minimizes the sum of squared analysis weights.
            if (method == "kernel")
                return((b > 0) * tabulate(a)[a] / tabulate(a[b > 0])[a])
            return(b)
        }
        x <- x[, keep, drop = FALSE]
        spread <- spread[keep]
        colnames(x) <- paste0("X", seq_len(ncol(x)))
        if (moments) {
            b <- b / mean(b)
            target <- drop(crossprod(b / sum(b), x))
        }
        if (method == "kernel") {
            w <- balance_kernel(x, spread, a, b, bandwidth, lambda, improved)
        } else if (method == "stable" || (moments && any(limits > 0))) {
            w <- balance_moments(x, a, arms, b, target, limits * spread, method)
        } else {
            if (!requireNamespace("WeightIt", quietly = TRUE))
                stop("Install WeightIt to estimate balancing weights")
            data <- data.frame(treatment = factor(a - 1L), x)
            if (method == "ebal") {
                fit <- WeightIt::weightit(treatment ~ ., data = data, method = "ebal",
                    estimand = "ATE", s.weights = b, solver = "optim", reltol = 1e-14,
                    include.obj = TRUE, keep.mparts = FALSE)
                if (length(fit$obj) != length(arms) ||
                    !all(vapply(fit$obj, function(z) isTRUE(z$convergence == 0), logical(1))))
                    stop("Entropy balancing did not converge")
                w <- fit$weights * b
            } else {
                if (!requireNamespace("osqp", quietly = TRUE))
                    stop("Install osqp for energy balancing")
                fit <- WeightIt::weightit(treatment ~ ., data = data, method = "energy",
                    estimand = "ATE", improved = improved, lambda = lambda,
                    include.obj = TRUE, adaptive_rho = FALSE)
                if (!identical(fit$obj$info$status, "solved"))
                    stop("Energy balancing did not converge")
                w <- fit$weights
            }
        }
        w <- check_balance_weights(w, n, "Estimated weights")
        for (i in seq_along(arms)) {
            v <- w * (a == i)
            if (sum(v) <= 0) stop("Zero total balancing weight for treatment ", arms[i])
            if (moments) {
                difference <- drop(crossprod(v / sum(v), x)) - target
                if (any(abs(difference) > (limits + 1e-5) * spread))
                    stop("Balance outside the specified tolerance for treatment ", arms[i])
            }
        }
        unname(w)
    }
}

balance_limits <- function(tol, x) {
    if (is.null(names(tol))) {
        if (length(tol) == 1L) return(rep(tol, ncol(x)))
        if (length(tol) == ncol(x)) return(tol)
    } else {
        vars <- colnames(x)
        if (is.null(vars)) vars <- paste0("V", seq_len(ncol(x)))
        if (!anyDuplicated(vars) && !anyDuplicated(names(tol)) && setequal(names(tol), vars))
            return(unname(tol[vars]))
    }
    stop("Supply a single tol or one tolerance per expanded covariate with matching names or order")
}

# Use the same target and scale for all arms. optweight's survey interface
# imposes bounds on deviations from a target directly. Scaling to [0,1]
# also accommodates binary columns with arbitrary numeric coding.
balance_moments <- function(x, a, arms, b, target, bounds, method) {
    stable <- method == "stable"
    if (!requireNamespace("optweight", quietly = TRUE))
        stop("Install optweight for stable or approximate entropy balancing")
    if (stable && !requireNamespace("osqp", quietly = TRUE))
        stop("Install osqp for stable balancing")
    if (!stable && !requireNamespace("clarabel", quietly = TRUE))
        stop("Install clarabel for approximate entropy balancing")
    lo <- apply(x, 2L, min)
    span <- apply(x, 2L, max) - lo
    x <- scale(x, center = lo, scale = span)
    target <- unname((target - lo) / span)
    bounds <- unname(bounds / span)
    w <- b
    for (i in seq_along(arms)) {
        rows <- a == i & b > 0
        z <- x[rows, , drop = FALSE]
        sw <- b[rows] / mean(b[rows])
        if (all(abs(drop(crossprod(sw / sum(sw), z)) - target) <= bounds)) next
        if (nrow(z) == 1L)
            stop("Infeasible balance constraints for treatment ", arms[i])
        fit <- balance_moment_fit(z, sw, target, bounds, stable)
        if (stable && !isTRUE(tolower(fit$info$status) == "solved")) {
            # A small within-treatment range can make a feasible target appear
            # unattainable. Rescale the columns and the same bounds together.
            lower <- pmin(apply(z, 2L, min), target)
            width <- pmax(apply(z, 2L, max), target) - lower
            width[width == 0] <- 1
            fit <- balance_moment_fit(scale(z, center = lower, scale = width), sw,
                                      (target - lower) / width, bounds / width, stable,
                                      eps_prim_inf = 1e-8, eps_dual_inf = 1e-8,
                                      adaptive_rho_tolerance = 2, max_iter = 1000000L)
            if (!isTRUE(tolower(fit$info$status) == "solved"))
                stop("No converged solution for treatment ", arms[i],
                     " after rescaling (OSQP status: ", fit$info$status, ").")
        }
        status <- fit$info$status
        if (!(isTRUE(tolower(status) == "solved") || (!stable && isTRUE(status == 2))) ||
            length(fit$w) != nrow(z) || !isTRUE(abs(mean(sw * fit$w) - 1) < 1e-5))
            stop("No converged solution for treatment ", arms[i], ". Check the balance constraints.")
        w[rows] <- b[rows] * fit$w
    }
    w
}

balance_moment_fit <- function(z, sw, target, bounds, stable, ...) {
    withCallingHandlers(
        optweight::optweight.svy.fit(z, targets = target, tols = bounds,
            std.cont = FALSE, std.binary = FALSE, s.weights = sw, min.w = 0,
            norm = if (stable) "l2" else "entropy",
            solver = if (stable) "osqp" else "clarabel", eps_abs = 1e-8, eps_rel = 1e-8, ...),
        warning = function(w) {
            # optweight 1.0 uses the former name of the OSQP polish setting.
            # A failed first attempt may succeed on retry. Report the final
            # solver status with the treatment label if both attempts fail.
            msg <- conditionMessage(w)
            if (grepl("The `polish` argument is deprecated", msg, fixed = TRUE) ||
                (stable && startsWith(tolower(msg), "the optimization failed")))
                invokeRestart("muffleWarning")
        })
}

check_bandwidth <- function(bandwidth) {
    if (!is.numeric(bandwidth) || !is.null(dim(bandwidth)) || length(bandwidth) != 1L ||
        !is.finite(bandwidth) || bandwidth <= 0)
        stop("Supply a finite positive kernel bandwidth")
}

gaussian_kernel <- function(d, bandwidth) {
    if (is.null(bandwidth)) {
        bandwidth <- stats::median(d[d > 0])
        if (is.na(bandwidth)) bandwidth <- 1
    }
    list(K = exp(-0.5 * (d / bandwidth)^2), bandwidth = bandwidth)
}

# In normalized masses, the quadratic term within each arm is K + lambda I.
# An additional sum of pairwise discrepancies contributes k I - 11' in
# treatment space. Solve separate, smaller problems unless arms are coupled.
balance_kernel <- function(x, spread, a, b, bandwidth, lambda, improved) {
    if (!requireNamespace("osqp", quietly = TRUE))
        stop("Install osqp for kernel balancing")
    K <- gaussian_kernel(balance_distances(x, spread), bandwidth)$K
    keep <- b > 0
    if (!all(keep)) K <- K[keep, keep, drop = FALSE]
    target <- drop(K %*% (b[keep] / sum(b)))
    arms <- a[keep]
    k <- max(arms)
    solve_mass <- function(P, q, groups) {
        n <- nrow(P)
        diag(P) <- diag(P) + lambda
        totals <- rep(1, nrow(groups))
        pars <- osqp::osqpSettings(verbose = FALSE, eps_abs = 1e-10, eps_rel = 1e-10,
                                   adaptive_rho_interval = 50L, max_iter = 50000L)
        fit <- osqp::solve_osqp(P, -q, rbind(groups, diag(n)),
                                c(totals, rep(0, n)), c(totals, rep(Inf, n)), pars)
        if (!identical(fit$info$status, "solved") ||
            !isTRUE(all(fit$x >= -1e-8)) || !isTRUE(all(abs(groups %*% fit$x - 1) < 1e-7)))
            stop("Kernel balancing did not converge")
        pmax(fit$x, 0)
    }
    if (improved) {
        groups <- outer(seq_len(k), arms, "==") * 1
        mass <- solve_mass(K * ((k + 1) * crossprod(groups) - 1), target, groups)
    } else {
        mass <- numeric(length(arms))
        for (i in seq_len(k)) {
            j <- which(arms == i)
            mass[j] <- solve_mass(K[j, j, drop = FALSE], target[j], matrix(1, 1L, length(j)))
        }
    }
    w <- numeric(length(a))
    w[keep] <- mass * tabulate(a)[arms]
    w
}
