#' Energy and entropy balancing weights
#'
#' @description Creates a function for estimating balancing weights in a
#' sample with two or more treatments using \code{\link[WeightIt]{weightit}}.
#' @param method \code{"energy"} for energy balancing or \code{"ebal"} for
#' entropy balancing.
#' @param formula Optional one-sided formula for the covariates to balance.
#' The default includes all columns of \code{x}. For example,
#' \code{~ age * stage + I(age^2)} includes age, stage, their product and
#' squared age. The terms have the same specification as \code{score.formula}
#' in \code{\link{fit.subgroup}} and can differ from those in the benefit score.
#' @param improved With energy balancing, include the pairwise energy
#' distances between treatment groups in the objective.
#' @param lambda Nonnegative penalty on weight variability for energy
#' balancing, on the scale used by \pkg{WeightIt}.
#' @details Energy balancing minimizes a sum of energy distances between
#' the weighted covariate distribution in each treatment group and the
#' empirical distribution in the full sample, with a quadratic penalty on
#' the weights. The calculation requires storage proportional to the square
#' of the sample size. This option requires \pkg{osqp} and equal target weights.
#'
#' Entropy balancing equates the weighted means of the specified covariates
#' in each treatment group to the target means. By default each patient has
#' equal mass in the target population. With \code{target.weights} we use
#' these weights as sampling weights and include them once in the analysis
#' weights. A patient with zero target weight receives zero analysis weight.
#' The constraints may be infeasible if the treatment groups have little
#' overlap. Estimation stops if the solver fails or a difference from a
#' target mean exceeds \eqn{10^{-5}} sample standard deviations.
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
#' @seealso \link{method_weighting}, \code{\link[WeightIt]{method_energy}},
#' \code{\link[WeightIt]{method_ebal}}
#' @examples
#' if (requireNamespace("WeightIt", quietly = TRUE)) {
#'     x <- cbind(z = c(0, 0, 1, 0, 1, 1))
#'     a <- rep(0:1, each = 3)
#'     balance <- create.balancing.function("ebal")
#'     covariate.balance(x, a, weights = balance)$by.treatment
#' }
#' @export
create.balancing.function <- function(method = c("energy", "ebal"), formula = NULL,
                                      improved = FALSE, lambda = 1e-4) {
    method <- match.arg(method)
    if (method == "ebal" && (!missing(improved) || !missing(lambda)))
        stop("improved and lambda are options for energy balancing")
    if (!is.logical(improved) || length(improved) != 1L || is.na(improved))
        stop("improved must be TRUE or FALSE")
    if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda < 0)
        stop("lambda must be finite and nonnegative")
    force(formula)
    function(x, trt, target.weights = NULL) {
        if (!requireNamespace("WeightIt", quietly = TRUE))
            stop("Install WeightIt to estimate balancing weights")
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
        if (!any(spread > 0)) return(b)
        x <- x[, spread > 0, drop = FALSE]
        colnames(x) <- paste0("X", seq_len(ncol(x)))
        data <- data.frame(treatment = factor(a - 1L), x)
        if (method == "energy") {
            if (!requireNamespace("osqp", quietly = TRUE))
                stop("Install osqp for energy balancing")
            fit <- WeightIt::weightit(treatment ~ ., data = data, method = "energy",
                estimand = "ATE", improved = improved, lambda = lambda,
                include.obj = TRUE, adaptive_rho = FALSE)
            if (!identical(fit$obj$info$status, "solved"))
                stop("Energy balancing did not converge")
            w <- fit$weights
        } else {
            b <- b / mean(b)
            fit <- WeightIt::weightit(treatment ~ ., data = data, method = "ebal",
                estimand = "ATE", s.weights = b, solver = "optim", reltol = 1e-14,
                include.obj = TRUE, keep.mparts = FALSE)
            if (length(fit$obj) != length(arms) ||
                !all(vapply(fit$obj, function(z) isTRUE(z$convergence == 0), logical(1))))
                stop("Entropy balancing did not converge")
            w <- fit$weights * b
        }
        w <- check_balance_weights(w, n, "Estimated weights")
        target <- drop(crossprod(b / sum(b), x))
        for (i in seq_along(arms)) {
            v <- w * (a == i)
            if (sum(v) <= 0) stop("Zero total balancing weight for treatment ", arms[i])
            if (method == "ebal") {
                difference <- drop(crossprod(v / sum(v), x)) - target
                if (any(abs(difference) > 1e-5 * spread[spread > 0]))
                    stop("Entropy balancing did not attain the target means for treatment ", arms[i])
            }
        }
        unname(w)
    }
}
