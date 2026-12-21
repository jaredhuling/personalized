# A balancing design is constructed for the observations in the current
# sample. It has no prediction method for new observations.
check_balance_weights <- function(w, n, name) {
    if (!is.numeric(w) || !is.null(dim(w)) || length(w) != n ||
        any(!is.finite(w)) || any(w < 0) || !is.finite(sum(w)) || sum(w) <= 0)
        stop(name, " must be a vector of finite nonnegative weights with positive total")
    w
}

balance_design <- function(x, trt, weights, target.weights = NULL, match.id = NULL) {
    n <- length(trt)
    if (!is.null(match.id) && (length(match.id) != n || anyNA(match.id) || !is.null(dim(match.id))))
        stop("Supply one match.id per observation")
    if (!is.null(target.weights))
        target.weights <- check_balance_weights(target.weights, n, "target.weights")
    if (is.function(weights)) {
        if (is.null(x)) stop("A balancing weight function requires the covariate matrix")
        if (!is.null(attr(weights, "nuisance")))
            stop("Supply a balancing weight function, not a nuisance model")
        args <- list(x = x, trt = trt)
        formal <- names(formals(weights))
        if ("match.id" %in% formal) args["match.id"] <- list(match.id)
        if ("target.weights" %in% formal && !is.null(target.weights))
            args$target.weights <- target.weights
        weights <- do.call(weights, args)
        if (is.list(weights)) {
            if ("converged" %in% names(weights) && !isTRUE(weights[["converged"]]))
                stop("Balancing weight estimation did not converge")
            if (is.null(weights[["weights"]])) stop("The weight function must return a weights vector")
            if (!is.null(weights[["target.weights"]])) {
                if (!is.null(target.weights)) stop("Specify target.weights only once")
                target.weights <- check_balance_weights(weights[["target.weights"]], n, "target.weights")
            }
            weights <- weights[["weights"]]
        }
    }
    w <- check_balance_weights(weights, n, "weights")
    target <- if (is.null(target.weights)) "population" else "specified"
    b <- if (is.null(target.weights)) rep(1, n) else target.weights
    list(weights = w, target = target, target.weights = b)
}

# Match the scale of inverse weighting with the observed treatment proportions.
# Common scaling also matters for losses with an unnormalized penalty.
training_balance <- function(x, trt, weights, target.weights, match.id) {
    design <- balance_design(x, trt, weights, target.weights, match.id)
    arms <- treatment_levels(trt)
    group <- match(trt, arms)
    w <- design$weights
    for (j in seq_along(arms)) {
        rows <- group == j
        total <- sum(w[rows])
        if (total <= 0) stop("Zero total balancing weight for treatment ", arms[j])
        w[rows] <- length(trt) * (w[rows] / total)
    }
    design$weights <- w
    design$diagnostics <- weight_diagnostics(trt, arms, w)
    design
}

weight_diagnostics <- function(trt, arms, w) {
    do.call(rbind, lapply(arms, function(a) {
        v <- w[trt == a]
        total <- sum(v)
        data.frame(treatment = a, n = length(v), total = total,
                   max = if (length(v)) max(v) else NA_real_,
                   ess = if (total > 0) 1 / sum((v / total)^2) else 0,
                   stringsAsFactors = FALSE)
    }))
}

# Predictors in a subgroup are compared on the same scale before and after
# weighting. Retain the unstandardized differences for constant columns.
balance_table <- function(variables, spread, before, after, ref.before, ref.after) {
    d0 <- before - ref.before
    d1 <- after - ref.after
    scale <- spread
    scale[is.na(scale) | scale == 0] <- NA_real_
    data.frame(variable = variables, sd = spread, difference = d0, weighted.difference = d1,
               smd = d0 / scale, weighted.smd = d1 / scale, stringsAsFactors = FALSE)
}

#' Covariate balance within and between treatment groups
#'
#' @description Compares covariate means in each treatment group with the
#' target means and with the means in each of the other treatment groups.
#' @param x A numeric covariate matrix or a model fitted by
#' \code{\link{fit.subgroup}} with \code{retcall = TRUE}. A fitted model
#' supplies the covariates, treatments, analysis weights and target weights.
#' @param trt Treatment received by each patient when \code{x} is a matrix.
#' @param weights Nonnegative weights for the treatments received or a
#' function as in \code{\link{fit.subgroup}}. The default gives each patient
#' equal weight. For a fitted model we use the stored analysis weights.
#' @param target.weights Nonnegative weights defining the target covariate
#' distribution. The default gives each patient equal mass in the target.
#' @param subgroup Optional logical vector indicating the patients to include
#' in the comparisons. We restrict the original weights to the subgroup.
#' @param match.id Optional matched set identifiers for a weight function.
#' @param energy If \code{TRUE}, also compute energy distances between the
#' joint covariate distributions. Storage is quadratic in the number of
#' patients in the comparison.
#' @param formula Optional one-sided formula for the covariates to compare,
#' as in \code{\link{create.balancing.function}}. The basis is constructed
#' before restricting the comparison to a subgroup. The weights are unchanged.
#' @details We divide each difference in means by the unweighted sample
#' standard deviation of the covariate among all patients included in the
#' comparison. We use the same denominator before and after weighting and
#' for all treatment pairs. Standardized differences are undefined for a
#' constant covariate. A treatment group with zero total weight has an
#' undefined weighted mean and an effective sample size of zero.
#'
#' Balance in the full sample need not hold within a subgroup.
#' For balance among patients who received the recommended treatment
#' relative to the corresponding target group, see \code{balance} in
#' \code{\link{policy.value}}. To assess
#' balance within a recommendation group, set \code{subgroup} to the
#' indicator of that recommendation.
#'
#' For two vectors of masses \eqn{u} and \eqn{v}, each normalized to sum
#' to one, the empirical energy distance is
#' \eqn{-(u-v)^\top D(u-v)}. Each entry of \eqn{D} is the Euclidean
#' distance between two patients after scaling each nonconstant covariate
#' by its sample standard deviation. A distance of zero indicates identical
#' empirical distributions of the covariates included in the comparison.
#' @return A list with the following components.
#' \item{by.treatment}{Covariate means and differences from the target
#' (treatment minus target). The columns \code{difference} and
#' \code{weighted.difference} give the differences before and after weighting.
#' The columns \code{smd} and \code{weighted.smd} give the corresponding
#' standardized differences. Both comparisons use the same target mean.}
#' \item{pairwise}{Differences in means between treatments
#' (\code{first} minus \code{second}) on the original and standardized scales.}
#' \item{weight.diagnostics}{Number of patients, sum and maximum of the
#' analysis weights and effective sample size by treatment.}
#' \item{target.mass}{Proportion of the target population in the subgroup.}
#' \item{energy}{If requested, \code{by.treatment} and \code{pairwise}
#' tables of energy distances before and after weighting. A distance is
#' undefined if either distribution has zero mass.}
#' @references Huling JD and Mak S (2024). Energy balancing of covariate
#' distributions. \doi{10.1515/jci-2022-0029}.
#' @seealso \link{method_weighting}, \code{\link{create.balancing.function}},
#' \code{\link{treatment.weights}},
#' \code{\link{policy.value}}
#' @examples
#' x <- cbind(z = c(0, 0, 1, 0, 1, 1))
#' a <- c(0, 0, 0, 1, 1, 1)
#' w <- c(1, 1, 2, 2, 1, 1)
#' b <- covariate.balance(x, a, weights = w)
#' b$by.treatment
#' b$pairwise
#' @export
covariate.balance <- function(x, trt = NULL, weights = NULL, target.weights = NULL,
                              subgroup = NULL, match.id = NULL, energy = FALSE, formula = NULL) {
    if (!is.logical(energy) || length(energy) != 1L || is.na(energy))
        stop("energy must be TRUE or FALSE")
    if (inherits(x, "subgroup_fitted")) {
        if (!is.null(trt) || !is.null(weights) || !is.null(target.weights) || !is.null(match.id))
            stop("A fitted model supplies its own treatments, weights and target")
        fit <- x
        if (is.null(fit$call$x) || is.null(fit$weights))
            stop("Supply a model fitted with retcall = TRUE or the original covariates and weights")
        if (identical(fit$target, "overlap") && is.null(fit$target.weights))
            stop("Refit to retain the overlap target or supply the target weights with the covariates")
        x <- fit$call$x
        trt <- fit$trt.received
        weights <- fit$weights
        target.weights <- fit$target.weights
    }
    x <- nuisance_x(x)
    n <- nrow(x)
    arms <- treatment_levels(trt)
    if (length(trt) != n || length(arms) < 2L)
        stop("Supply one treatment per row and at least two treatments")
    if (is.null(weights)) weights <- rep(1, n)
    design <- balance_design(x, trt, weights, target.weights, match.id)
    if (is.null(subgroup)) subgroup <- rep(TRUE, n)
    if (!is.logical(subgroup) || !is.null(dim(subgroup)) || length(subgroup) != n ||
        anyNA(subgroup) || !any(subgroup)) stop("Supply a nonempty logical subgroup indicator")
    if (!is.null(formula)) x <- score_design(as.matrix(x), formula, NULL)$x
    x <- x[subgroup, , drop = FALSE]
    trt <- trt[subgroup]
    w <- design$weights[subgroup]
    b <- design$target.weights[subgroup]
    if (sum(b) <= 0) stop("The subgroup has zero target weight")

    p <- ncol(x)
    vars <- colnames(x)
    if (is.null(vars)) vars <- paste0("V", seq_len(p))
    spread <- vapply(seq_len(p), function(j) stats::sd(x[, j]), numeric(1))
    average <- function(w) {
        if (sum(w) == 0) return(rep(NA_real_, p))
        as.numeric(crossprod(x, w / sum(w)))
    }
    target <- average(b)
    k <- length(arms)
    before <- after <- matrix(NA_real_, nrow = p, ncol = k)
    per.arm <- vector("list", k)
    for (j in seq_along(arms)) {
        rows <- trt == arms[j]
        before[, j] <- average(as.numeric(rows))
        after[, j] <- average(w * rows)
        per.arm[[j]] <- data.frame(treatment = arms[j], target.mean = target,
                                   mean = before[, j], weighted.mean = after[, j],
                                   balance_table(vars, spread, before[, j], after[, j],
                                                 target, target), stringsAsFactors = FALSE)
    }
    pairs <- utils::combn(seq_len(k), 2L, function(pair) {
        i <- pair[1L]
        j <- pair[2L]
        data.frame(first = arms[i], second = arms[j],
                   balance_table(vars, spread, before[, i], after[, i], before[, j], after[, j]),
                   stringsAsFactors = FALSE)
    }, simplify = FALSE)
    result <- list(by.treatment = do.call(rbind, per.arm), pairwise = do.call(rbind, pairs),
         weight.diagnostics = weight_diagnostics(trt, arms, w),
         target.mass = sum(b) / sum(design$target.weights))
    if (energy) result$energy <- balance_energy(as.matrix(x), spread, trt, arms, w, b)
    result
}

# For normalized empirical masses u and v the energy distance is
# -(u - v)' D (u - v), where D is the matrix of Euclidean distances.
balance_energy <- function(x, spread, trt, arms, w, b) {
    keep <- is.finite(spread) & spread > 0
    d <- if (any(keep)) {
        z <- sweep(x[, keep, drop = FALSE], 2L, spread[keep], "/")
        as.matrix(stats::dist(z))
    } else matrix(0, nrow(x), nrow(x))
    pair <- utils::combn(seq_along(arms), 2L)
    distances <- function(weights) {
        mass <- vapply(arms, function(a) {
            v <- weights * (trt == a)
            if (sum(v) > 0) v / sum(v) else rep(NA_real_, length(v))
        }, numeric(nrow(x)))
        mass <- matrix(mass, nrow = nrow(x))
        delta <- mass - b / sum(b)
        gram <- -crossprod(delta, d %*% delta)
        s <- diag(gram)
        between <- s[pair[1L, ]] + s[pair[2L, ]] - 2 * gram[t(pair)]
        list(target = pmax(s, 0), pair = pmax(between, 0))
    }
    before <- distances(rep(1, nrow(x)))
    after <- distances(w)
    list(by.treatment = data.frame(treatment = arms, distance = before$target,
                                   weighted.distance = after$target),
         pairwise = data.frame(first = arms[pair[1L, ]], second = arms[pair[2L, ]],
                               distance = before$pair, weighted.distance = after$pair))
}
