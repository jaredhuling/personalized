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
    spec <- NULL
    if (is.function(weights)) {
        spec <- attr(weights, "balance.spec", exact = TRUE)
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
    design <- list(weights = w, target = target, target.weights = b)
    design$balance.spec <- spec
    design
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
#' in the comparisons. With a fitted model, \code{"recommended"} gives
#' separate comparisons for each recommended treatment. The original
#' weights are restricted to each subgroup.
#' @param match.id Optional matched set identifiers for a weight function.
#' @param energy If \code{TRUE}, also compute energy distances between the
#' joint covariate distributions. Storage is quadratic in the number of
#' patients in the comparison.
#' @param formula Optional one-sided formula for the covariates to compare,
#' as in \code{\link{create.balancing.function}}. The basis is constructed
#' before restricting the comparison to a subgroup. The weights are unchanged.
#' @param score If \code{TRUE}, assess balance of the covariate functions
#' used to model the benefit score. Linear and angle-based models use the
#' original columns or the expansion of \code{score.formula}. Additive
#' models use the centered basis of each retained term. Treatment indicators
#' and fitted coefficients are excluded. Omit \code{formula} and \code{group}.
#' @param group Optional vector with one group label per covariate column
#' for joint assessment of the columns in each group. A formula defines
#' its own groups.
#' @param kernel If \code{TRUE}, compute the squared maximum mean discrepancy
#' with a Gaussian kernel. A positive number specifies the bandwidth.
#' @details We divide each difference in means by the unweighted sample
#' standard deviation of the covariate among all patients included in the
#' comparison. We use the same denominator before and after weighting and
#' for all treatment pairs. Standardized differences are undefined for a
#' constant covariate. A treatment group with zero total weight has an
#' undefined weighted mean and an effective sample size of zero.
#'
#' For each term, let \eqn{d} be the vector of differences in column means
#' and \eqn{S} the unweighted sample covariance matrix of the columns.
#' The largest absolute standardized mean difference over linear combinations
#' of these columns is \eqn{\sqrt{d^\top S^+ d}}, where \eqn{S^+} is the
#' Moore-Penrose inverse. This comparison depends only on the space spanned
#' by the centered columns. For one column it equals the absolute
#' standardized mean difference. It is undefined for a constant term.
#' Balance of the score terms alone need not imply balance of their products.
#'
#' For stable and entropy weights from \code{\link{create.balancing.function}},
#' the full-sample comparisons include the bounds specified for weighting.
#' Specifying \code{formula} or \code{score} here changes the main tables
#' and leaves the comparisons with these bounds unchanged. A numeric
#' weight vector alone supplies no information about the bounds.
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
#' For the Gaussian kernel \eqn{K_{ij}=\exp\{-D_{ij}^2/(2h^2)\}}, the
#' squared maximum mean discrepancy is \eqn{(u-v)^\top K(u-v)}. The default
#' bandwidth \eqn{h} is the median positive distance in the comparison.
#' When all distances are zero the bandwidth is set to one.
#' @return With \code{subgroup = "recommended"}, a named list indexed by
#' recommended treatment. Each element contains the comparisons below or
#' \code{NULL} for a subgroup with zero target mass. Otherwise a single
#' list with the following components.
#' \item{by.treatment}{Covariate means and differences from the target
#' (treatment minus target). The columns \code{difference} and
#' \code{weighted.difference} give the differences before and after weighting.
#' The columns \code{smd} and \code{weighted.smd} give the corresponding
#' standardized differences. Both comparisons use the same target mean.}
#' \item{pairwise}{Differences in means between treatments
#' (\code{first} minus \code{second}) on the original and standardized scales.}
#' \item{weight.diagnostics}{Number of patients, sum and maximum of the
#' analysis weights and effective sample size by treatment.}
#' \item{constraints}{When available, \code{by.treatment} and \code{pairwise}
#' tables for the columns subject to each type of constraint, or \code{NULL}
#' for an unspecified comparison. The columns \code{tol}, \code{achieved}
#' and \code{within.tol} give the bound, the absolute standardized difference
#' after weighting and whether it is within the bound to numerical precision
#' (\eqn{10^{-5}}). For constant columns the last two entries are undefined.
#' Omitted for subgroup comparisons.}
#' \item{target.mass}{Proportion of the target population in the subgroup.}
#' \item{energy}{If requested, \code{by.treatment} and \code{pairwise}
#' tables of energy distances before and after weighting. A distance is
#' undefined if either distribution has zero mass.}
#' \item{terms}{With \code{score = TRUE}, \code{formula} or \code{group},
#' tables of the rank of each centered term and its largest absolute
#' standardized mean difference before and after weighting, by treatment
#' and for each pair of treatments.}
#' \item{kernel}{If requested, tables as for \code{energy} with the squared
#' maximum mean discrepancy and the bandwidth used.}
#' @references Huling JD and Mak S (2024). Energy balancing of covariate
#' distributions. \doi{10.1515/jci-2022-0029}.
#'
#' Kallus N (2020). Generalized optimal matching methods for causal inference,
#' Definition 14 and Proposition 15. \url{https://jmlr.org/papers/v21/19-120.html}.
#' @section Worked example:
#' Balance relative to a target and between treatments.
#' \code{vignette("balancing_weights", package = "personalized")}.
#' @seealso \link{method_weighting}, \code{\link{create.balancing.function}},
#' \code{\link{plotBalance}}, \code{\link{treatment.weights}},
#' \code{\link{policy.value}}
#' @examples
#' x <- cbind(z = c(0, 0, 1, 0, 1, 1))
#' a <- c(0, 0, 0, 1, 1, 1)
#' w <- c(1, 1, 2, 2, 1, 1)
#' b <- covariate.balance(x, a, weights = w)
#' b$by.treatment
#' b$pairwise
#' covariate.balance(x, a, w, group = "z")$terms$by.treatment
#' @export
covariate.balance <- function(x, trt = NULL, weights = NULL, target.weights = NULL,
                              subgroup = NULL, match.id = NULL, energy = FALSE, formula = NULL,
                              score = FALSE, group = NULL, kernel = FALSE) {
    fitted <- inherits(x, "subgroup_fitted")
    by.rule <- identical(subgroup, "recommended")
    if (!is.logical(score) || length(score) != 1L || is.na(score))
        stop("score must be TRUE or FALSE")
    if ((score || by.rule) && !fitted)
        stop("Supply a fitted model for score = TRUE or subgroup = 'recommended'")
    if (score && (!is.null(formula) || !is.null(group)))
        stop("score = TRUE uses the fitted terms. Omit formula and group.")
    if (!identical(kernel, TRUE) && !identical(kernel, FALSE)) check_bandwidth(kernel)
    if (!is.logical(energy) || length(energy) != 1L || is.na(energy))
        stop("energy must be TRUE or FALSE")
    if (fitted) {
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
    spec <- if (fitted) fit[["balance.spec"]] else design[["balance.spec"]]
    if (is.null(subgroup) && !is.null(spec)) {
        original <- as.matrix(x)
    } else spec <- NULL
    if (score || !is.null(formula) || !is.null(group)) {
        basis <- if (score) balance_score_basis(fit, x) else
            score_design(as.matrix(x), formula, group)
        x <- basis$x
        group <- basis$groups
    }
    if (by.rule) {
        subgroups <- lapply(arms, function(a) {
            use <- fit$recommended.trts == a
            if (!any(design$target.weights[use] > 0)) return(NULL)
            balance_summary(x, trt, arms, design, use, group, energy, kernel)
        })
        return(stats::setNames(subgroups, as.character(arms)))
    }
    if (is.null(subgroup)) subgroup <- rep(TRUE, n)
    if (!is.logical(subgroup) || !is.null(dim(subgroup)) || length(subgroup) != n ||
        anyNA(subgroup) || !any(subgroup)) stop("Supply a nonempty logical subgroup indicator")
    result <- balance_summary(x, trt, arms, design, subgroup, group, energy, kernel)
    if (!is.null(spec))
        result$constraints <- balance_constraints(spec, original, trt, arms, design)
    result
}

# Audit the fitted weights on the design used for calibration. The covariates
# displayed in the main tables may be a different expansion of x.
balance_constraints <- function(spec, x, trt, arms, design) {
    tabulate_bounds <- function(formula, tol, comparison) {
        if (is.null(tol)) return(NULL)
        z <- score_design(x, formula, NULL)$x
        limits <- balance_limits(tol, z)
        d <- balance_summary(z, trt, arms, design, rep(TRUE, nrow(z)),
                             NULL, FALSE, FALSE)[[comparison]]
        d$tol <- rep_len(limits, nrow(d))
        d$achieved <- abs(d$weighted.smd)
        d$within.tol <- d$achieved <= d$tol + 1e-5
        d
    }
    list(by.treatment = tabulate_bounds(spec$target, spec$target.tol, "by.treatment"),
         pairwise = tabulate_bounds(spec$balance, spec$balance.tol, "pairwise"))
}

balance_summary <- function(x, trt, arms, design, subgroup, group, energy, kernel) {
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
    if (!is.null(group))
        result$terms <- balance_terms(x, spread, group, trt, arms, w, b)
    if (energy || !identical(kernel, FALSE)) {
        d <- balance_distances(as.matrix(x), spread)
        if (energy) result$energy <- balance_distance_table(d, trt, arms, w, b)
        if (!identical(kernel, FALSE)) {
            g <- gaussian_kernel(d, if (is.numeric(kernel)) kernel)
            result$kernel <- balance_distance_table(-g$K, trt, arms, w, b)
            result$kernel$bandwidth <- g$bandwidth
        }
    }
    result
}

balance_distances <- function(x, spread) {
    keep <- is.finite(spread) & spread > 0
    if (!any(keep)) return(matrix(0, nrow(x), nrow(x)))
    z <- sweep(x[, keep, drop = FALSE], 2L, spread[keep], "/")
    as.matrix(stats::dist(z))
}

balance_mass <- function(trt, arms, weights, b) {
    mass <- vapply(arms, function(a) {
        v <- weights * (trt == a)
        if (sum(v) > 0) v / sum(v) else rep(NA_real_, length(v))
    }, numeric(length(trt)))
    matrix(mass, nrow = length(trt)) - b / sum(b)
}

# The diagonal compares each treatment to the target. A contrast of
# two columns of delta eliminates the target for a pairwise comparison.
balance_distance_table <- function(d, trt, arms, w, b) {
    pair <- utils::combn(seq_along(arms), 2L)
    distances <- function(weights) {
        delta <- balance_mass(trt, arms, weights, b)
        gram <- -crossprod(delta, d %*% delta)
        s <- diag(gram)
        between <- s[pair[1L, ]] + s[pair[2L, ]] - 2 * gram[t(pair)]
        list(target = pmax(s, 0), pair = pmax(between, 0))
    }
    before <- distances(rep(1, length(trt)))
    after <- distances(w)
    list(by.treatment = data.frame(treatment = arms, distance = before$target,
                                   weighted.distance = after$target),
         pairwise = data.frame(first = arms[pair[1L, ]], second = arms[pair[2L, ]],
                               distance = before$pair, weighted.distance = after$pair))
}
