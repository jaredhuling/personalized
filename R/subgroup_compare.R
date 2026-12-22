#' Differences in treatment effects across prespecified subgroups
#'
#' @description Estimates the mean outcome difference between two treatments
#' within each subgroup and compares these effects with the effect in a
#' reference subgroup. Subgroups may overlap.
#'
#' @inheritParams policy.value
#' @param subgroups Named list of logical membership indicators, or a logical
#' matrix or data frame with one named column per subgroup. Each indicator
#' has one entry per evaluation observation. A factor specifies mutually
#' exclusive subgroups, one for each observed level. Supply at least two
#' nonempty subgroups defined by baseline covariates.
#' @param treatment,comparator Treatment levels defining the effect, in the
#' order \code{treatment} minus \code{comparator}. With two treatments,
#' omitting both gives the second level minus the first. With three or
#' more treatments specify both levels.
#' @param reference Name of the reference subgroup. The default is the first
#' subgroup or the first observed factor level in factor level order.
#' @param outcome.mean Optional treatment-specific outcome predictions, an
#' independently fitted outcome regression or a cross-fitting function as
#' in \code{\link{policy.value}}. By default estimation is unaugmented.
#' @param conf.level Confidence level for pointwise subgroup intervals
#' and for the comparisons with the reference subgroup. Use \code{NULL}
#' for point estimates alone.
#' @param adjust With \code{"bonferroni"}, divide the nominal error
#' probability by the number of comparisons with the reference subgroup.
#' With \code{"none"}, report pointwise intervals for these comparisons.
#'
#' @details For treatments \eqn{a} and \eqn{b} and subgroup indicator
#' \eqn{S_g(X)}, the estimand is
#' \eqn{\Delta_g = E\{Y(a)-Y(b) \mid S_g(X)=1\}} in the target population.
#' Each comparison estimates \eqn{\Delta_g-\Delta_r}, where \eqn{r} denotes
#' the reference subgroup. The same treatment contrast applies to all
#' subgroups. The two treatments can be selected from a larger set.
#'
#' Subgroup definitions, cutoffs, treatments and the reference subgroup are
#' specified independently of the evaluation data. The identification and
#' inference conditions in \code{\link{policy.value}} apply within each
#' subgroup. Both treatments must be observed in each subgroup. With
#' balancing weights each must have positive total weight. The number of
#' subgroups is fixed and each has positive probability in the target
#' population. Intervals for differences require nonzero asymptotic variance.
#'
#' We fit nuisance models once per training fold using the evaluation sample
#' and use the same omitted observations for all subgroups. Balancing weights
#' are computed once for the full evaluation sample and normalized separately
#' within each subgroup and treatment. Balance in the full sample need not
#' imply balance in a subgroup.
#'
#' With assignment probabilities, let \eqn{D_i} denote the difference
#' between patient \eqn{i}'s contributions for treatments \eqn{a} and
#' \eqn{b} in \code{\link{policy.value}}. For subgroup size \eqn{n_g},
#' the estimate is the subgroup mean of \eqn{D_i}. The covariance estimate
#' is the cross-product of the matrix with entries
#' \eqn{S_{ig}(D_i-\widehat{\Delta}_g)/\sqrt{n_g(n_g-1)}}.
#' See Wei et al. (2023), equation (8), for the subgroup influence function
#' for a binary outcome. With augmented balancing weights, we take separate
#' cross-products for the residual and covariate terms in
#' \code{\link{policy.value}}. The latter enter only for population
#' inference. Observations outside a subgroup contribute zero to its column.
#' We subtract the reference column before calculating the variance of
#' each difference.
#'
#' @return A list with the following components.
#' \item{effects}{Subgroup names, sample sizes, fractions of total target
#' mass, estimated treatment effects, standard errors and pointwise intervals.}
#' \item{comparisons}{Differences in effects relative to the reference
#' subgroup with standard errors and confidence limits. Both tables give
#' the reason for an unavailable interval in \code{interval.unavailable}.}
#' \item{effect.vcov, vcov}{Covariance matrices of the subgroup effects and
#' of the differences, respectively. Rows and columns for unavailable
#' intervals are \code{NA}.}
#' \item{overlap}{Counts of patients belonging to each pair of subgroups.}
#' \item{treatment, comparator, reference}{Treatment labels and reference subgroup.}
#' \item{diagnostics, balance}{Agreement diagnostics and optional balance
#' tables by subgroup. Within each subgroup \code{rule} assigns
#' \code{treatment} to all patients and \code{comparator} assigns the other
#' treatment.}
#' \item{augmented, foldid}{Outcome augmentation indicator and fold labels
#' for nuisance estimation in the evaluation sample.}
#' \item{inference, conf.level, adjust}{Inference method, confidence level
#' and multiplicity adjustment.}
#' @references Wei W, Petersen M, van der Laan MJ, Zheng Z, Wu C and
#' Wang J (2023). Efficient targeted learning of heterogeneous treatment
#' effects for multiple subgroups. \doi{10.1111/biom.13800}.
#' @section Worked example:
#' Differences in treatment effects across overlapping subgroups.
#' \code{vignette("treatment_rule_evaluation", package = "personalized")}.
#' @seealso \code{\link{policy.compare}}, \code{\link{policy.value}},
#' \code{\link{subgroup.effects}}
#' @examples
#' a <- rep(0:1, 6)
#' x <- rep(-1:1, each = 4)
#' y <- c(3, 2, 5, 1, 4, 3, 4, 5, 2, 6, 3, 5)
#' groups <- list(lower = x <= 0, upper = x >= 0)
#' result <- subgroup.compare(y, a, groups, pi.x = 0.5)
#' result$effects
#' result$comparisons
#' result$overlap
#' @export
subgroup.compare <- function(y, trt, subgroups, treatment = NULL, comparator = NULL,
                             pi.x = NULL, outcome.mean = NULL, reference = NULL,
                             conf.level = 0.95, newx = NULL, weights = NULL,
                             target.weights = NULL, match.id = NULL, balance = FALSE,
                             inference = c("auto", "population", "conditional"),
                             adjust = c("bonferroni", "none")) {
    inference <- match.arg(inference)
    adjust <- match.arg(adjust)
    n <- length(trt)
    membership <- subgroup_membership(subgroups, n)
    labels <- colnames(membership)
    if (is.null(reference)) reference <- labels[1L]
    if (!is.character(reference) || length(reference) != 1L || !reference %in% labels)
        stop("reference must name one subgroup")
    ref <- match(reference, labels)
    arms <- treatment_levels(trt)
    if (length(arms) == 2L && is.null(treatment) && is.null(comparator)) {
        treatment <- arms[2L]
        comparator <- arms[1L]
    }
    rules <- list(rule = treatment, comparator = comparator)
    valid <- vapply(rules, function(a)
        is.atomic(a) && is.null(dim(a)) && length(a) == 1L && !is.na(a) && a %in% arms, logical(1))
    if (!all(valid) || as.character(treatment) == as.character(comparator))
        stop("Specify two distinct observed treatment levels for treatment and comparator")
    inputs <- policy_inputs(y, trt, rules, pi.x, outcome.mean, conf.level, newx, weights,
                            target.weights, match.id, inference)
    k <- length(labels)
    cols <- rows <- vector("list", k)
    diagnostics <- stats::setNames(vector("list", k), labels)
    tables <- if (!identical(balance, FALSE)) diagnostics
    reasons <- rep(NA_character_, k)
    received <- as.character(trt)
    for (j in seq_len(k)) {
        idx <- which(membership[, j])
        for (a in rules) {
            if (!any(received[idx] == as.character(a) & inputs$design$weights[idx] > 0))
                stop("Subgroup '", labels[j], "' has no positive weight for treatment ", as.character(a))
        }
        ev <- policy_subset(inputs, idx, balance)
        pair <- policy_contrast(ev, "rule", "comparator")
        ci <- pair$interval
        if (is.null(ci$interval.unavailable)) {
            # Keep the two variance components on separate sets of rows.
            population <- inputs$balanced && inference == "population"
            column <- numeric(if (population) 2 * n else n)
            column[if (population) c(idx, n + idx) else idx] <- ci$contributions
            cols[[j]] <- column
        } else reasons[j] <- ci$interval.unavailable
        rows[[j]] <- data.frame(subgroup = labels[j], n = length(idx), target.mass = ev$design$mass,
            estimate = pair$estimate, std.error = ci$std.error, lower = ci$conf.int[[1L]],
            upper = ci$conf.int[[2L]], interval.unavailable = reasons[j], stringsAsFactors = FALSE)
        diagnostics[[j]] <- ev$diagnostics
        if (!is.null(tables)) tables[[j]] <- ev$balance
    }
    effects <- do.call(rbind, rows)
    effect.vcov <- policy_covariance(cols, labels)
    others <- seq_len(k)[-ref]
    comparisons <- if (adjust == "bonferroni") k - 1L else 1L
    for (j in others) {
        estimate <- effects$estimate[j] - effects$estimate[ref]
        se <- NA_real_
        reason <- NULL
        if (is.na(reasons[j]) && is.na(reasons[ref])) {
            cols[[j]] <- cols[[j]] - cols[[ref]]
            se <- sqrt(sum(cols[[j]]^2))
        } else reason <- if (!is.na(reasons[ref])) reasons[ref] else reasons[j]
        ci <- policy_limits(estimate, se, conf.level, comparisons, reason)
        if (!is.null(ci$interval.unavailable)) {
            cols[j] <- list(NULL)
            reasons[j] <- ci$interval.unavailable
        }
        rows[[j]] <- data.frame(subgroup = labels[j], reference = reference, estimate = estimate,
            std.error = ci$std.error, lower = ci$conf.int[[1L]], upper = ci$conf.int[[2L]],
            interval.unavailable = reasons[j], stringsAsFactors = FALSE, row.names = NULL)
    }
    list(effects = effects, comparisons = do.call(rbind, rows[others]), effect.vcov = effect.vcov,
         vcov = policy_covariance(cols[others], labels[others]), overlap = crossprod(membership),
         treatment = treatment, comparator = comparator, reference = reference,
         diagnostics = diagnostics, balance = tables, augmented = !is.null(inputs$nuisance$u),
         foldid = inputs$nuisance$foldid, inference = inference, conf.level = conf.level, adjust = adjust)
}

subgroup_membership <- function(groups, n) {
    if (is.factor(groups)) {
        labels <- levels(droplevels(groups))
        groups <- stats::setNames(lapply(labels, function(z) groups == z), labels)
    }
    if (is.list(groups)) {
        valid <- vapply(groups, function(g)
            is.logical(g) && is.null(dim(g)) && length(g) == n, logical(1))
        if (!all(valid)) stop("Supply a logical indicator per observation for each subgroup")
        labels <- names(groups)
        groups <- do.call(cbind, unname(as.list(groups)))
        if (length(labels)) colnames(groups) <- labels
    }
    labels <- colnames(groups)
    if (!is.matrix(groups) || !is.logical(groups) || nrow(groups) != n || ncol(groups) < 2L ||
        is.null(labels) || anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels))
        stop("Supply at least two logical subgroup indicators with distinct, nonempty names")
    if (anyNA(groups) || any(colSums(groups) == 0L))
        stop("Subgroups must be nonempty with no missing membership indicators")
    groups
}
