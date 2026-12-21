# One row per combination of fitting procedure and penalty. The full names
# are also used for prediction and for replaying a fit during validation.
score_catalogue <- local({
    entry <- function(id, loss, model, arms, penalty = "", screen = "", flip = FALSE) {
        alpha <- NA_real_
        if (model == "linear" || model == "multivariate") {
            penalty <- if (model == "linear") c("lasso", "ridge", "elastic_net") else
                c("group_lasso", "ridge", "group_net")
            alpha <- c(1, 0, 0.5)
        }
        if (model == "angle" && penalty == "group_lasso") {
            penalty <- c("group_lasso", "group_net")
            alpha <- c(1, 0.5)
        }
        methods <- if (arms == "3+" || startsWith(loss, "owl_")) "weighting" else "both"
        data.frame(loss, model, penalty, screen, flip, arms, methods, id, alpha,
                   correction = loss %in% c("logistic", "poisson") && model != "gam",
                   formula = model == "angle" && penalty[1L] == "group_lasso",
                   stringsAsFactors = FALSE)
    }
    rbind(
        entry("sq_loss_lasso", "squared", "linear", "2+"),
        entry("logistic_loss_lasso", "logistic", "linear", "2+"),
        entry("poisson_loss_lasso", "poisson", "linear", "2+"),
        entry("cox_loss_lasso", "cox", "linear", "2+"),
        entry("owl_logistic_loss_lasso", "owl_logistic", "linear", "2+"),
        entry("owl_logistic_flip_loss_lasso", "owl_logistic", "linear", "2", flip = TRUE),
        entry("owl_hinge_loss", "owl_hinge", "svm", "2"),
        entry("owl_hinge_flip_loss", "owl_hinge", "svm", "2", flip = TRUE),
        entry("sq_loss_lasso_gam", "squared", "gam", "2", screen = "lasso"),
        entry("poisson_loss_lasso_gam", "poisson", "gam", "2", screen = "lasso"),
        entry("logistic_loss_lasso_gam", "logistic", "gam", "2", screen = "lasso"),
        entry("sq_loss_gam", "squared", "gam", "2+", screen = "none"),
        entry("poisson_loss_gam", "poisson", "gam", "2+", screen = "none"),
        entry("logistic_loss_gam", "logistic", "gam", "2+", screen = "none"),
        entry("owl_logistic_loss_gam", "owl_logistic", "gam", "2", screen = "none"),
        entry("owl_logistic_flip_loss_gam", "owl_logistic", "gam", "2", screen = "none", flip = TRUE),
        entry("owl_logistic_loss_lasso_gam", "owl_logistic", "gam", "2", screen = "lasso"),
        entry("owl_logistic_flip_loss_lasso_gam", "owl_logistic", "gam", "2", screen = "lasso", flip = TRUE),
        entry("sq_loss_xgboost", "squared", "xgboost", "2"),
        entry("logistic_loss_xgboost", "logistic", "xgboost", "2"),
        entry("poisson_loss_xgboost", "poisson", "xgboost", "2"),
        entry("sq_loss_angle", "squared", "multivariate", "3+"),
        entry("sq_loss_rd_angle", "squared", "angle", "3+", "ridge"),
        entry("sq_loss_group_angle", "squared", "angle", "3+", "group_lasso"),
        entry("logistic_loss_angle", "logistic", "angle", "3+", "ridge"),
        entry("poisson_loss_angle", "poisson", "angle", "3+", "ridge"),
        entry("logistic_loss_group_angle", "logistic", "angle", "3+", "group_lasso"),
        entry("poisson_loss_group_angle", "poisson", "angle", "3+", "group_lasso"),
        entry("custom", "custom", "custom", "2")
    )
})

all_losses <- unique(score_catalogue$id)

check_selection <- function(select) {
    if (!is.null(select) && !identical(select, "all") &&
        (!is.logical(select) || length(select) != 1L || is.na(select)))
        stop("select must be FALSE, TRUE or 'all'")
}

check_score_design <- function(n.trts, method, weights, target, correction) {
    if (!is.null(weights)) {
        if (method != "weighting")
            stop("Balancing weights require method = 'weighting'. A-learning requires probabilities.")
        if (target != "population") stop("Use target.weights to specify the target of balancing weights")
        if (identical(correction, "zero"))
            stop("correction = 'zero' requires assignment probabilities. Use the pilot correction with balancing weights.")
    }
    if (method == "a_learning") {
        if (!is.null(n.trts) && n.trts > 2L)
            stop("A-learning requires two treatments. Use weighting for multiple treatments.")
        if (target == "overlap") stop("Overlap weights require method = 'weighting'")
    }
}

#' Available benefit score models and penalties
#'
#' @description Lists compatible specifications for \code{\link{fit.subgroup}}
#' without estimating weights, fitting a model or using the outcome.
#' @param trt Treatment vector. Unused factor levels are omitted.
#' @param n.trts Alternatively, the number of treatments. Omit both arguments
#' to list the options for any number of treatments.
#' @param loss Short loss name or a full name from \link{personalized_methods}.
#' @param model,penalty,screen,flip,select Model, penalty, linear screening,
#' reversal of treatment labels and additive model selection as in
#' \code{\link{fit.subgroup}}. A null argument leaves the choice unrestricted.
#' @param method Method of adjustment for treatment assignment.
#' @param weights A vector or function indicating the use of balancing weights.
#' Only the presence of this argument is used.
#' @param target Target population for propensity score weighting.
#' @param correction Restrict the results to fits supporting the specified
#' linear augmentation, \code{"pilot"} or \code{"zero"}.
#' @param score.formula,group As in \code{\link{fit.subgroup}}. Either
#' argument restricts the results to scalar angle fits with group penalties.
#' @param alpha Mixing parameter for the elastic net. Linear and multivariate
#' fits allow values from zero (ridge) to one (lasso or group lasso).
#' For scalar group penalties use a positive value up to one.
#' For scalar ridge fits specify \code{penalty = "ridge"} and omit \code{alpha}.
#' @return A data frame with one row per compatible model and penalty.
#' \code{id} is the full loss name. \code{arms} gives the number of
#' treatments and \code{methods} indicates whether both weighting and
#' A-learning are available for two treatments. Only weighting is available
#' for three or more treatments. \code{alpha} gives the mixing parameter
#' used by default for the indicated penalty or the supplied value.
#' \code{correction} and \code{formula} indicate support for linear
#' augmentation and \code{score.formula}. Empty strings indicate inapplicable
#' options. A valid design with no matching models gives zero rows.
#' @examples
#' score.options(n.trts = 3, loss = "logistic")[c("model", "penalty", "id")]
#' score.options(n.trts = 3, loss = "squared", penalty = "group_lasso")
#' score.options(n.trts = 2, method = "a_learning", model = "gam")
#' @seealso \link{personalized_methods}, \code{\link{fit.subgroup}}
#' @export
score.options <- function(trt = NULL, n.trts = NULL, loss = NULL, model = NULL,
                          penalty = NULL, method = c("weighting", "a_learning"),
                          screen = NULL, flip = NULL, select = NULL, weights = NULL,
                          target = c("population", "overlap"), correction = NULL,
                          score.formula = NULL, group = NULL, alpha = NULL) {
    method <- match.arg(method)
    target <- match.arg(target)
    if (!is.null(correction)) correction <- match.arg(correction, c("pilot", "zero"))
    if (!is.null(trt)) {
        if (!is.null(n.trts)) stop("Supply trt or n.trts, not both")
        n.trts <- length(treatment_levels(trt))
    }
    if (!is.null(n.trts) && (!is.numeric(n.trts) || length(n.trts) != 1L ||
        !is.finite(n.trts) || n.trts < 2 || n.trts != floor(n.trts)))
        stop("n.trts must be an integer of at least two")
    check_score_design(n.trts, method, weights, target, correction)
    tab <- score_catalogue
    if (method == "a_learning") {
        tab <- tab[tab$methods == "both", ]
        n.trts <- 2L
    }
    if (!is.null(n.trts)) {
        arms <- if (n.trts == 2L) "2" else "3+"
        tab <- tab[tab$arms %in% c(arms, "2+"), ]
        tab$arms <- arms
    }
    if ((!is.null(n.trts) && n.trts > 2L) || !is.null(weights) || target == "overlap")
        tab$methods <- "weighting"
    if (!is.null(correction)) tab <- tab[tab$correction, ]
    if (!is.null(group) && !is.null(score.formula))
        stop("score.formula defines the groups. Omit group.")
    if (!is.null(group) || !is.null(score.formula)) tab <- tab[tab$formula, ]
    if (!is.null(select)) {
        check_selection(select)
        tab <- tab[tab$model == "gam", ]
    }
    if (!is.null(flip)) {
        if (!is.logical(flip) || length(flip) != 1L || is.na(flip))
            stop("flip must be TRUE or FALSE")
        tab <- tab[tab$flip == flip, ]
    }
    if (length(loss) == 1L && loss %in% all_losses) {
        tab <- tab[tab$id == loss, ]
        loss <- NULL
    }
    fields <- list(loss = loss, model = model, penalty = penalty, screen = screen)
    for (field in names(fields)) {
        key <- fields[[field]]
        if (is.null(key)) next
        choices <- setdiff(unique(score_catalogue[[field]]), "")
        if (!is.character(key) || length(key) != 1L || !key %in% choices)
            stop("Unknown ", field, ". Choose from ", paste(choices, collapse = ", "), ".")
        tab <- tab[tab[[field]] == key, ]
    }
    if (!is.null(alpha)) {
        if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1)
            stop("alpha must be between zero and one")
        tab <- tab[!is.na(tab$alpha) & (tab$alpha == alpha |
                     (tab$alpha == 0.5 & alpha > 0 & alpha < 1)), ]
        if (nrow(tab)) tab$alpha <- alpha
    }
    rownames(tab) <- NULL
    tab
}

# The mixing parameter distinguishes penalties with the same full name.
# The underlying fit retains it even with retcall = FALSE.
score_alpha <- function(fit) {
    if (endsWith(fit$loss, "_group_angle")) return(fit$model$alpha)
    if (inherits(fit$model, "corrected_lasso")) return(as.numeric(fit$model$alpha))
    if (inherits(fit$model, "cv.glmnet") &&
        (endsWith(fit$loss, "_lasso") || fit$loss == "sq_loss_angle")) {
        alpha <- fit$model$call[["alpha"]]
        if (is.numeric(alpha) && length(alpha) == 1L) return(as.numeric(alpha))
    }
    NULL
}

# Resolve before estimating any nuisance functions. No ordering of the
# catalogue is needed to distinguish the scalar and multivariate losses.
resolve_score <- function(n.trts, loss, model, penalty, method, screen, flip, select,
                          weights, target, correction, score.formula, group, alpha) {
    fits <- score.options(n.trts = n.trts, loss = loss, model = model, penalty = penalty, method = method,
                          screen = screen, flip = flip, select = select, weights = weights,
                          target = target, correction = correction, score.formula = score.formula,
                          group = group, alpha = alpha)
    if (!nrow(fits)) {
        available <- score.options(n.trts = n.trts, loss = loss, method = method,
                                   weights = weights, target = target)
        if (method == "a_learning" && startsWith(loss, "owl_"))
            stop("Outcome weighted learning requires method = 'weighting'.")
        if (identical(model, "gam") && "gam" %in% available$model) {
            if (identical(penalty, "lasso"))
                stop("Use screen = 'lasso' for linear screening before a GAM or select = TRUE for smooth selection.")
            if (!is.null(correction) && loss %in% c("logistic", "poisson"))
                stop("Logistic and Poisson GAMs use a common offset. Omit correction.")
        }
        if (!is.null(correction) && !any(available$correction))
            stop("A linear correction requires a logistic or Poisson linear, angle or XGBoost fit.")
        if (!is.null(alpha) && !is.null(penalty) &&
            !nrow(score.options(penalty = penalty, alpha = alpha)))
            stop("Incompatible alpha and penalty. See score.options() for the available mixing parameters.")
        labels <- if (nrow(available)) unique(paste0(available$model,
            ifelse(available$penalty == "", "", paste0(" (", available$penalty, ")")))) else "none"
        stop("No matching ", loss, " fit with ", n.trts, " treatments and ", method,
             ". Available models for this loss and design are ", paste(labels, collapse = ", "),
             ". See score.options().")
    }
    # Preserve the original squared-error shorthand for the multivariate fit.
    if (is.null(model) && identical(penalty, "group_net") && "multivariate" %in% fits$model)
        fits <- fits[fits$model == "multivariate", ]
    choices <- unique(fits$model)
    if (length(choices) > 1L) {
        if (is.null(penalty) && "linear" %in% choices &&
            (is.null(alpha) || loss %in% c("logistic", "poisson")))
            fits <- fits[fits$model == "linear", ]
        else stop("More than one formulation matches. Specify model = ",
                  paste(shQuote(choices), collapse = " or "), ".")
    }
    if (is.null(flip)) fits <- fits[!fits$flip, ]
    if (is.null(screen)) fits <- fits[fits$screen != "lasso", ]
    if (nrow(fits) > 1L) {
        default <- switch(fits$model[1L], linear = "lasso", multivariate = "group_lasso",
                          angle = if ("ridge" %in% fits$penalty) "ridge" else "group_lasso")
        fits <- fits[fits$penalty == default, ]
    }
    stopifnot(nrow(fits) == 1L)
    fits
}
