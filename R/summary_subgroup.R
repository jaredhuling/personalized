
#' Summary of results for fitted subgroup identification models
#'
#' @description Prints summary of results for estimated subgroup treatment effects
#'
#' @param object a fitted object from either \code{fit.subgroup} or \code{validate.subgroup}
#' @param digits minimal number of significant digits to print.
#' @param ... further arguments passed to or from \code{\link[base]{print.default}}.
#' @seealso \code{\link[personalized]{validate.subgroup}} for function which creates validation results
#' and \code{\link[personalized]{fit.subgroup}} for function which fits subgroup identification models.
#' @rdname summary
#' @export
summary.subgroup_fitted <- function(object, digits = max(getOption('digits')-3, 3), ...)
{
    print.subgroup_fitted(object, digits, ...)

    if (endsWith(object$loss, "_xgboost")) return(summary(object$model))
    if (inherits(object$model, "cv.glmnet")) cf <- coef(object$model, s = "lambda.min")
    else if (!endsWith(object$loss, "_group_angle") && is.null(object$linear.correction))
        return(summary(object$model))
    if (inherits(object$model, "corrected_lasso") && object$n.trts > 2L) {
        beta <- object$contrast.coefficients
        cat("Benefit score coefficients with", object$correction, "correction\n")
    } else if (!is.null(object$linear.correction) && object$n.trts == 2L) {
        beta <- matrix(object$coefficients, ncol = 1L,
                       dimnames = list(names(object$coefficients), "Score"))
        cat("Benefit score coefficients with", object$model$correction, "correction\n")
    } else if (!is.null(object$arm.coefficients)) {
        beta <- object$arm.coefficients
        if (object$family == "gaussian") cat("Centered arm coefficients on the outcome scale\n")
        else cat("Centered arm coefficients on the link scale\n")
    } else if (object$loss == "sq_loss_angle") {
        beta <- do.call(cbind, lapply(cf, as.matrix))
        beta <- (length(cf) / object$n.trts) * beta %*% t(object$vertices)
        beta <- beta[seq_len(object$nvars + 1L), , drop = FALSE]
        rownames(beta) <- c("(Intercept)", object$var.names)
        cat("Centered arm coefficients on the outcome scale\n")
    } else if (is.list(cf)) {
        beta <- do.call(cbind, lapply(cf, as.matrix))[-2, , drop = FALSE]
        colnames(beta) <- object$trts
        cat("Outcome-weighted multinomial coefficients\n")
    } else {
        beta <- as.numeric(cf)
        if (object$family != "cox") {
            if (startsWith(object$loss, "owl_")) beta[2] <- beta[1]
            beta <- beta[-1L]
        }
        beta <- matrix(beta, ncol = object$n.trts - 1L)
        if (object$family == "cox") beta <- -beta
        if (object$n.trts > 2L) beta <- beta + rowSums(beta)
        colnames(beta) <- paste0(object$comparison.trts, "-vs-", object$reference.trt)
        rownames(beta) <- c("(Intercept)", object$var.names)
        cat("Benefit score coefficients\n")
    }
    if (identical(score_alpha(object), 0) ||
        (!is.null(object$linear.correction) && !inherits(object$model, "corrected_lasso") &&
         !endsWith(object$loss, "_group_angle"))) {
        # Ridge does not select predictors.
        print(round(beta, digits), ...)
        return(invisible(beta))
    }
    active <- rowSums(beta != 0) > 0L
    if (!is.null(object$model$groups)) {
        group <- object$model$groups
        selected <- unique(group[active[-1L]])
        cat(length(selected), "of", length(unique(group)), "groups selected\n")
        print(round(beta[c(active[1L], group %in% selected), , drop = FALSE], digits), ...)
        return(invisible(beta))
    }
    cat(sum(active[-1L]), "of", nrow(beta) - 1L, "predictors selected\n")
    print(round(beta[active, , drop = FALSE], digits), ...)
    invisible(beta)
}
