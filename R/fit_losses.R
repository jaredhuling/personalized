#' @import glmnet
#' @import survival
#' @import mgcv
#' @importFrom stats as.formula binomial gaussian coef
NULL

# Assign whole matched sets to folds. A fixed partition is used even when
# cross-validation prefers a model with no effect modifiers.
cv_folds <- function(n, match.id, nfolds = 10L, foldid = NULL, minimum = 3L) {
    if (!is.null(match.id)) {
        if (!is.null(foldid)) warning("Ignoring foldid because match.id determines grouped folds")
        id <- match(match.id, unique(match.id))
        nfolds <- min(nfolds, max(id))
        foldid <- sample(rep(seq_len(nfolds), length.out = max(id)))[id]
    }
    if (is.null(foldid)) {
        if (nfolds > n || nfolds < minimum || nfolds != as.integer(nfolds))
            stop("Invalid nfolds")
        foldid <- sample(rep(seq_len(nfolds), length.out = n))
    }
    if (length(foldid) != n || anyNA(foldid) || length(unique(foldid)) < minimum ||
        !setequal(foldid, seq_len(length(unique(foldid)))))
        stop("Invalid foldid or too few independent groups")
    as.integer(foldid)
}

cv_args <- function(args, n, match.id, minimum = 3L) {
    if (is.null(args$nfolds)) args$nfolds <- min(n, 10L)
    args$foldid <- cv_folds(n, match.id, args$nfolds, args$foldid, minimum)
    args$nfolds <- max(args$foldid)
    args
}

# The fitted object already contains the full cross-validation fit. Capture
# only the selected coefficients for prediction, outside the fitting frame.
binary_glmnet_predictor <- function(beta, cox, offset) {
    force(beta)
    force(cox)
    force(offset)
    function(x, type = "link") {
        # The modified design has its own treatment main effect. glmnet
        # also supplies an intercept for non-Cox families.
        design <- if (cox) cbind(1, x) else cbind(1, 1, x)
        score <- drop(as.matrix(design %*% beta))
        if (offset) score <- score + 0
        if (cox) -score else score
    }
}

multitreatment_predictor <- function(beta, cox) {
    force(beta)
    force(cox)
    function(x, type = "link") {
        free <- cbind(1, x) %*% beta
        # Contrast with the constrained arm, whose score is -rowSums(free).
        contrasts <- free + rowSums(free)
        if (cox) -contrasts else contrasts
    }
}

fit_sq_loss_lasso <- function(x, y, trt, n.trts, wts, family, match.id,
                              trt.multiplier, intercept = FALSE, ...) {
    args <- cv_args(list(...), nrow(x), match.id)
    multinomial <- family == "multinomial"
    cox <- family == "cox"
    if (!cox) args$intercept <- intercept
    blocks <- if (multinomial) 1L else n.trts - 1L
    if (is.null(args$penalty.factor)) args$penalty.factor <- rep(1, ncol(x))
    args$penalty.factor[seq(1L, ncol(x), by = ncol(x) / blocks)] <- 0
    model <- do.call(cv.glmnet, c(list(x = x, y = y, weights = wts, family = family), args))
    coefs <- coef(model, s = "lambda.min")
    if (multinomial) {
        # Keep a matrix for a single new observation, in the original arm order.
        pred <- function(x, type = "link") {
            p <- predict(model, cbind(1, x), type = type, s = "lambda.min")
            if (type == "class") return(drop(p))
            matrix(p, nrow = NROW(x), dimnames = dimnames(p)[1:2])
        }
    } else if (n.trts == 2L && identical(class(model), "cv.glmnet") &&
               inherits(model$glmnet.fit, c("elnet", "lognet", "fishnet", "coxnet"))) {
        pred <- binary_glmnet_predictor(coefs, cox, isTRUE(model$glmnet.fit$offset))
    } else if (n.trts == 2L) {
        pred <- function(x, type = "link") {
            score <- drop(predict(model, newx = cbind(1, x), type = "link",
                                  s = "lambda.min", newoffset = rep(0, NROW(x))))
            if (cox) -score else score
        }
    } else {
        beta <- as.numeric(coefs)
        if (!cox) beta <- beta[-1L]
        beta <- matrix(beta, ncol = blocks)
        pred <- multitreatment_predictor(beta, cox)
    }
    list(predict = pred, model = model, coefficients = coefs)
}

fit_logistic_loss_lasso <- fit_sq_loss_lasso
fit_poisson_loss_lasso <- fit_sq_loss_lasso
fit_cox_loss_lasso <- fit_sq_loss_lasso

fit_gam <- function(x, y, trt, n.trts, wts, family, match.id, trt.multiplier,
                    intercept = FALSE, ..., select.first = FALSE) {
    args <- list(...)
    names(args)[names(args) == "method.gam"] <- "method"
    if (is.factor(y)) y <- as.integer(y) - 1L
    selected <- seq_len(ncol(x))
    if (select.first) {
        cv <- args[intersect(names(args), union(names(formals(cv.glmnet)), names(formals(glmnet))))]
        cv <- cv_args(cv, nrow(x), match.id)
        cv$intercept <- intercept
        if (is.null(cv$penalty.factor)) cv$penalty.factor <- rep(1, ncol(x))
        cv$penalty.factor[1L] <- 0
        fit <- do.call(cv.glmnet, c(list(x = trt.multiplier * x, y = y, weights = wts,
                                         family = family), cv))
        selected <- union(1L, as.integer(predict(fit, type = "nonzero", s = "lambda.min")[[1L]]))
        args <- args[intersect(names(args), names(formals(gam)))]
    }
    if (identical(args$optimizer, "bfgs")) args$optimizer <- c("outer", "bfgs")
    design <- x[, selected, drop = FALSE]
    variables <- paste0("z", selected)
    colnames(design) <- variables
    distinct <- apply(design, 2L, function(v) length(unique(v)))
    linear <- distinct <= 2L
    if (identical(args[["select"]], "all")) {
        args$select <- TRUE
        # The first column represents the treatment main effect.
        binary <- variables[selected != 1L & distinct == 2L]
        if (length(binary))
            args$paraPen <- stats::setNames(lapply(binary, function(v) list(matrix(1))), binary)
    }
    terms <- variables
    terms[!linear] <- sprintf("s(%s, by = multiplier, k = %d)", variables[!linear],
                               pmin(10L, distinct[!linear]))
    if (select.first && is.null(args$gamma)) args$gamma <- sqrt(ncol(x) / (sum(!linear) + 1))
    design[, linear] <- design[, linear, drop = FALSE] * trt.multiplier
    data <- data.frame(y = y, design, multiplier = trt.multiplier)
    formula <- as.formula(paste("y ~ -1 +", paste(terms, collapse = " + ")))
    fam <- switch(family, gaussian = gaussian(), binomial = binomial(), poisson = poisson())
    model <- do.call(gam, c(list(formula = formula, data = data, weights = wts,
                                 family = fam, drop.intercept = TRUE), args))
    pred <- function(x, type = "link") {
        d <- as.data.frame(cbind(1, x)[, selected, drop = FALSE])
        names(d) <- variables
        d$multiplier <- 1
        # mgcv omits a separately supplied offset in newdata predictions.
        drop(predict(model, newdata = d, type = "link"))
    }
    list(predict = pred, model = model, coefficients = if (!select.first) coef(model))
}

fit_sq_loss_gam <- fit_logistic_loss_gam <- fit_poisson_loss_gam <- fit_gam
fit_sq_loss_lasso_gam <- fit_logistic_loss_lasso_gam <- fit_poisson_loss_lasso_gam <-
    function(...) fit_gam(..., select.first = TRUE)

fit_owl_hinge_loss <- function(x, y, trt, n.trts, wts, family, match.id, trt.multiplier, ...) {
    args <- list(...)
    keep <- union(names(formals(weighted.ksvm)), names(formals(ipop)))
    args <- cv_args(args[intersect(names(args), keep)], nrow(x), match.id, minimum = 2L)
    model <- do.call(weighted.ksvm, c(list(x = x, y = y, weights = wts), args))
    pred <- function(x, type = "link") drop(predict(model, cbind(1, x), type = "linear.predictor"))
    list(predict = pred, model = model, coefficients = NULL)
}
