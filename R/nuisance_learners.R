# Limit controls to model parameters. Training rows, families and prediction
# scales are determined by the nuisance specification within each fold.
nuisance_controls <- function(learner, args) {
    defaults <- switch(learner,
        gam = list(k = 5L, select = TRUE),
        xgboost = list(nrounds = 100L, max_depth = 3L, eta = 0.05, nthread = 1L,
                       min_child_weight = 1, subsample = 1, colsample_bytree = 1,
                       lambda = 1, alpha = 0))
    if (!is.list(args) || (length(args) && (is.null(names(args)) ||
        anyDuplicated(names(args)) || !all(names(args) %in% names(defaults)))))
        stop("Supply distinct named learner.args for ", learner, " from ",
             paste(names(defaults), collapse = ", "))
    for (key in names(args)) {
        v <- args[[key]]
        valid <- if (key == "select") {
            is.logical(v) && length(v) == 1L && !is.na(v)
        } else {
            is.numeric(v) && length(v) == 1L && is.null(dim(v)) && is.finite(v) &&
                if (key %in% c("k", "max_depth", "nrounds", "nthread")) {
                    v == floor(v) && v >= (if (key == "k") 3L else 1L) && v <= .Machine$integer.max
                } else if (key %in% c("eta", "subsample", "colsample_bytree")) {
                    v > 0 && v <= 1
                } else v >= 0
        }
        if (!valid) stop("Invalid ", learner, " control '", key, "'")
        defaults[[key]] <- v
    }
    defaults
}

# Use internal names both for formula construction and for tree features.
nuisance_features <- function(x) {
    z <- as.matrix(x)
    colnames(z) <- paste0("z", seq_len(ncol(z)))
    z
}

fit_nuisance_models <- function(spec, family, x, group, y) {
    z <- nuisance_features(x)
    fit <- if (spec$learner == "gam") nuisance_gam else nuisance_boost
    if (spec$role == "propensity") {
        models <- list(fit(z, group - 1L, family, spec$args))
    } else {
        models <- lapply(seq_len(max(group)), function(j) {
            keep <- group == j
            response <- as.numeric(y[keep])
            # No finite constant logit or log mean exists at a boundary.
            boundary <- (family == "binomial" && all(response == response[1L])) ||
                        (family == "poisson" && all(response == 0))
            if (boundary && spec$scale == "link")
                stop("No finite link prediction for a treatment in the training sample. ",
                     "Use response-scale means or a different outcome model.")
            if (all(response == response[1L])) return(response[1L])
            fit(z[keep, , drop = FALSE], response, family, spec$args)
        })
    }
    structure(list(learner = spec$learner, fits = models), class = "nuisance_models")
}

nuisance_gam <- function(x, y, family, args) {
    distinct <- vapply(seq_len(ncol(x)), function(j) length(unique(x[, j])), integer(1))
    smooth <- distinct >= args$k
    terms <- colnames(x)
    terms[smooth] <- sprintf("s(%s, bs = 'cr', k = %d)", terms[smooth], args$k)
    terms <- terms[distinct > 1L]
    rhs <- if (length(terms)) paste(terms, collapse = " + ") else "1"
    k <- if (family == "multinomial") max(y) else 1L
    size <- 1L + length(terms) + sum(smooth) * (args$k - 2L)
    if (k * size >= nrow(x))
        stop("Too few training observations for this additive model. Reduce k or the number of predictors.")
    form <- stats::as.formula(paste("y ~", rhs), env = asNamespace("mgcv"))
    if (k > 1L) {
        extra <- stats::as.formula(paste("~", rhs), env = asNamespace("mgcv"))
        form <- c(list(form), rep(list(extra), k - 1L))
        family <- mgcv::multinom(K = k)
    }
    mgcv::gam(form, data = data.frame(y = y, x), family = family, method = "REML",
              select = args$select)
}

nuisance_boost <- function(x, y, family, args) {
    rounds <- args$nrounds
    args$nrounds <- NULL
    args$objective <- switch(family, gaussian = "reg:squarederror", binomial = "binary:logistic",
                             poisson = "count:poisson", multinomial = "multi:softprob")
    if (family == "multinomial") args$num_class <- max(y) + 1L
    train <- xgboost::xgb.DMatrix(x, label = y, nthread = args$nthread)
    xgboost::xgb.train(params = args, data = train, nrounds = rounds, verbose = 0)
}

predict_nuisance_models <- function(model, x, arms, prop, scale) {
    z <- nuisance_features(x)
    gam <- model$learner == "gam"
    if (gam) z <- as.data.frame(z)
    link <- !prop && scale == "link"
    one <- function(fit) {
        if (is.numeric(fit)) return(rep(fit, nrow(x)))
        if (gam) return(predict(fit, newdata = z, type = if (link) "link" else "response"))
        predict(fit, newdata = z, outputmargin = link)
    }
    if (prop) {
        p <- one(model$fits[[1L]])
        if (length(arms) == 2L) return(as.numeric(p))
        colnames(p) <- arms
        # Softmax predictions are returned in single precision by XGBoost.
        return(p / rowSums(p))
    }
    u <- do.call(cbind, lapply(model$fits, one))
    colnames(u) <- arms
    u
}
