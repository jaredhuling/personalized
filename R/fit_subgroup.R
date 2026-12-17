
#' Fitting subgroup identification models
#'
#' @description Estimates benefit scores and treatment recommendations.
#' See \link{personalized_methods} for a guide to the available methods
#' and \code{vignette("methods", package = "personalized")} for their
#' mathematical details and interpretation.
#'
#' @param x The design matrix (not including intercept term)
#' @param y The response vector
#' @param trt Treatment assignment vector. The first observed factor level or
#' smallest sorted value is the default reference.
#' @param target Population inverse weighting or generalized overlap weighting.
#' See \code{\link{treatment.weights}}. Overlap requires method weighting.
#' @param tau Common horizon for right-censored restricted means. Specify before
#' evaluation when possible. See \code{\link{subgroup.effects}} for the default.
#' @param propensity.func A function of \code{x}, \code{trt} and optionally
#' \code{match.id} that returns treatment assignment probabilities. For two
#' treatments, a scalar or vector gives the probability of the second level
#' regardless of the reference treatment. For example, in a trial with equal
#' allocation, we can use \code{function(x, trt) 0.5}.
#'
#' For three or more treatments, supply a matrix with one column per treatment.
#' Name the columns by treatment or supply them in treatment order. For
#' population weighting, a vector of probabilities of the treatments
#' received also suffices. Overlap weighting requires the full matrix.
#' @param loss Loss function and model for the benefit score. The default is
#' \code{"sq_loss_lasso"}. See \link{personalized_methods} for the index.
#' Each loss name is a help topic, e.g., \code{?sq_loss_group_angle}.
#' \describe{
#' \item{\link{method_lasso}}{Linear scores with squared error, logistic
#' or Poisson loss for two or more treatments.}
#' \item{\link{method_gam}, \link{method_xgboost}}{Additive models or
#' gradient boosted trees for the same three losses and two treatments.}
#' \item{\link{method_poisson_augmented}}{Linear augmentation of the Poisson
#' loss using estimated means under both treatments.}
#' \item{\link{method_cox}}{Cox regression for right-censored outcomes.}
#' \item{\link{method_owl_logistic}, \link{method_owl_hinge}}{Outcome weighted
#' classification by logistic regression or support vector machines.}
#' \item{\link{method_angle_multivariate}, \link{method_angle_scalar},
#' \link{method_angle_glm}}{Simplex coding for three or more treatments.
#' The squared error fits differ in the response being modeled.}
#' \item{\link{method_custom}}{User-specified loss for two treatments.}
#' }
#' @param method Use \code{\link[=method_weighting]{weighting}} for two or
#' more treatments or \code{\link[=method_a_learning]{a_learning}} for two
#' treatments. Outcome weighted learning requires weighting.
#' @param match.id A character, factor or integer vector identifying the
#' matched set for each observation. For example, \code{c(1, 1, 1, 2, 2, 2, 2)}
#' identifies sets of size three and four. Members of a matched set remain
#' together during resampling. If \code{propensity.func} is omitted, we use
#' the overall treatment proportions. When assignment probabilities vary by
#' matched set, specify them in \code{propensity.func}.
#' @param augment.func A function of the response \code{y}, covariates
#' \code{x} and treatment \code{trt} that returns predictions from an
#' outcome model. It can also be
#' a function of \code{x} and \code{y}. Optional arguments \code{match.id}
#' and \code{pi.x} specify the matched sets and the probability of assigning the second treatment for
#' binary A-learning with squared, logistic or Poisson loss. Otherwise
#' \code{pi.x} is NULL for equal arm averaging.
#' For \code{poisson_loss_augmented}, return a matrix of nonnegative
#' fitted means with one column named for each treatment. The default for
#' this loss is \code{create.augmentation.function("poisson", scale = "arm.means")}.
#' For the other losses, return a common prediction for each patient by
#' averaging predictions across arms. For \code{sq_loss_group_angle} with
#' tuning, the function must also accept \code{newx} and use the training
#' sample to predict the common mean at these covariates. The package
#' helper supports this argument. Other logistic and Poisson regressions
#' use a link offset. OWL and squared error angle learning subtract the
#' response-scale prediction. A Cox offset is a working model assumption.
#' See \code{\link{create.augmentation.function}}.
#'
#' For squared error loss, one option is a regression of the outcome on
#' the covariates alone.
#' \preformatted{
#' augment.func <- function(x, y) fitted(lm(y ~ x))
#' }
#' Alternatively, we can include treatment and its interactions with the
#' covariates and average the predictions for the two treatments. In this
#' example we code treatment as 1 and -1.
#' \preformatted{
#' augment.func <- function(x, y, trt) {
#'     data <- data.frame(x, y, trt)
#'     lmod <- lm(y ~ x * trt)
#'     ## get predictions when trt = 1
#'     data$trt <- 1
#'     preds_1  <- predict(lmod, data)
#'
#'     ## get predictions when trt = -1
#'     data$trt <- -1
#'     preds_n1 <- predict(lmod, data)
#'
#'     ## return predictions averaged over trt
#'     return(0.5 * (preds_1 + preds_n1))
#' }
#' }
#'
#' For logistic loss we use the fitted linear predictor as the offset.
#' \preformatted{augment.func <- function(x, y) {
#'         bmod <- glm(y ~ x, family = binomial())
#'         return(predict(bmod, type = "link"))
#'     }
#'  }
#' @param fit.custom.loss A function that minimizes a user-specified weighted
#' loss for two treatments. See \link{method_custom} for interpretation.
#'
#' Let \eqn{D_M(y, v) = \partial M(y, v)/\partial v}. Chen et al. (2017)
#' consider losses for which \eqn{D_M(y, v)} is increasing in \eqn{v} for
#' fixed \eqn{y} and \eqn{D_M(y, 0)} is monotone in \eqn{y}. For squared
#' error loss, \eqn{D_M(y, v) = -2(y - v)}.
#'
#' The function must accept the modified design matrix \code{x}, the
#' response \code{y}, the observation weights \code{weights} and a final
#' \code{...}. The first column of \code{x} corresponds to the treatment
#' main effect. Weight each observation's contribution to the loss by
#' the corresponding element of \code{weights}.
#'
#' Optional arguments are \code{trt}, \code{n.trts}, \code{family},
#' \code{match.id} and \code{offset}. The last two give the matched set
#' identifiers and the predictions from the augmentation model, respectively.
#' If tuning by cross-validation, assign members of a matched set to the
#' same fold.
#'
#' Return a named list containing the fitted \code{model}, a \code{predict}
#' function and, if available, the estimated \code{coefficients}. The
#' prediction function takes the original covariates and returns the
#' benefit score on the linear predictor scale. In the examples below,
#' \code{cbind(1, x)} includes the treatment main effect in the score.
#'
#' The first example uses squared error loss, \eqn{M(y, v) = (y - v)^2}.
#'  \preformatted{
#'  fit.custom.loss <- function(x, y, weights, ...) {
#'      fit <- lm(y ~ x - 1, weights = weights, ...)
#'      beta <- coef(fit)
#'      predict.score <- function(x) drop(tcrossprod(cbind(1, x), t(beta)))
#'      list(model = fit, predict = predict.score, coefficients = beta)
#'  }
#'  }
#'
#'  The second example uses \eqn{M(y, v) = y\exp(-v)} for positive outcomes.
#'  \preformatted{
#'  fit.expo.loss <- function(x, y, weights, ...)
#'  {
#'      ## define loss function to be minimized
#'      expo.loss <- function(beta, x, y, weights) {
#'          sum(weights * y * exp(-drop(tcrossprod(x, t(beta)))))
#'      }
#'
#'      # use optim() to minimize loss function
#'      opt <- optim(rep(0, NCOL(x)), fn = expo.loss, x = x, y = y, weights = weights)
#'
#'      coefs <- opt$par
#'
#'      pred <- function(x, type = "response") {
#'          drop(tcrossprod(cbind(1, x), t(coefs)))
#'      }
#'
#'      # return list of required components
#'      list(predict = pred, model = opt, coefficients = coefs)
#'  }
#'  }
#' @param cutpoint Cutoff on the benefit score scale. When larger outcomes
#' are preferable, we recommend the best comparison treatment if its score
#' exceeds the cutoff. Otherwise we recommend the reference treatment.
#' Use a number, \code{"median"} or a quantile, e.g., \code{"quant75"}.
#' Quantiles are estimated using the training sample. Multinomial outcome
#' weighted learning compares all class scores directly.
#' @param larger.outcome.better Set to \code{FALSE} if smaller outcomes
#' are preferable. This reverses the comparisons.
#' @param reference.trt Reference treatment. The default is the first
#' observed factor level or the smallest sorted value. Outcome weighted
#' learning uses the first level regardless of this argument.
#' @param retcall If \code{TRUE} (the default), the fitted object retains
#' the call and the data, including the design matrix. These are required
#' for \code{\link{validate.subgroup}}.
#' @param ... Options passed to the fitting function.
#' For \code{poisson_loss_augmented}, supply \code{correction} and a single
#' \code{lambda} (default 1). We add \code{lambda} times half the squared
#' coefficient norm to the sum of losses using the original fitting weights.
#' We stop when the largest absolute derivative divided by the sample size
#' is at most \code{thresh} (default 1e-8), with \code{maxit = 100}.
#'
#' For \code{sq_loss_group_angle}, supply a positive \code{lambda} to fit
#' without tuning or a vector to choose by cross-validation. The objective
#' is half the weighted mean squared error plus \code{lambda} times the sum
#' of the Euclidean norms of the groups. By default we use \code{nlambda = 30}
#' fractions of the smallest penalty that excludes all covariates, from
#' 1 to \code{lambda.min.ratio = 0.01} on a log scale. Each training fold
#' has its own maximum. Use \code{nfolds} (default 10) or \code{foldid}
#' to specify folds. We refit the outcome model in each training fold and
#' use the supplied assignment weights throughout tuning. Set
#' \code{standardize = TRUE} to center and scale the original predictors
#' by their training means and sample standard deviations within each fit.
#' The default is \code{FALSE}. Coefficients are on the original scale.
#' The group optimality tolerance is \code{thresh = 1e-7}, with
#' \code{maxit = 5000} per penalty. Both new methods use dense matrices.
#'
#' For the penalized linear fits see \code{\link[glmnet]{cv.glmnet}}.
#' For the additive fits see \code{\link[mgcv]{gam}}. Use \code{method.gam}
#' to specify its smoothing parameter selection method.
#' See \link{method_xgboost} for tree parameters and early stopping,
#' and \code{\link{weighted.ksvm}} for kernel and cost parameters.
#' @seealso \link{personalized_methods} for the methods index and references,
#' \code{\link{predict.subgroup_fitted}}, \code{\link{treatment.effects}},
#' \code{\link{plot.subgroup_fitted}}, \code{\link{print.subgroup_fitted}},
#' \code{\link{validate.subgroup}} and \code{\link{policy.value}}.
#' @references Huling JD and Yu M (2021). Subgroup identification using the
#' personalized package. Journal of Statistical Software, 98(5), 1-60.
#' \doi{10.18637/jss.v098.i05}.
#'
#' Chen S, Tian L, Cai T and Yu M (2017). A general statistical framework for
#' subgroup identification and comparative treatment scoring. Biometrics,
#' 73, 1199-1209. \doi{10.1111/biom.12676}.
#'
#' For references specific to the selected loss see \link{personalized_methods}.
#' @return An object of class \code{"subgroup_fitted"}.
#' \item{weights, weight.diagnostics}{Evaluation weights and their per-arm diagnostics.}
#' \item{threshold}{Numeric cutoff learned on training data.}
#' \item{augmentation}{Common offset or residual adjustment when fitted.}
#' \item{linear.correction}{For \code{poisson_loss_augmented}, the fitted
#' linear correction for each training observation.}
#' \item{predict}{A function that returns predicted benefit scores }
#' \item{model}{The underlying fit. For the augmented Poisson regression,
#' a list with the penalty, coefficients, correction method, iteration count,
#' objective and maximum absolute derivative per observation. For scalar
#' group lasso, a list with the coefficient path, penalties, selected
#' \code{lambda.min}, iterations and optimality residuals (\code{kkt}).
#' Tuned fits also include fold assignments, fold penalties, held-out
#' predictions of the observed outcome and weighted mean squared errors
#' (\code{foldid}, \code{fold.lambda}, \code{fit.preval} and \code{cvm}).}
#' \item{coefficients}{ If the underlying subgroup identification model is parametric, \code{coefficients} will contain
#' the estimated coefficients of the model. }
#' \item{call}{The call that produced the returned object. If \code{retcall = TRUE}, this will contain all objects
#' supplied to \code{fit.subgroup()}}
#' \item{family}{The family corresponding to the outcome provided}
#' \item{loss}{The loss function used}
#' \item{method}{The method used (either weighting or A-learning)}
#' \item{propensity.func}{The propensity score function used}
#' \item{larger.outcome.better}{If larger outcomes are preferred for this model}
#' \item{cutpoint}{Benefit score cutoff value used for determining subgroups}
#' \item{var.names}{The names of all variables used}
#' \item{n.trts}{The number of treatment levels}
#' \item{comparison.trts}{All treatment levels other than the reference level}
#' \item{reference.trt}{Reference treatment used in the fit.}
#' \item{trts}{All treatment levels}
#' \item{trt.received}{The vector of treatment assignments}
#' \item{pi.x}{A vector of propensity scores}
#' \item{y}{A vector of outcomes}
#' \item{benefit.scores}{Loss-specific benefit scores. Use treatment.effects for outcome contrasts}
#' \item{recommended.trts}{Treatment recommended for each patient.}
#' \item{subgroup.trt.effects}{Weighted comparisons in the training sample
#' from \code{\link{subgroup.effects}}. See \code{\link{validate.subgroup}}
#' for assessment by resampling.}
#' \item{individual.trt.effects}{Estimates from \code{\link{treatment.effects}}.}
#'
#' @examples
#' library(personalized)
#'
#' set.seed(123)
#' n.obs  <- 500
#' n.vars <- 15
#' x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)
#'
#'
#' # simulate non-randomized treatment
#' xbetat   <- 0.5 + 0.5 * x[,7] - 0.5 * x[,9]
#' trt.prob <- exp(xbetat) / (1 + exp(xbetat))
#' trt01    <- rbinom(n.obs, 1, prob = trt.prob)
#'
#' trt      <- 2 * trt01 - 1
#'
#' # simulate response
#' # delta below drives treatment effect heterogeneity
#' delta <- 2 * (0.5 + x[,2] - x[,3] - x[,11] + x[,1] * x[,12] )
#' xbeta <- x[,1] + x[,11] - 2 * x[,12]^2 + x[,13] + 0.5 * x[,15] ^ 2
#' xbeta <- xbeta + delta * trt
#'
#' # continuous outcomes
#' y <- drop(xbeta) + rnorm(n.obs, sd = 2)
#'
#' # binary outcomes
#' y.binary <- 1 * (xbeta + rnorm(n.obs, sd = 2) > 0 )
#'
#' # count outcomes
#' y.count <- round(abs(xbeta + rnorm(n.obs, sd = 2)))
#'
#' # time-to-event outcomes
#' surv.time <- exp(-20 - xbeta + rnorm(n.obs, sd = 1))
#' cens.time <- exp(rnorm(n.obs, sd = 3))
#' y.time.to.event  <- pmin(surv.time, cens.time)
#' status           <- 1 * (surv.time <= cens.time)
#'
#' # create function for fitting propensity score model
#' prop.func <- function(x, trt)
#' {
#'     # fit propensity score model
#'     propens.model <- cv.glmnet(y = trt,
#'                                x = x, family = "binomial")
#'     pi.x <- predict(propens.model, s = "lambda.min",
#'                     newx = x, type = "response")[,1]
#'     pi.x
#' }
#'
#'
#' ####################  Continuous outcomes ################################
#'
#'
#' subgrp.model <- fit.subgroup(x = x, y = y,
#'                            trt = trt01,
#'                            propensity.func = prop.func,
#'                            loss   = "sq_loss_lasso",
#'                            nfolds = 3)
#'
#' summary(subgrp.model)
#'
#' # estimates of the individual-specific
#' # treatment effect estimates:
#' subgrp.model$individual.trt.effects
#'
#' # fit lasso + gam model with REML option for gam
#'
#' \donttest{
#' subgrp.modelg <- fit.subgroup(x = x, y = y,
#'                             trt = trt01,
#'                             propensity.func = prop.func,
#'                             loss   = "sq_loss_lasso_gam",
#'                             method.gam = "REML",     # option for gam
#'                             nfolds = 5)              # option for cv.glmnet
#'
#' subgrp.modelg
#' }
#'
#' ####################  Using an augmentation function #####################
#' ## augmentation funcions involve modeling the conditional mean E[Y|T, X]
#' ## and returning predictions that are averaged over the treatment values
#' ## return <- 1/2 * (hat{E}[Y|T=1, X] + hat{E}[Y|T=-1, X])
#' ##########################################################################
#'
#' augment.func <- function(x, y, trt) {
#'     data <- data.frame(x, y, trt)
#'     xm <- model.matrix(y~trt*x-1, data = data)
#'
#'     lmod <- cv.glmnet(y = y, x = xm)
#'     ## get predictions when trt = 1
#'     data$trt <- 1
#'     xm <- model.matrix(y~trt*x-1, data = data)
#'     preds_1  <- predict(lmod, xm, s = "lambda.min")
#'
#'     ## get predictions when trt = -1
#'     data$trt <- -1
#'     xm <- model.matrix(y~trt*x-1, data = data)
#'     preds_n1  <- predict(lmod, xm, s = "lambda.min")
#'
#'     ## return predictions averaged over trt
#'     return(0.5 * (preds_1 + preds_n1))
#' }
#'
#' \donttest{
#' subgrp.model.aug <- fit.subgroup(x = x, y = y,
#'                            trt = trt01,
#'                            propensity.func = prop.func,
#'                            augment.func    = augment.func,
#'                            loss   = "sq_loss_lasso",
#'                            nfolds = 3)              # option for cv.glmnet
#'
#' summary(subgrp.model.aug)
#' }
#'
#' ####################  Binary outcomes ####################################
#'
#' # use logistic loss for binary outcomes
#' subgrp.model.bin <- fit.subgroup(x = x, y = y.binary,
#'                            trt = trt01,
#'                            propensity.func = prop.func,
#'                            loss   = "logistic_loss_lasso",
#'                            type.measure = "auc",    # option for cv.glmnet
#'                            nfolds = 3)              # option for cv.glmnet
#'
#' subgrp.model.bin
#'
#'
#' ####################  Count outcomes #####################################
#'
#' # use poisson loss for count/poisson outcomes
#' subgrp.model.poisson <- fit.subgroup(x = x, y = y.count,
#'                            trt = trt01,
#'                            propensity.func = prop.func,
#'                            loss   = "poisson_loss_lasso",
#'                            type.measure = "mse",    # option for cv.glmnet
#'                            nfolds = 3)              # option for cv.glmnet
#'
#' subgrp.model.poisson
#'
#'
#' ####################  Time-to-event outcomes #############################
#'
#' library(survival)
#' \donttest{
#' subgrp.model.cox <- fit.subgroup(x = x, y = Surv(y.time.to.event, status),
#'                            trt = trt01,
#'                            propensity.func = prop.func,
#'                            loss   = "cox_loss_lasso",
#'                            nfolds = 3)              # option for cv.glmnet
#'
#' subgrp.model.cox
#' }
#'
#'
#' ####################  Using custom loss functions ########################
#'
#' ## Logistic loss with an optional offset
#' fit.custom.loss.bin <- function(x, y, weights, offset, ...) {
#'     fit <- glm(y ~ x - 1, weights = weights, offset = offset,
#'                family = binomial(), ...)
#'     beta <- coef(fit)
#'     # The benefit score excludes the outcome model offset.
#'     predict.score <- function(x) drop(cbind(1, x) %*% beta)
#'     list(model = fit, predict = predict.score, coefficients = beta)
#' }
#'
#' \donttest{
#' subgrp.model.bin.cust <- fit.subgroup(x = x, y = y.binary,
#'                                  trt = trt01,
#'                                  propensity.func = prop.func,
#'                                  fit.custom.loss = fit.custom.loss.bin)
#'
#' subgrp.model.bin.cust
#' }
#'
#'
#' ## Exponential loss for positive outcomes
#'
#' fit.expo.loss <- function(x, y, weights, ...)
#' {
#'     expo.loss <- function(beta, x, y, weights) {
#'         sum(weights * y * exp(-drop(x %*% beta)))
#'     }
#'
#'     # use optim() to minimize loss function
#'     opt <- optim(rep(0, NCOL(x)), fn = expo.loss, x = x, y = y, weights = weights)
#'
#'     coefs <- opt$par
#'
#'     pred <- function(x, type = "response") {
#'         tcrossprod(cbind(1, x), t(coefs))
#'     }
#'
#'     # return list of required components
#'     list(predict = pred, model = opt, coefficients = coefs)
#' }
#'
#' \donttest{
#' subgrp.model.expo <- fit.subgroup(x = x, y = y.count,
#'                                   trt = trt01,
#'                                   propensity.func = prop.func,
#'                                   fit.custom.loss = fit.expo.loss)
#'
#' subgrp.model.expo
#' }
#'
#'
#' @export
fit.subgroup <- function(x,
                         y,
                         trt,
                         propensity.func = NULL,
                         loss = all_losses,
                         method       = c("weighting", "a_learning"),
                         match.id     = NULL,
                         augment.func = NULL,
                         fit.custom.loss       = NULL,
                         cutpoint              = 0,
                         larger.outcome.better = TRUE,
                         reference.trt         = NULL,
                         retcall               = TRUE,
                         target = c("population", "overlap"),
                         tau = NULL,
                         ...)
{

    loss   <- match.arg(loss, all_losses)
    if ("offset" %in% names(list(...))) stop("Supply the training offset through augment.func")
    method <- match.arg(method)


    # make sure outcome is consistent with
    # other options selected if there is any
    # indication of a survival outcome or model
    if ( xor("Surv" %in% class(y), grepl("cox_loss", loss)) )
    {
        ifelse(
            grepl("cox_loss", loss),
            stop("Must provide 'Surv' object if loss/family corresponds to a Cox model. See\n
                 '?Surv' for more information about 'Surv' objects."),
            stop("Loss and family must correspond to a Cox model for time-to-event outcomes.")
            )
    }

    if (grepl("cox_loss", loss))
    {
        family <- "cox"
    } else if (grepl("logistic_loss", loss) | grepl("huberized_loss", loss))
    {
        family <- "binomial"
    } else if (grepl("poisson_loss", loss))
    {
        family <- "poisson"
    } else
    {
        family <- "gaussian"
    }


    ## if a custom loss function is provided,
    ## we need to do a lot of checking to make
    ## sure it has some basic requirements.
    if (!is.null(fit.custom.loss))
    {
        fit.custom.loss <- match.fun(fit.custom.loss)
        loss <- "custom"

        loss_args <- formalArgs(fit.custom.loss)

        if (loss_args[length(loss_args)] != "...")
        {
            stop("last argument of 'fit.custom.loss' must be '...'")
        }

        loss_args <- sort(loss_args)

        if (!(all(c("weights", "x" , "y") %in% loss_args)))
        {
            stop("'fit.custom.loss' must have arguments 'x', 'y', and 'weights'")
        }

        ## a listing of the possible arguments that can be given to fit.custom.loss
        args_needed <- sort(c("...", "family", "match.id", "n.trts", "offset", "trt", "weights", "x", "y"))

        ## make sure too many args aren't provided
        if (length(loss_args) > length(args_needed))
        {
            args_names <- paste(unname(sapply(args_needed, function(cr) paste0("'", cr, "'"))),
                                collapse = ", ")
            stop(c("Too many arguments provided. Arguments allowed are: ", args_names) )
        } else
        {
            ## make sure no invalid args are provided
            if (any(!(loss_args %in% args_needed)))
            {
                stop("Invalid arguments given to 'fit.custom.loss'")
            }
        }

        ## get arguments that weren't provided from args_needed
        args_2_add <- setdiff(args_needed, loss_args)

        ## add arguments to fit.custom.loss which
        ## were not defined in fit.custom.loss but need to be there
        if (length(args_2_add))
        {
            args_2_use    <- intersect(args_needed, loss_args)
            args_2_use_nd <- args_2_use[-match("...", args_2_use)]

            ## define new fit function that has all requisite arguments
            ## but that only actually calls the ones that were provided
            fit.custom.loss2 <- function(x, y, weights, trt, n.trts, match.id, offset, family, ...)
            {
                if ("..." %in% args_2_use)
                {
                    dots <- list(...)
                    arglist <- lapply(args_2_use_nd, function(rg) get(rg, envir = environment()))
                    names(arglist) <- args_2_use_nd
                    return( do.call(fit.custom.loss, c(arglist, dots)  ) )
                } else
                {
                    arglist <- lapply(args_2_use_nd, function(rg) get(rg, envir = environment()))
                    names(arglist) <- args_2_use_nd
                    return( do.call(fit.custom.loss, arglist) )
                }
            }
        } else
        {
            fit.custom.loss2 <- fit.custom.loss
        }

    }

    if (loss == "custom" & is.null(fit.custom.loss))
    {
        stop("if loss = 'custom', then user must specify a custom loss function via the 'fit.custom.loss' argument")
    }


    dims   <- dim(x)
    if (is.null(dims)) stop("x must be a matrix object.")
    if (is.data.frame(x)) x <- as.matrix(x)
    if ((!is.numeric(x) && !inherits(x, "dMatrix")) || any(!is.finite(x)))
        stop("Use finite numeric predictors")

    y <- drop(y)
    if (length(dims) != 2L || NROW(y) != dims[1L] || length(trt) != dims[1L] || !dims[2L])
        stop("x, y and trt must have the same number of observations and x needs predictors")
    if (anyNA(y) || (!inherits(y, "Surv") && (NCOL(y) != 1L || any(!is.finite(y)))))
        stop("Expected a complete response vector or Surv object")
    if (!grepl("^owl_", loss) && family == "binomial") {
        if (is.factor(y) && nlevels(y) == 2L) y <- as.integer(y) - 1L
        if (!all(y %in% c(0, 1))) stop("Logistic loss requires a binary outcome")
        y <- as.numeric(y)
    }
    if (!is.numeric(y) && !is.logical(y)) stop("Expected a numeric outcome")
    if (family == "poisson" && any(y < 0)) stop("Poisson loss requires nonnegative outcomes")
    vnames <- colnames(x)

    if (!is.null(match.id))
    {
        if (length(match.id) != dims[1L]) stop("match.id must be same length as number of observations.")
    }

    # set variable names if they are not set
    if (is.null(vnames)) vnames <- paste0("V", 1:dims[2])

    is.owl <- startsWith(loss, "owl_")
    angle <- endsWith(loss, "_angle")
    linear.poisson <- loss == "poisson_loss_augmented"
    target <- match.arg(target)
    if (is.factor(trt)) trt <- droplevels(trt)
    unique.trts <- treatment_levels(trt)
    n.trts <- length(unique.trts)
    if (linear.poisson) {
        if (n.trts != 2L) stop("Linear Poisson augmentation requires two treatments")
        if (is.null(augment.func))
            augment.func <- create.augmentation.function("poisson", scale = "arm.means")
    }
    if (angle && n.trts < 3L) stop("Angle losses require at least three treatments")
    if (n.trts > 2L && method == "a_learning" && !is.owl)
        stop("A-learning not available for multiple treatments")
    if (target == "overlap" && method != "weighting")
        stop("Overlap weights require method = 'weighting'")
    if (n.trts > 2 & loss == "custom")
    {
        stop("custom loss functions not currently available for multiple treatments")
    }

    if (n.trts > 2 & grepl("owl_", loss) & grepl("hinge_", loss))
    {
        stop("OWL hinge loss not available for multiple treatments.")
    }

    if (grepl("owl_", loss))
    {
        if (method != "weighting")
        {
            warning("Only method = 'weighting' available for OWL-type losses; defaulting
                    to 'weighting' method.")
            method <- "weighting"
        }
    }

    if (n.trts < 2)           stop("trt must have at least 2 distinct levels")
    if (n.trts > dims[1] / 3) stop("trt must have no more than n.obs / 3 distinct levels")

    refnull <- is.null(reference.trt)
    if (is.owl && !refnull) warning("reference.trt specification not applicable for owl losses.")
    if (refnull || is.owl) reference.trt <- unique.trts[1L]
    if (length(reference.trt) != 1L || !reference.trt %in% unique.trts)
        stop("reference.trt must be one of the treatment levels")
    reference.idx <- match(reference.trt, unique.trts)
    reference.trt <- unique.trts[reference.idx]
    comparison.trts <- unique.trts[-reference.idx]

    if (n.trts > 2 & (grepl("_xgboost", loss) | grepl("_gam", loss)) )
    {
        stop("xgboost and gam based losses not supported for multiple treatments (number of total treatments > 2)")
    }

    # Check match.id validity and convert it to a factor, if supplied
    if (!is.null(match.id))
    {
        match.id <- tryCatch(expr=as.factor(match.id), error = function(e) {stop("match.id must be a factor or capable of being coerced to a factor.")})
        if (length(levels(match.id)) < 2) {stop("match.id must have at least 2 levels")}
    }


    if (anyNA(match.id)) stop("match.id cannot contain missing values")
    if (is.null(propensity.func)) propensity.func <- empirical_propensity
    attr(trt, "unique.trts") <- unique.trts
    larger.outcome.better <- as.logical(larger.outcome.better[1])
    retcall               <- as.logical(retcall[1])

    # save the passed arguments for later use in validate.subgroupu()
    # and plot.subgroup_fitted() functions
    if (retcall)
    {
        this.call     <- mget(names(formals()), sys.frame(sys.nframe()))

        this.call$... <- NULL
        this.call     <- c(this.call, list(...))
    } else
    {
        this.call     <- NULL
    }

    prop.args <- names(formals(propensity.func))
    if (!setequal(prop.args, c("x", "trt")) && !setequal(prop.args, c("x", "trt", "match.id")))
        stop("propensity.func must accept x, trt and optionally match.id")
    pi.x <- if ("match.id" %in% prop.args && !is.null(match.id)) {
        propensity.func(x = x, trt = trt, match.id = match.id)
    } else propensity.func(x = x, trt = trt)

    probabilities <- check_probabilities(pi.x, trt, unique.trts)
    pi.x <- propensity_vector(probabilities, trt, unique.trts)
    weighting <- treatment.weights(trt, probabilities, target)
    wts <- if (method == "a_learning") rep(1, length(trt)) else weighting$weights

    extra.args <- NULL
    B.x <- NULL
    y.adj <- y
    if (!is.null(augment.func)) {
        scale <- attr(augment.func, "scale")
        expected <- if (linear.poisson) "arm.means" else
            if (is.owl || startsWith(loss, "sq_loss")) "response" else "link"
        gaussian <- identical(attr(augment.func, "family"), "gaussian")
        if (!is.null(scale) && scale != expected &&
            (!gaussian || linear.poisson || scale == "arm.means"))
            stop("Use ", expected, " scale for augmentation with this loss")
        center <- if (method == "a_learning" && family != "cox") pi.x else NULL
        values <- augmentation_values(augment.func, x, y, trt, center, match.id, by.arm = linear.poisson)
        if (!linear.poisson) {
            B.x <- values
            if (is.owl || loss == "sq_loss_angle") y.adj <- y - B.x else extra.args <- list(offset = B.x)
        }
    } else if (loss == "custom") {
        extra.args <- list(offset = rep(0, NROW(y)))
    }

    if (is.owl || angle) {
        x.tilde <- cbind(1, x)
        trt.multiplier <- rep(1, NROW(x))
    } else if (n.trts > 2L) {
        x.tilde <- create.design.matrix(x, pi.x, trt, y, method, reference.trt)
        trt.multiplier <- NULL
    } else {
        design <- create.design.matrix.binary.trt.split(x, pi.x, trt, method, reference.trt)
        trt.multiplier <- design$trt.multiplier
        x.tilde <- design$x
        if (!grepl("_(xgboost|gam)$", loss)) x.tilde <- trt.multiplier * x.tilde
    }

    if (n.trts > 2 && !is.owl && !angle)
    {
        all.cnames <- numeric(ncol(x.tilde))
        len.names  <- length(vnames) + 1
        for (tr in 1:(n.trts - 1))
        {
            idx.cur <- ((len.names * (tr - 1)) + 1):(len.names * tr)
            if (comparison.trts[tr] != 1 & comparison.trts[tr] != "1")
            {
                trt.name.cur <- comparison.trts[tr]
            } else
            {
                trt.name.cur <- "Trt1"
            }
            all.cnames[idx.cur] <- c( trt.name.cur,
                                      paste(vnames, tr, sep = ".") )
        }
    } else
    {
        if (comparison.trts[1] != 1 & comparison.trts[1] != "1")
        {
            trt.name.cur <- comparison.trts[1]
        } else
        {
            trt.name.cur <- "Trt1"
        }
        all.cnames <- c( trt.name.cur[1],
                         vnames )

        if (grepl("owl_", loss) & n.trts > 2)
        {
            all.cnames[1] <- "Trt"
        }
    }


    colnames(x.tilde) <- all.cnames


    # extra preparation needed for OWL-type losses
    if (grepl("owl_", loss))
    {
        intercept <- FALSE
        if (n.trts == 2)
        {
            family <- "binomial"
        } else
        {
            family <- "multinomial"
        }


        if (grepl("logistic_", loss) & grepl("lasso", loss) & !grepl("gam$", loss))
        {
            fit_fun <- "fit_logistic_loss_lasso"

            intercept <- TRUE
        } else if (grepl("logistic_", loss) & grepl("gam$", loss))
        {
            if (grepl("lasso", loss))
            {
                fit_fun <- "fit_logistic_loss_lasso_gam"
            } else
            {
                fit_fun <- "fit_logistic_loss_gam"
            }
        } else if (grepl("hinge_", loss))
        {
            fit_fun <- "fit_owl_hinge_loss"
        }


        if (grepl("flip_", loss))
        {
            if (n.trts == 2)
            {
                trt.y <- trt
                y.wt  <- abs(y.adj)

                # flip the trtmnt for negative response values
                idx.flip.1 <- y.adj < 0 & trt == unique.trts[1]
                idx.flip.2 <- y.adj < 0 & trt == unique.trts[2]
                trt.y[idx.flip.1] <- unique.trts[2]
                trt.y[idx.flip.2] <- unique.trts[1]
            } else
            {
                stop("Flipping loss not available for multiple treatments scenarios.")
            }
        } else
        {
            trt.y <- trt
            y.wt  <- y.adj - min(y.adj)
        }

        if (!any(y.wt > 0)) stop("Outcome weights are all zero")
        trt.y <- factor(trt.y, levels = unique.trts)
        fitted.model <- do.call(fit_fun, c(list(x = x.tilde, trt = trt, n.trts = n.trts,
                                                y = trt.y, wts = drop(wts) * drop(y.wt),
                                                family = family, intercept = intercept,
                                                match.id = match.id, trt.multiplier = trt.multiplier, ...), extra.args) )
    } else
    {
        if (linear.poisson) {
            fitted.model <- fit_poisson_augmented(x.tilde, y, wts, values, pi.x, method, ...)
        } else if (loss == "sq_loss_group_angle") {
            fitted.model <- fit_group_angle(x, y, trt, unique.trts, reference.idx, wts, match.id,
                                            B.x, augment.func, ...)
        } else if (angle && loss != "sq_loss_angle") {
            fitted.model <- fit_angle_glm(x, y, trt, unique.trts, reference.idx, wts, family,
                                          match.id, offset = B.x, ...)
        } else if (angle) {
            fitted.model <- fit_angle(x, y.adj, trt, unique.trts, reference.idx, wts, match.id, ...)
        } else if (loss == "custom")
        {
            fitted.model <- do.call(fit.custom.loss2, c(list(x = x.tilde, trt = trt, n.trts = n.trts,
                                                             y = y.adj, weights = wts, family = family,
                                                             match.id = match.id, ...), extra.args)  )

            if (!is.list(fitted.model) || !length(fitted.model) %in% 2:3 ||
                is.null(names(fitted.model))) stop("A custom fit must return a named list")
            if (length(fitted.model) == 3)
            {
                lst_names <- sort(names(fitted.model))
                if (any(lst_names != c("coefficients", "model", "predict")))
                {
                    stop("'fit.custom.loss' must return a list with elements 'coefficients', 'model', and 'predict'. If
                         underlying methodology does not return coefficients, the coefficients element can take the value NULL")
                }
            } else if (length(fitted.model) == 2)
            {
                lst_names <- sort(names(fitted.model))
                if (any(lst_names != c("model", "predict")))
                {
                    stop("'fit.custom.loss' must return a list with elements 'model' and 'predict'")
                }
                fitted.model <- c( fitted.model, list(coefficients = NULL) )
            }

            if (!is.function(fitted.model$predict))
            {
                stop("the 'predict' element of the list returned by 'fit.custom.loss' must be a function")
            }

        } else
        {
            # identify correct fitting function and call it
            fit_fun      <- paste0("fit_", loss)

            fitted.model <- do.call(fit_fun, c(list(x = x.tilde, trt = trt, n.trts = n.trts,
                                                    y = y.adj, wts = wts, family = family,
                                                    match.id = match.id, trt.multiplier = trt.multiplier, ...), extra.args)  )
        }
    }


    if (retcall && (refnull || is.owl)) this.call$reference.trt <- NULL


    # save extra results
    fitted.model$call                  <- this.call
    fitted.model$family                <- family
    fitted.model$loss                  <- loss
    fitted.model$method                <- method
    fitted.model$propensity.func       <- propensity.func
    fitted.model$augment.func          <- augment.func
    fitted.model$larger.outcome.better <- larger.outcome.better
    fitted.model$cutpoint              <- cutpoint
    fitted.model$var.names             <- vnames
    fitted.model$predictor.names       <- colnames(x)
    fitted.model$n.trts                <- n.trts
    fitted.model$comparison.trts       <- comparison.trts
    fitted.model$reference.trt         <- reference.trt
    fitted.model$trts                  <- unique.trts
    fitted.model$trt.received          <- trt
    fitted.model$pi.x                  <- pi.x
    fitted.model$y                     <- y


    fitted.model$augmentation <- B.x
    fitted.model$target <- target
    fitted.model$weights <- weighting$weights
    fitted.model$weight.diagnostics <- weighting$diagnostics
    fitted.model$nobs <- dims[1L]
    fitted.model$nvars <- dims[2L]
    bene.scores <- fitted.model$predict(x)

    if (NCOL(bene.scores) > 1)
    {
        cnames <- 1:NCOL(bene.scores)

        if (NCOL(bene.scores) == length(unique.trts))
        {
            for (t in 1:(n.trts))
            {
                cnames[t] <- paste0(unique.trts[t])
            }
        } else
        {
            for (t in 1:(n.trts - 1))
            {
                cnames[t] <- paste0(comparison.trts[t], "-vs-", reference.trt)
            }
        }
        colnames(bene.scores) <- cnames
    }

    attr(bene.scores, "comparison.trts") <- comparison.trts
    attr(bene.scores, "reference.trt")   <- reference.trt
    attr(bene.scores, "trts")            <- unique.trts

    fitted.model$benefit.scores          <- bene.scores



    if (NROW(fitted.model$benefit.scores) != NROW(y))
    {
        warning("predict function returned a vector of predictions not equal to the number of observations
                when applied to the whole sample. Please check predict function.")
    }

    fitted.model$threshold <- convert.cutpoint(cutpoint, bene.scores)
    fitted.model$recommended.trts <- predict.subgroup_fitted(fitted.model, newx = x, type = "trt.group")
    fitted.model$subgroup.trt.effects <- subgroup.effects(bene.scores, y, trt, pi.x, cutpoint,
                                                          larger.outcome.better, reference.trt,
                                                          weights = weighting$weights, tau = tau)
    fitted.model$individual.trt.effects <- suppressWarnings(treatment.effects.subgroup_fitted(fitted.model))
    class(fitted.model) <- "subgroup_fitted"
    fitted.model
}
