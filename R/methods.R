#' Methods for subgroup identification and treatment selection
#'
#' @name personalized_methods
#' @description
#' The \code{method} argument of \code{\link{fit.subgroup}} specifies how we
#' account for treatment assignment. The \code{loss} argument specifies both
#' the loss function and how we model the benefit score. For a table of the
#' available combinations, derivations and examples, see
#' \code{vignette("methods", package = "personalized")}. Each loss name is also
#' a help topic, e.g., \code{?sq_loss_group_angle}.
#'
#' @section Treatment assignment:
#' \describe{
#' \item{\link{method_weighting}}{Inverse probability weighting and overlap
#' weighting for two or more treatments.
#' \code{weighting}}
#' \item{\link{method_a_learning}}{Centering the treatment indicator for two
#' treatments.
#' \code{a_learning}}
#' }
#' See \code{\link{create.propensity.function}} for propensity score
#' estimation, \code{\link{treatment.weights}} for weights and effective sample
#' sizes and \code{\link{check.overlap}} for graphical diagnostics.
#'
#' @section Regression methods:
#' \describe{
#' \item{\link{method_lasso}}{Penalized linear benefit scores for continuous,
#' binary and count outcomes.
#' \code{sq_loss_lasso},
#' \code{logistic_loss_lasso},
#' \code{poisson_loss_lasso}}
#' \item{\link{method_gam}}{Generalized additive models with or without
#' variable selection.
#' \code{sq_loss_gam},
#' \code{logistic_loss_gam},
#' \code{poisson_loss_gam},
#' \code{sq_loss_lasso_gam},
#' \code{logistic_loss_lasso_gam},
#' \code{poisson_loss_lasso_gam}}
#' \item{\link{method_xgboost}}{Gradient boosted trees for squared error,
#' logistic and Poisson losses.
#' \code{sq_loss_xgboost},
#' \code{logistic_loss_xgboost},
#' \code{poisson_loss_xgboost}}
#' \item{\link{method_poisson_augmented}}{A linear correction to the Poisson
#' loss using fitted means under both treatments.
#' \code{poisson_loss_augmented}}
#' \item{\link{method_cox}}{Penalized Cox regression for right-censored
#' outcomes.
#' \code{cox_loss_lasso}}
#' \item{\link{method_custom}}{User-specified loss functions and fitting
#' procedures.
#' \code{custom}}
#' }
#' See \code{\link{create.augmentation.function}} for the choice of scale for
#' the outcome model.
#'
#' @section Outcome weighted learning:
#' \describe{
#' \item{\link{method_owl_logistic}}{Weighted logistic classification with
#' linear or additive scores.
#' \code{owl_logistic_loss_lasso},
#' \code{owl_logistic_flip_loss_lasso},
#' \code{owl_logistic_loss_gam},
#' \code{owl_logistic_flip_loss_gam},
#' \code{owl_logistic_loss_lasso_gam},
#' \code{owl_logistic_flip_loss_lasso_gam}}
#' \item{\link{method_owl_hinge}}{Weighted support vector machines.
#' \code{owl_hinge_loss},
#' \code{owl_hinge_flip_loss}}
#' }
#'
#' @section Angle-based methods for three or more treatments:
#' \describe{
#' \item{\link{method_angle_multivariate}}{Multivariate squared error with a
#' group lasso penalty.
#' \code{sq_loss_angle}}
#' \item{\link{method_angle_scalar}}{Scalar squared error with a ridge or group
#' lasso penalty.
#' \code{sq_loss_rd_angle},
#' \code{sq_loss_group_angle}}
#' \item{\link{method_angle_glm}}{Logistic and Poisson losses with a ridge
#' penalty.
#' \code{logistic_loss_angle},
#' \code{poisson_loss_angle}}
#' }
#' Penalized linear regression, Cox regression and outcome weighted multinomial
#' logistic regression also accommodate three or more treatments.
#'
#' @section Interpretation and evaluation:
#' Use \code{\link{predict.subgroup_fitted}} to obtain recommendations and
#' \code{\link{treatment.effects}} to convert scores to contrasts when
#' available. \code{\link{subgroup.effects}} compares treatments within
#' subgroups. \code{\link{summarize.subgroups}} describes the patients in each
#' subgroup. \code{\link{validate.subgroup}} assesses the fitting procedure by
#' resampling. \code{\link{policy.value}} estimates the mean outcome under a
#' fixed rule using independent randomized data.
#'
#' @references
#' Huling JD and Yu M (2021). Subgroup identification using the personalized
#' package. Journal of Statistical Software, 98(5), 1-60.
#' \doi{10.18637/jss.v098.i05}.
#'
#' Chen S, Tian L, Cai T and Yu M (2017). A general statistical framework for
#' subgroup identification and comparative treatment scoring. Biometrics, 73,
#' 1199-1209. \doi{10.1111/biom.12676}.
#'
#' @seealso \link{fit.subgroup}
#' @examples
#' # A randomized trial with three treatments
#' set.seed(721)
#' x <- matrix(rnorm(540), ncol = 3)
#' trt <- sample(1:3, nrow(x), replace = TRUE)
#' y <- x[, 1] + (trt - 2) * x[, 2] + rnorm(nrow(x))
#' fit <- fit.subgroup(x, y, trt, propensity.func = function(x, trt) 1/3,
#'                     loss = "sq_loss_group_angle", nfolds = 3)
#' head(treatment.effects(fit)$delta)
#' head(predict(fit, x, type = "trt.group"))
NULL

#' Weighting by the inverse probability of treatment
#'
#' @name method_weighting
#' @aliases weighting
#' @description
#' With \code{method = "weighting"}, a patient who receives treatment \eqn{a}
#' contributes weight \eqn{b(x)/p_a(x)}, where \eqn{p_a(x)} is the conditional
#' probability of receiving treatment \eqn{a}. Thus, given the covariates, each
#' treatment contributes equally in expectation.
#'
#' @section Two treatments:
#' We multiply the benefit score by 1 for the comparison treatment and by -1
#' for the reference treatment. With squared error loss, twice the population
#' minimizer is the conditional mean difference.
#'
#' @section Three or more treatments:
#' Specify the probability of the observed treatment for each patient or supply
#' a matrix with a column for each treatment. The latter is required for
#' overlap weights. See \link{method_lasso} and \link{method_angle_scalar} for
#' two ways of coding treatment.
#'
#' @section Target population:
#' The default is \eqn{b(x)=1}. With \code{target = "overlap"},
#' \eqn{b(x)=1/\sum_j p_j(x)^{-1}}. The latter gives less weight to covariate
#' values at which any one treatment is unlikely. The target population for
#' marginal comparisons changes accordingly. With a restricted model for the
#' score, the fitted rule can also change.
#'
#' @references
#' Chen S, Tian L, Cai T and Yu M (2017), Section 2 and Web Appendix G.
#' \doi{10.1111/biom.12676}.
#'
#' Li F and Li F (2019). Propensity score weighting for causal inference with
#' multiple treatments. \doi{10.1214/19-AOAS1282}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_a_learning}, \link{treatment.weights}, \link{check.overlap}
NULL

#' A-learning for two treatments
#'
#' @name method_a_learning
#' @aliases a_learning
#' @description
#' With \code{method = "a_learning"}, we multiply the benefit score by
#' \eqn{A-p(x)}, where \eqn{A} indicates the comparison treatment and
#' \eqn{p(x)} is its conditional probability. Each patient has unit weight when
#' fitting the model.
#'
#' @section Interpretation:
#' The two multipliers differ by one. With squared error loss the population
#' minimizer is the conditional mean difference. For logistic and Poisson
#' losses the score is a difference on the link scale. See
#' \code{\link{treatment.effects}} for the transformation to the outcome scale.
#'
#' @section Choice of method:
#' Centering avoids large inverse probabilities in the fitting criterion. When
#' \eqn{p(x)} is near 0 or 1 there is little information on the treatment
#' contrast. For squared error the conditional curvature is \eqn{p(x)(1-p(x))}.
#' The package uses inverse probability weights for subgroup comparisons.
#'
#' @section Restrictions:
#' Use weighting for three or more treatments, overlap weights and outcome
#' weighted learning. For binary treatments the propensity function always
#' returns the probability of the second level when its output is a vector. The
#' package accounts for the choice of reference.
#'
#' @references
#' Lu W, Zhang HH and Zeng D (2013). Variable selection for optimal treatment
#' decision. \doi{10.1177/0962280211428383}.
#'
#' Chen S, Tian L, Cai T and Yu M (2017), Section 2. \doi{10.1111/biom.12676}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_weighting}, \link{create.augmentation.function}
NULL

#' Penalized linear benefit scores
#'
#' @name method_lasso
#' @aliases sq_loss_lasso logistic_loss_lasso poisson_loss_lasso
#' @description
#' We model the benefit score as a linear function of the covariates. The lasso
#' selects treatment-covariate interactions. A covariate can be highly
#' prognostic and have little bearing on the choice of treatment.
#'
#' @section Outcome and loss:
#' Use \code{sq_loss_lasso} for squared error, \code{logistic_loss_lasso} for
#' binary outcomes and \code{poisson_loss_lasso} for counts. The corresponding
#' inverse links are the identity, inverse logit and exponential. The outcome
#' model supplied to \code{augment.func} enters on the link scale.
#'
#' @section Two treatments:
#' With weighting the comparison and reference linear predictors are
#' \eqn{g(x)+f(x)} and \eqn{g(x)-f(x)}, where \eqn{g(x)} is the offset. With
#' A-learning they are \eqn{g(x)+(1-p(x))f(x)} and \eqn{g(x)-p(x)f(x)}. Apply
#' the inverse link to each before taking their difference.
#'
#' @section Three or more treatments:
#' We use weighting and constrain the treatment scores to sum to zero. We
#' report each score minus the reference score. The penalty is applied to the
#' free coefficient vectors. Changing the reference can thus change which
#' interactions we select. For selection across treatments see
#' \link{method_angle_scalar}.
#'
#' @section Tuning:
#' Arguments such as \code{alpha}, \code{nfolds} and \code{foldid} are passed
#' to \code{\link[glmnet]{cv.glmnet}}. The treatment main effects are
#' unpenalized. A linear model can miss interactions for which the benefit
#' varies nonlinearly with a covariate.
#'
#' @references
#' Tian L, Alizadeh AA, Gentles AJ and Tibshirani R (2014). A simple method for
#' estimating interactions between a treatment and a large number of
#' covariates. \doi{10.1080/01621459.2014.951443}.
#'
#' Chen S, Tian L, Cai T and Yu M (2017), Section 2 and Web Appendix G.
#' \doi{10.1111/biom.12676}.
#'
#' Friedman J, Hastie T and Tibshirani R (2010). Regularization paths for
#' generalized linear models via coordinate descent.
#' \doi{10.18637/jss.v033.i01}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_gam}, \link{method_xgboost}, \link{treatment.effects}
NULL

#' Additive benefit scores
#'
#' @name method_gam
#' @aliases sq_loss_gam logistic_loss_gam poisson_loss_gam sq_loss_lasso_gam
#' logistic_loss_lasso_gam poisson_loss_lasso_gam
#' @description
#' For two treatments we use a generalized additive model to estimate
#' \eqn{f(x)=\beta_0+\sum_j f_j(x_j)}. We allow the benefit to vary smoothly
#' with a continuous covariate. We use a linear term for a binary covariate.
#'
#' @section Choice of variables:
#' Use \code{sq_loss_gam}, \code{logistic_loss_gam} or \code{poisson_loss_gam}
#' to include all covariates. The corresponding options
#' \code{sq_loss_lasso_gam}, \code{logistic_loss_lasso_gam} and
#' \code{poisson_loss_lasso_gam} first fit a linear model with a lasso penalty
#' and use the selected covariates in the additive model. This can
#' substantially reduce the number of smooths. It can also exclude a covariate
#' for which the benefit is U-shaped.
#'
#' @section Interpretation:
#' Both weighting and A-learning are available. The score has the same
#' interpretation as in \link{method_lasso}. Additivity restricts how the
#' benefit can vary jointly with two or more covariates.
#'
#' @references
#' Huling JD and Yu M (2021). Subgroup identification using the personalized
#' package. \doi{10.18637/jss.v098.i05}.
#'
#' Wood SN (2004). Stable and efficient multiple smoothing parameter estimation
#' for generalized additive models. \doi{10.1198/016214504000000980}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_owl_logistic}, \link{method_xgboost}
NULL

#' Gradient boosted trees for the benefit score
#'
#' @name method_xgboost
#' @aliases sq_loss_xgboost logistic_loss_xgboost poisson_loss_xgboost
#' @description
#' For two treatments we fit a sum of regression trees. Use
#' \code{sq_loss_xgboost} for squared error, \code{logistic_loss_xgboost} for
#' binary outcomes and \code{poisson_loss_xgboost} for counts. Both weighting
#' and A-learning are available.
#'
#' @section Fitting and interpretation:
#' For a predictor \eqn{v=g+mf} and inverse link \eqn{h}, the gradient with
#' respect to the tree prediction is \eqn{wm(h(v)-y)} and the second derivative
#' is \eqn{wm^2 h'(v)}. Here \eqn{m} is the treatment multiplier and \eqn{w} is
#' the fitting weight. The tree prediction estimates the benefit score. For
#' example, twice the score estimates the mean difference under weighting with
#' squared error loss.
#'
#' @section Tuning:
#' Supply one set of tree parameters in \code{params}, e.g.,
#' \code{list(max_depth = 2, eta = 0.05)}. Use \code{nrounds}, \code{nfold} and
#' \code{early_stopping_rounds} to control cross-validation for the number of
#' boosting iterations. This does not tune the depth or learning rate. Deeper
#' trees allow the contribution of one covariate to depend on the values of
#' others and can require substantially more data.
#'
#' @references
#' Chen T and Guestrin C (2016). XGBoost: A scalable tree boosting system.
#' \doi{10.1145/2939672.2939785}.
#'
#' Chen S, Tian L, Cai T and Yu M (2017), Section 2, for the treatment scoring
#' framework. \doi{10.1111/biom.12676}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_lasso}, \link{method_gam}, \link{treatment.effects}
NULL

#' Poisson loss with a linear augmentation term
#'
#' @name method_poisson_augmented
#' @aliases poisson_loss_augmented
#' @description
#' For counts and two treatments, \code{poisson_loss_augmented} uses estimates
#' of both treatment-specific means to adjust the estimating equation. The
#' fitted rule can be applied without fitting or evaluating an outcome model in
#' new patients.
#'
#' @section Correction:
#' Let \eqn{u_a} denote the fitted mean under treatment \eqn{a}, \eqn{p} the
#' probability of the comparison treatment and \eqn{m_a} the treatment
#' multiplier. Define \eqn{r_a=u_a-\exp(m_a t)}. The fit replaces \eqn{Y} by
#' \eqn{Y-c}, where \eqn{c=(1-p)r_1+p r_0}. With \code{correction = "pilot"} we
#' choose \eqn{t} so that \eqn{\exp(m_1 t)-\exp(m_0 t)=u_1-u_0}. With
#' \code{correction = "zero"} we set \eqn{t=0}.
#'
#' @section Outcome model and penalty:
#' Supply fitted arm means with \code{create.augmentation.function("poisson",
#' scale = "arm.means")} (the default) or return a matrix with a column named
#' for each treatment. The adjusted outcome can be negative. A positive ridge
#' penalty on all coefficients, including the treatment main effect, bounds the
#' objective below. The penalty parameter \code{lambda} defaults to 1 on the
#' summed loss scale.
#'
#' @section Interpretation:
#' The correction is common to both arms. With the true treatment probabilities
#' its contribution to the population score equation is zero. Its effect on
#' precision depends on the quality of the fitted means and the pilot. The
#' package implements the pilot and ridge choices described here. See
#' \link{method_lasso} for Poisson regression with a common offset.
#'
#' @references
#' Chen S, Tian L, Cai T and Yu M (2017), Web Appendix B, for linear
#' augmentation and the efficiency calculation near zero.
#' \doi{10.1111/biom.12676}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{create.augmentation.function}, \link{treatment.effects}
NULL

#' Penalized Cox regression for right-censored outcomes
#'
#' @name method_cox
#' @aliases cox_loss_lasso
#' @description
#' Use \code{loss = "cox_loss_lasso"} with a right-censored
#' \code{\link[survival]{Surv}} response. We minimize the penalized negative
#' Cox partial log likelihood with treatment-modified covariates. We orient the
#' score so that larger values favor longer survival.
#'
#' @section Interpretation:
#' Under the working proportional hazards model the fitted log hazard ratio for
#' the comparison treatment relative to the reference is minus twice the
#' reported score with binary weighting and minus the score with A-learning.
#' With three or more treatments we use weighting and report negative
#' differences in log relative hazards.
#'
#' @section Limitations:
#' A hazard ratio alone does not determine a difference in survival
#' probabilities or mean survival times. The transformation \code{gamma}
#' returned for two treatments is retained for compatibility. For comparisons
#' in units of time use \code{\link{subgroup.effects}} with a common
#' restriction time \code{tau}. Interpretation requires adequate follow-up and
#' appropriate assumptions on censoring.
#'
#' @references
#' Tian L, Alizadeh AA, Gentles AJ and Tibshirani R (2014), for modified
#' covariates. \doi{10.1080/01621459.2014.951443}.
#'
#' Simon N, Friedman J, Hastie T and Tibshirani R (2011). Regularization paths
#' for Cox's proportional hazards model via coordinate descent.
#' \doi{10.18637/jss.v039.i05}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_lasso}, \link{treatment.effects}, \link{subgroup.effects}
NULL

#' Outcome weighted logistic regression
#'
#' @name method_owl_logistic
#' @aliases owl_logistic_loss_lasso owl_logistic_flip_loss_lasso
#' owl_logistic_loss_gam owl_logistic_flip_loss_gam owl_logistic_loss_lasso_gam
#' owl_logistic_flip_loss_lasso_gam
#' @description
#' We use treatment as the class label and multiply the treatment weight by a
#' function of the outcome. The outcome can be continuous, binary or a count.
#' This approach is useful when we are primarily interested in which treatment
#' to recommend.
#'
#' @section Two treatments:
#' Let \eqn{R} be the outcome less the response-scale augmentation, if
#' supplied. The default class weight is proportional to \eqn{R-\min_i R_i}.
#' With \code{flip} we reverse the treatment label for patients with negative
#' residuals and use \eqn{|R|}. A large negative minimum can give patients with
#' small residuals considerable weight in the shifted fit.
#'
#' @section Choice of score:
#' Use \code{owl_logistic_loss_lasso} for a linear score,
#' \code{owl_logistic_loss_gam} for an additive score or
#' \code{owl_logistic_loss_lasso_gam} for an additive score after linear
#' screening. The corresponding options for reversing labels are
#' \code{owl_logistic_flip_loss_lasso}, \code{owl_logistic_flip_loss_gam} and
#' \code{owl_logistic_flip_loss_lasso_gam}.
#'
#' @section Three or more treatments:
#' Only \code{owl_logistic_loss_lasso} is available. We fit a weighted
#' multinomial model and compare the scores for all treatments. The model uses
#' treatment level order and ignores \code{reference.trt}.
#'
#' @section Interpretation:
#' With shifted rewards the difference in class logits estimates the log ratio
#' of conditional mean shifted rewards under correct weighting and an adequate
#' model. Subtracting a common quantity preserves the ordering of the means but
#' changes their ratio. With reversed labels this ratio interpretation no
#' longer applies.
#'
#' @references
#' Xu Y, Yu M, Zhao YQ, Li Q, Wang S and Shao J (2015). Regularized outcome
#' weighted subgroup identification for differential treatment effects.
#' \doi{10.1111/biom.12322}.
#'
#' Chen S, Tian L, Cai T and Yu M (2017), p. 1203, for handling negative
#' outcomes. \doi{10.1111/biom.12676}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_owl_hinge}, \link{method_gam}, \link{treatment.effects}
NULL

#' Outcome weighted support vector machines
#'
#' @name method_owl_hinge
#' @aliases owl_hinge_loss owl_hinge_flip_loss
#' @description
#' For two treatments we fit a support vector machine with an
#' observation-specific cost. With class label \eqn{T} equal to 1 or -1 the
#' loss is \eqn{\max(0,1-Tf(x))}. The fitted margin determines which treatment
#' we recommend.
#'
#' @section Choice of weights:
#' With \code{owl_hinge_loss} we multiply the treatment weight by \eqn{R-\min_i
#' R_i}, where \eqn{R} is the outcome less any augmentation. With
#' \code{owl_hinge_flip_loss} we reverse the label if \eqn{R<0} and use
#' \eqn{|R|}. See \link{method_owl_logistic}.
#'
#' @section Tuning and interpretation:
#' A nonlinear kernel allows complex decision boundaries. We tune by weighted
#' classification accuracy. Inspect the solver status in
#' \code{\link{weighted.ksvm}} when assessing convergence. The magnitude of the
#' margin has no direct interpretation as a treatment effect.
#'
#' @references
#' Zhao Y, Zeng D, Rush AJ and Kosorok MR (2012). Estimating individualized
#' treatment rules using outcome weighted learning.
#' \doi{10.1080/01621459.2012.695674}.
#'
#' Chen S, Tian L, Cai T and Yu M (2017), p. 1203. \doi{10.1111/biom.12676}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{weighted.ksvm}, \link{method_owl_logistic}
NULL

#' Angle-based multivariate least squares
#'
#' @name method_angle_multivariate
#' @aliases sq_loss_angle
#' @description
#' For \eqn{K} treatments, \eqn{K\ge 3}, \code{sq_loss_angle} assigns each
#' treatment a unit vector \eqn{v_a} at a vertex of a regular simplex. Each
#' patient contributes a vector of \eqn{K-1} responses even when the outcome is
#' univariate.
#'
#' @section Response and interpretation:
#' Let \eqn{R=Y-g(X)}, where \eqn{g} is a common prediction or zero. We regress
#' \eqn{K R v_A} on the covariates using treatment weights. For fitted vector
#' \eqn{G(x)} the treatment scores are \eqn{s_a(x)=(K-1)v_a^\top G(x)/K}. The
#' factor \eqn{(K-1)/K} puts differences in the scores on the mean difference
#' scale. The reference determines which differences are reported.
#'
#' @section Penalty:
#' We use \code{\link[glmnet]{cv.glmnet}} with \code{family = "mgaussian"}. By
#' default the group lasso selects a covariate jointly across the \eqn{K-1}
#' responses. The multivariate regression uses a standard regularization path.
#' A large common prognostic component can increase variability in the
#' transformed response. See \link{method_angle_scalar} for a regression of the
#' scalar outcome.
#'
#' @references
#' Qi Z, Liu D, Fu H and Liu Y (2020). Multi-armed angle-based direct learning
#' for estimating optimal individualized treatment rules with various outcomes.
#' Equations (10)-(14). \doi{10.1080/01621459.2018.1529597}.
#'
#' Yuan M and Lin Y (2006). Model selection and estimation in regression with
#' grouped variables. \doi{10.1111/j.1467-9868.2005.00532.x}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_angle_scalar}, \link{method_angle_glm}
NULL

#' Angle-based least squares for a scalar response
#'
#' @name method_angle_scalar
#' @aliases sq_loss_rd_angle sq_loss_group_angle
#' @description
#' For \eqn{K\ge 3} treatments, let \eqn{v_a} be the unit simplex vertex for
#' treatment \eqn{a}. Model \eqn{F(x)=\beta_0+\sum_j x_j\beta_j}, where each
#' coefficient is a vector of length \eqn{K-1}. The scalar residual for a
#' patient receiving treatment \eqn{A} is \eqn{Y-g(X)-v_A^\top F(X)}.
#'
#' @section Interpretation:
#' The difference \eqn{(v_a-v_b)^\top F(x)} estimates the conditional mean
#' difference between treatments \eqn{a} and \eqn{b}. For residual learning
#' supply an estimate of the equally weighted average of the treatment-specific
#' conditional means via \code{augment.func}. The default is zero.
#'
#' @section Penalty and grouping:
#' Use \code{sq_loss_rd_angle} for ridge regression if many covariates may
#' modify treatment effects. Use \code{sq_loss_group_angle} for group lasso
#' selection. Its penalty is \eqn{\lambda\sum_j\|\beta_j\|_2}. For example,
#' with four treatments each covariate has three coefficients. Setting all
#' three to zero removes that covariate from every treatment contrast. Both
#' penalties leave \eqn{\beta_0} unpenalized.
#'
#' @section Tuning:
#' The ridge fit uses \code{\link[glmnet]{cv.glmnet}} without rescaling the
#' modified columns. The group lasso fit selects among 30 fractions of the
#' smallest penalty yielding no selected interactions, down to 0.01, by default.
#' Use \code{nfolds} or \code{foldid} to specify folds.
#' With \code{standardize = TRUE} the group lasso standardizes covariates within each training fold.
#' An augmentation function used during tuning must accept \code{newx}. A
#' single positive \code{lambda} skips tuning for the group lasso.
#'
#' @references
#' Qi Z, Liu D, Fu H and Liu Y (2020), equation (16), for scalar simplex
#' regression. \doi{10.1080/01621459.2018.1529597}.
#'
#' Meng H and Qiao X (2022). Augmented direct learning for conditional average
#' treatment effect estimation with double robustness. Section 3.2, equations
#' (6)-(7). \doi{10.1214/22-EJS2025}.
#'
#' Yuan M and Lin Y (2006), for the group lasso penalty.
#' \doi{10.1111/j.1467-9868.2005.00532.x}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_angle_multivariate}, \link{method_angle_glm},
#' \link{create.augmentation.function}
NULL

#' Angle-based logistic and Poisson regression
#'
#' @name method_angle_glm
#' @aliases logistic_loss_angle poisson_loss_angle
#' @description
#' For three or more treatments use \code{logistic_loss_angle} for a binary
#' outcome and \code{poisson_loss_angle} for a count. We use the scalar linear
#' predictor \eqn{g(x)+v_a^\top F(x)} for treatment \eqn{a}, where the
#' \eqn{v_a} are the unit vertices of a regular simplex.
#'
#' @section Interpretation:
#' The treatment scores sum to zero on the link scale. The reported contrasts
#' are differences in log odds or log means under the working model. Use
#' \code{\link{treatment.effects}} for risk differences or differences in mean
#' counts. These depend on the common offset \eqn{g}, even though the ranking
#' of the fitted predictors at fixed \eqn{F} does not.
#'
#' @section Penalty:
#' We use a ridge penalty on the treatment-covariate interactions and leave the
#' treatment main effects unpenalized. Scale covariates as appropriate before
#' fitting. The penalty shrinks all interactions and does not perform variable
#' selection.
#'
#' @section Relation to published methods:
#' Qi et al. give a logistic formulation with simplex coding. The ridge
#' penalty, common offset and extension to the Poisson loss describe the
#' implementation in this package.
#'
#' @references
#' Qi Z, Liu D, Fu H and Liu Y (2020), equations (18) and (22).
#' \doi{10.1080/01621459.2018.1529597}.
#'
#' Chen S, Tian L, Cai T and Yu M (2017), for the treatment scoring framework.
#' \doi{10.1111/biom.12676}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_angle_scalar}, \link{method_lasso}, \link{treatment.effects}
NULL

#' User-specified loss functions for two treatments
#'
#' @name method_custom
#' @aliases custom
#' @description
#' Supply \code{fit.custom.loss} to \code{\link{fit.subgroup}} to fit a
#' two-treatment model with weighting or A-learning. This allows the user to
#' specify the loss, penalty and procedure for tuning the model.
#'
#' @section Fitting and prediction:
#' The function must accept \code{x}, \code{y}, \code{weights} and a final
#' \code{...}. The design matrix supplied for fitting includes the modified
#' treatment main effect and interactions. Use the supplied observation
#' weights. Return a named list with elements \code{model} and \code{predict},
#' and optionally \code{coefficients}. The prediction function receives the
#' original covariates. Include the treatment main effect when computing the
#' benefit score. See \code{\link{fit.subgroup}} for examples.
#'
#' @section Interpretation:
#' Check the population minimizer of the proposed criterion. For example, a
#' derivative at zero that is nonlinear in the response may yield a rule that
#' compares means of a transformed outcome. The package does not infer a
#' transformation from a custom score to the conditional mean difference.
#'
#' @references
#' Chen S, Tian L, Cai T and Yu M (2017), Section 2, for conditions on the loss
#' function. \doi{10.1111/biom.12676}.
#'
#' @seealso \link{fit.subgroup}, \link{personalized_methods},
#' \link{method_weighting}, \link{method_a_learning}
NULL
