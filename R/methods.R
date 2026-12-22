#' Methods for subgroup identification and treatment selection
#'
#' @name personalized_methods
#' @description
#' The \code{method} argument of \code{\link{fit.subgroup}} specifies how we
#' account for treatment assignment. We specify the loss function, model
#' for the benefit score and penalty separately or use the full names
#' below. For example, \code{loss = "logistic", penalty = "group_lasso"}
#' and \code{loss = "logistic_loss_group_angle"} give the same fit for three
#' or more treatments. See \code{\link{score.options}} for the available
#' combinations. For derivations and examples, see
#' \code{vignette("methods", package = "personalized")}. Each loss name is also
#' a help topic, e.g., \code{?sq_loss_group_angle}.
#'
#' @section Treatment assignment:
#' \describe{
#' \item{\link{method_weighting}}{Inverse probability weights, overlap
#' weights and balancing weights for two or more treatments.
#' \code{weighting}}
#' \item{\link{method_a_learning}}{Centering the treatment indicator for two
#' treatments.
#' \code{a_learning}}
#' }
#' See \code{\link{create.propensity.function}} for propensity score
#' estimation, \code{\link{treatment.weights}} for weights and effective sample
#' sizes, \code{\link{create.balancing.function}} for balancing weights,
#' \code{\link{covariate.balance}} for comparisons of covariate distributions,
#' and \code{\link{plotBalance}} and \code{\link{check.overlap}} for
#' graphical diagnostics.
#'
#' @section Models for the benefit score:
#' \describe{
#' \item{\link{method_lasso}}{Penalized linear benefit scores for continuous,
#' binary and count outcomes.
#' \code{sq_loss_lasso},
#' \code{logistic_loss_lasso},
#' \code{poisson_loss_lasso}}
#' \item{\link{method_gam}}{Generalized additive models for two or more
#' treatments. The last three options use linear screening for two treatments.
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
#' We estimate a score for each treatment and compare the scores with
#' that of a common reference treatment. The reference determines which
#' contrasts we report. The choice of reference does not affect the
#' estimated scores in the angle-based methods.
#' \describe{
#' \item{\link{method_angle_multivariate}}{Multivariate squared error with a
#' group lasso, group elastic net or ridge penalty.
#' \code{sq_loss_angle}}
#' \item{\link{method_angle_scalar}}{Scalar squared error with a ridge,
#' group lasso or group elastic net penalty.
#' \code{sq_loss_rd_angle},
#' \code{sq_loss_group_angle}}
#' \item{\link{method_angle_glm}}{Logistic and Poisson losses with ridge
#' or group penalties.
#' \code{logistic_loss_angle},
#' \code{poisson_loss_angle},
#' \code{logistic_loss_group_angle},
#' \code{poisson_loss_group_angle}}
#' }
#' For three or more treatments we can also estimate
#' \link[=method_lasso]{linear benefit scores} using modified covariates,
#' fit a \link[=method_cox]{Cox model} or use
#' \link[=method_owl_logistic]{outcome weighted multinomial classification}.
#'
#' @section Propensity scores and outcome regression:
#' Set \code{augment.func = TRUE} to use the default outcome regression
#' for the selected loss. See \link{linear_augmentation} for logistic
#' and Poisson losses and \link{create.augmentation.function} for
#' specifying the outcome regression.
#'
#' \code{\link{fit.nuisance}} estimates assignment probabilities or
#' conditional means under each treatment. By default, \code{\link{fit.subgroup}}
#' retains these models when we use \code{\link{create.propensity.function}}
#' and \code{\link{create.augmentation.function}}. For predictions from
#' a rule estimated without each patient's fold, see
#' \code{\link{crossfit.subgroup}}.
#'
#' @section Interpretation and evaluation:
#' Use \code{\link{predict.subgroup_fitted}} to obtain recommendations and
#' \code{\link{treatment.effects}} to convert scores to contrasts when
#' available. \code{\link{subgroup.effects}} compares outcomes by treatment
#' within each recommendation group. \code{\link{subgroup.compare}} estimates
#' differences in the same treatment effect across prespecified subgroups,
#' including overlapping subgroups.
#' \code{\link{summarize.subgroups}} describes the patients in each
#' subgroup. \code{\link{validate.subgroup}} assesses the fitting procedure by
#' resampling. \code{\link{policy.value}} estimates the mean outcome under a
#' fixed rule or compares two rules in a specified target population.
#' For fixed rules it provides balance diagnostics within recommendation
#' groups and intervals for rule values and differences. For cross-fitted
#' rules it reports point estimates. \code{\link{policy.compare}} estimates
#' differences in mean outcomes between several fixed rules and a common
#' reference and provides simultaneous confidence intervals.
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

#' Weighting for a common target population
#'
#' @name method_weighting
#' @aliases weighting
#' @description
#' With inverse probability weighting, a patient who receives treatment \eqn{a}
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
#' For inverse probability weighting specify the probability of the observed
#' treatment for each patient or supply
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
#' @section Balancing weights:
#' Alternatively, we can choose weights for the patients receiving each
#' treatment to approximate a common target distribution of the covariates.
#' Energy and kernel balancing minimize discrepancies between covariate
#' distributions with a penalty on weight variability (Huling and Mak,
#' 2024, Kallus, 2020). Stable and entropy balancing constrain differences
#' in means of specified functions of the covariates (Zubizarreta, 2015,
#' Hainmueller, 2012, Wang and Zubizarreta, 2020).
#' In \code{\link{fit.subgroup}}, supply the weights directly or specify
#' a function that computes them, e.g., \code{\link{create.balancing.function}}.
#' With stable weights, \code{target} in \code{create.balancing.function()}
#' specifies functions whose means should agree with their target means.
#' The argument \code{balance} specifies functions whose means should agree
#' across treatments. The two formulas can include different terms and have
#' different tolerances.
#' Given weights \eqn{v_i} for the treatments received, we use
#' \deqn{w_i = n v_i / \sum_{j:A_j=A_i} v_j,}
#' where \eqn{n} is the sample size. Each treatment then contributes the
#' same total weight regardless of the original scale. This normalization
#' reproduces inverse weighting by the observed treatment proportions when
#' the weights are constant within treatments.
#'
#' For a target other than the empirical distribution, supply the relative
#' mass of each patient in that target via \code{target.weights}.
#' Agreement of a few covariate means alone does not ensure that the
#' treatment groups represent the same covariate distribution. See
#' \code{\link{covariate.balance}} for comparisons within subgroups.
#' @references
#' Chen S, Tian L, Cai T and Yu M (2017), Section 2 and Web Appendix G.
#' \doi{10.1111/biom.12676}.
#'
#' Li F and Li F (2019). Propensity score weighting for causal inference with
#' multiple treatments. \doi{10.1214/19-AOAS1282}.
#'
#' Hainmueller J (2012). Entropy balancing for causal effects.
#' \doi{10.1093/pan/mpr025}.
#'
#' Huling JD and Mak S (2024). Energy balancing of covariate distributions.
#' \doi{10.1515/jci-2022-0029}.
#'
#' Zubizarreta JR (2015). Stable weights that balance covariates for
#' estimation with incomplete outcome data. \doi{10.1080/01621459.2015.1023805}.
#'
#' Wang Y and Zubizarreta JR (2020). Minimal dispersion approximately
#' balancing weights. \doi{10.1093/biomet/asz050}.
#'
#' Kallus N (2020). Generalized optimal matching methods for causal inference,
#' Definition 14 and Proposition 15. \url{https://jmlr.org/papers/v21/19-120.html}.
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
#' Use weighting for three or more treatments, overlap or balancing weights and outcome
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
#' inverse links are the identity, inverse logit and exponential. For
#' logistic and Poisson losses, \code{augment.func = TRUE} specifies
#' \link{linear_augmentation}. In this case \eqn{g=0} below. A function
#' returning a common link prediction supplies an offset \eqn{g}.
#'
#' @section Two treatments:
#' With weighting the comparison and reference linear predictors are
#' \eqn{g(x)+f(x)} and \eqn{g(x)-f(x)}, where \eqn{g(x)} is the offset. With
#' A-learning they are \eqn{g(x)+(1-p(x))f(x)} and \eqn{g(x)-p(x)f(x)}. Apply
#' the inverse link to each before taking their difference. For new patients
#' \code{\link{treatment.effects}} evaluates the retained nuisance models to
#' obtain the offset and, for A-learning, the probability of treatment.
#'
#' @section Three or more treatments:
#' We use weighting and constrain the treatment scores to sum to zero. We
#' report each score minus the reference score. The penalty is applied to the
#' free coefficient vectors. Changing the reference can thus change which
#' interactions we select. For selection across treatments see
#' \link{method_angle_scalar}.
#'
#' @section Tuning:
#' With linear augmentation we penalize the slopes by the lasso and
#' include a ridge penalty on all coefficients. See \link{linear_augmentation}
#' for the tuning parameters. In the absence of a linear correction we
#' pass \code{alpha}, \code{nfolds} and \code{foldid} to
#' \code{\link[glmnet]{cv.glmnet}} and leave the treatment main effects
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
#' With squared error, logistic or Poisson loss we estimate an additive
#' benefit score. Each continuous covariate contributes a smooth function
#' and each binary covariate contributes a linear term. We center each
#' contribution over the training observations before multiplying by the
#' treatment indicator or simplex coordinate. Thus the constant term is the
#' unweighted training mean of the fitted score.
#'
#' @section Treatment comparisons:
#' For two treatments we estimate \eqn{f(x)=\beta_0+\sum_j f_j(x_j)}
#' by weighting or A-learning. For \eqn{K} treatments with \eqn{K>2}
#' we use weighting and model the linear predictor under treatment
#' \eqn{a} as
#' \deqn{g(x)+v_a^\top\{\beta_0+\sum_j F_j(x_j)\},}
#' where \eqn{g} is a common offset, \eqn{v_a} is the unit simplex
#' vertex for treatment \eqn{a} and \eqn{F_j} has \eqn{K-1} components.
#' See \link{method_angle_scalar} and \link{method_angle_glm}.
#' The smoothing parameter for each covariate is shared across coordinates.
#' The curves may differ across treatments. A change of orthonormal
#' coordinates preserves the sum of the quadratic penalties.
#'
#' For a comparison with treatment \eqn{r}, the contribution of covariate
#' \eqn{j} is \eqn{(v_a-v_r)^\top F_j(x_j)}. See
#' \code{\link{predict.subgroup_fitted}} with \code{type = "terms"}.
#'
#' @section Choice of variables:
#' With \code{model = "gam"}, all covariates enter the additive model
#' by default, apart from constant columns. For two treatments, with
#' \code{screen = "lasso"} we first fit a linear score
#' with a lasso penalty and retain the selected covariates. This can
#' reduce the number of smooths substantially. It can also exclude a
#' covariate for which the benefit is U-shaped.
#'
#' The usual smoothing penalty leaves the linear component of a smooth
#' unpenalized. With \code{select = TRUE}, a second penalty allows shrinkage
#' of the entire smooth toward zero (Marra and Wood, 2011). With
#' \code{select = "all"}, a separate penalty is applied to the squared
#' norm of the coefficient vector of each binary covariate. For two
#' treatments this is the squared coefficient. The treatment main effect is
#' unpenalized. These penalties can result in negligible fitted effects.
#' They generally do not yield exact zeros. See \link[mgcv]{gam.selection}
#' and \link[mgcv]{gam.models}. We use centered thin plate regression
#' splines via \code{\link[mgcv]{ti}}. With three or more treatments we
#' use a single identity penalty for each penalized binary term and
#' link the corresponding smooths by covariate. The same training values
#' determine the basis in each coordinate. We set \code{idLinksBases}
#' and \code{scalePenalty} to \code{FALSE} in \code{\link[mgcv]{gam.control}}
#' to avoid pooling repeated copies of each covariate and rescaling
#' penalties by coordinate.
#'
#' The argument \code{method.gam} specifies the criterion for estimating
#' the smoothing parameters, e.g., \code{"REML"} for restricted maximum
#' likelihood. For three or more treatments the default is \code{"REML"}.
#' For two treatments we use the default in \code{\link[mgcv]{gam}}.
#' With three or more treatments and no supplied \code{control}, the
#' Newton convergence tolerance for smoothing parameter selection is
#' \code{1e-8}. A supplied \code{sp} vector has one entry per shared
#' penalty. With \code{select = "all"}, the binary covariates occur first.
#' Next, each smooth has an entry for curvature and, with selection, a
#' second entry for its linear component. Each set of covariates follows
#' the column order of \code{x}. Omit \code{paraPen}, \code{H} and
#' \code{min.sp} for these fits.
#
#' With linear screening the default \code{gamma} is
#' \eqn{\sqrt{(p+1)/(s+1)}}, where \eqn{p} is the number of covariates
#' before screening and \eqn{s} is the number of retained smooths.
#' Without screening the default is 1.
#'
#' @section Interpretation:
#' For two treatments the score has the same interpretation as in
#' \link{method_lasso}. With three or more treatments the squared error
#' scores estimate conditional mean differences. With logistic and Poisson
#' losses they estimate contrasts on the linear predictor scale.
#' \code{\link{treatment.effects}} accounts for the common offset in the
#' transformation to the outcome scale. Additivity restricts how the
#' score can vary jointly with two or more covariates.
#'
#' @references
#' Huling JD and Yu M (2021). Subgroup identification using the personalized
#' package. \doi{10.18637/jss.v098.i05}.
#'
#' Wood SN (2004). Stable and efficient multiple smoothing parameter estimation
#' for generalized additive models. \doi{10.1198/016214504000000980}.
#'
#' Marra G and Wood SN (2011). Practical variable selection for generalized
#' additive models. \doi{10.1016/j.csda.2011.02.004}.
#'
#' Qi Z, Liu D, Fu H and Liu Y (2020). Multi-armed angle-based direct
#' learning for estimating optimal individualized treatment rules with
#' various outcomes. \doi{10.1080/01621459.2018.1529597}.
#'
#' Park H, Petkova E, Tarpey T and Ogden RT (2022). A sparse additive
#' model for treatment effect-modifier selection.
#' \doi{10.1093/biostatistics/kxaa032}.
#'
#' @seealso \link{fit.subgroup}, \link{score.options}, \link{personalized_methods},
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
#' With \code{augment.func = TRUE} and logistic or Poisson loss we use
#' \link{linear_augmentation}. We set \eqn{g=0} and replace \eqn{y} by
#' \eqn{y-c} in the gradient. We re-estimate the outcome model in each
#' training sample and use the original outcomes in the validation loss.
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

#' Linear augmentation of logistic and Poisson losses
#'
#' @name linear_augmentation
#' @aliases logistic_loss_augmented poisson_loss_augmented
#' method_logistic_augmented method_poisson_augmented
#' @description
#' In \code{\link{fit.subgroup}}, use \code{augment.func = TRUE} with
#' logistic or Poisson loss to estimate a difference in response probabilities
#' or mean counts, respectively. The lasso, angle and XGBoost fits use a
#' common correction to the loss. The additive models use a link offset.
#'
#' @section Outcome regression:
#' The default outcome regression uses \code{\link{create.augmentation.function}}
#' with \code{family = "binomial"} for logistic loss and \code{"poisson"}
#' for Poisson loss. Specify \code{scale = "arm.means"} to supply a separate
#' mean for each treatment. A custom function can return a numeric matrix
#' with one column named for each treatment. Probabilities must be in
#' \eqn{[0,1]} and mean counts must be nonnegative.
#'
#' A common link prediction from a function is used as an offset. To use
#' the treatment-specific predictions from a package helper instead, set
#' \code{correction = "pilot"} or \code{"zero"} in \code{fit.subgroup}.
#' The correction enters only during estimation. For A-learning we also
#' need the assignment probability to predict a treatment effect.
#'
#' @section Two treatments:
#' Write \eqn{u_a} for the estimated mean under treatment \eqn{a},
#' \eqn{p} for the probability of treatment 1 (the second level),
#' \eqn{m_a} for the treatment multiplier and \eqn{h} for the inverse
#' link. With weighting the multipliers are -1 and 1. With A-learning
#' they are \eqn{-p} and \eqn{1-p}. The derivative of the corrected loss
#' with respect to the linear predictor \eqn{v} is \eqn{h(v)-Y+c}.
#' The contribution of the correction to the expected score equation
#' is zero under correct treatment probabilities, even for a restricted
#' class of benefit scores. An offset can change the best approximation
#' within that class.
#'
#' For \code{correction = "pilot"} we first find \eqn{t} satisfying
#' \eqn{h(m_1 t)-h(m_0 t)=u_1-u_0}. The common correction is
#' \eqn{c=u_a-h(m_a t)}. For logistic weighting this simplifies to
#' \eqn{(u_0+u_1-1)/2}. For \code{correction = "zero"} we use the
#' approximation of Chen et al. at zero, \eqn{(1-p)u_1+p u_0-h(0)}.
#' These corrections need not yield the same precision when estimating
#' a treatment effect. The estimated difference in means at a score
#' \eqn{f} is \eqn{h(m_1 f)-h(m_0 f)}.
#'
#' @section Three or more treatments:
#' With weighting we use the constraint that the arm scores sum to zero.
#' The pilot solves \eqn{\sum_a h^{-1}(u_a-c)=0}. For a fitted risk
#' difference of magnitude one the limiting correction is zero. The
#' approximation at zero averages \eqn{u_a-h(0)} with weights proportional
#' to the reciprocal assignment probabilities. This minimizes the trace
#' of the conditional score covariance in simplex coordinates at zero
#' when the means and treatment probabilities are known. It requires
#' the full matrix of treatment probabilities. The pilot under weighting
#' is also available with balancing weights.
#'
#' @section Estimation:
#' The corrected response \eqn{Y-c} can fall outside the support of the
#' original outcome. For a linear benefit score we include a positive
#' ridge penalty on all coefficients, including the treatment main effects,
#' so that the objective has a finite minimizer.
#'
#' With \code{logistic_loss_lasso} and \code{poisson_loss_lasso} the
#' coefficient of half the squared norm in the summed loss is \code{ridge}
#' (default 1). We also penalize the slopes using \code{lambda} times
#' an elastic net penalty on the weighted average loss scale. The mixing
#' parameter \code{alpha} defaults to 1 for the lasso. Set \code{lambda = 0}
#' for the ridge penalty alone. With \code{alpha = 0} and no supplied
#' \code{lambda} we use only \code{ridge}. By default we scale the modified
#' covariates by their weighted standard deviations. Use \code{standardize = FALSE}
#' for the original units. Supply \code{penalty.factor} in design column
#' order for the elastic net penalty. Its factors for treatment main effects
#' are set to zero. For an automatic path we use \code{nlambda = 30} fractions
#' of the largest penalty required to set all penalized slopes to zero,
#' down to \code{lambda.min.ratio = 0.01}.
#'
#' With \code{logistic_loss_angle} and \code{poisson_loss_angle},
#' \code{lambda} controls the ridge penalty on the summed loss. The default
#' grid has \code{nlambda = 12} values equally spaced on the log scale
#' from the sample size to 0.1. The original covariates are unscaled.
#'
#' With \code{logistic_loss_group_angle} and \code{poisson_loss_group_angle},
#' \code{lambda} controls the group penalty and \code{ridge} the additional
#' stabilization penalty. The defaults for the penalty sequence and folds are those for
#' \code{sq_loss_group_angle}. Validation uses the original canonical loss.
#' See \link{method_angle_glm}.
#'
#' For the corrected lasso and ridge fits, supply a single \code{lambda} to omit tuning or a
#' vector to specify the grid. With multiple values we refit the outcome
#' regression in each training split. We use \code{nfolds = 5} by default.
#' Supply \code{foldid} for fixed folds without matched sets. With matched
#' sets the folds keep each set intact. The validation criterion uses
#' the original outcomes and \code{type.measure = "deviance"},
#' \code{"mse"} or \code{"mae"}. The first criterion is the canonical
#' loss up to a constant and scale. The solver uses \code{thresh} and
#' \code{maxit}. See \link{method_xgboost} for the tree fitting options.
#'
#' @section Earlier specifications:
#' Calls using \code{logistic_loss_augmented} or \code{poisson_loss_augmented}
#' retain their original fixed ridge fit. With two treatments the same
#' fit is obtained using the corresponding lasso loss with
#' \code{augment.func = TRUE}, \code{lambda = 0}, \code{standardize = FALSE}
#' and \code{ridge} equal to the previous \code{lambda}. For three or
#' more treatments use \code{logistic_loss_angle} with the original
#' positive \code{lambda}.
#'
#' @references
#' Chen S, Tian L, Cai T and Yu M (2017), Section 2.3 and Web Appendix B,
#' for the two-treatment calculation and approximation at zero.
#' \doi{10.1111/biom.12676}.
#'
#' Qi Z, Liu D, Fu H and Liu Y (2020), for simplex coding.
#' \doi{10.1080/01621459.2018.1529597}.
#'
#' @seealso \link{fit.subgroup}, \link{treatment.effects},
#' \link{method_lasso}, \link{method_angle_glm}, \link{method_xgboost}
#' @examples
#' set.seed(123)
#' x <- matrix(rnorm(450), 150, 3)
#' trt <- rep(1:3, 50)
#' y <- rbinom(150, 1, plogis(x[, 1] + (trt - 2) * x[, 2]))
#' fit <- fit.subgroup(x, y, trt, loss = "logistic_loss_angle",
#'                     augment.func = TRUE, lambda = 1)
#' head(treatment.effects(fit)$delta)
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
#' With \code{score.formula}, the group lasso groups all coefficients of
#' each term, including the basis functions of a spline, across treatments.
#' With a matrix of predictors, use the same \code{group} label for columns
#' to be selected jointly, e.g., indicators for a categorical covariate.
#' Let \eqn{B_j} contain the coefficients for group \eqn{j} across all
#' treatment coordinates. The group elastic net penalty is
#' \deqn{P(B) = \lambda\sum_j f_j\{\alpha s_j\|B_j\|_F+
#' (1-\alpha)\|B_j\|_F^2/2\}.}
#' Here \eqn{f_j} is the corresponding entry of \code{penalty.factor}.
#' By default \eqn{f_j=s_j=1}. With \code{scale.groups = TRUE},
#' \eqn{s_j} is the square root of the number of columns of the term.
#' The factors enter the criterion as supplied. A zero factor leaves
#' the term out of \eqn{P(B)}. With a full loss name, \code{alpha}
#' defaults to 1 (group lasso). The short specification
#' \code{model = "angle", penalty = "group_net"} sets \code{alpha = 0.5}
#' unless another value between zero and one is supplied.
#'
#' With \code{standardize = "group"}, the norm of a group equals the
#' square root of the sum of the sample variances of its contributions
#' in the simplex coordinates. Thus a nonsingular change of basis within a
#' centered group preserves the penalty on its fitted contribution.
#' See Simon and Tibshirani (2012) for group standardization and
#' \code{\link{fit.subgroup}} for the formula specification.
#'
#' @section Tuning:
#' The ridge fit uses \code{\link[glmnet]{cv.glmnet}} without rescaling the
#' modified columns. With group penalties we select among 30 fractions of
#' the smallest penalty excluding all groups with positive factors, down to 0.01,
#' by default.
#' Use \code{nfolds} or \code{foldid} to specify folds.
#' With \code{standardize = TRUE} we standardize covariates within each training fold.
#' An augmentation function used during tuning must accept \code{newx}. A
#' single positive \code{lambda} skips tuning for the group penalties.
#'
#' @references
#' Simon N and Tibshirani R (2012). Standardization and the group lasso
#' penalty. \doi{10.5705/ss.2011.075}.
#'
#' Zou H and Hastie T (2005). Regularization and variable selection via
#' the elastic net. \doi{10.1111/j.1467-9868.2005.00503.x}.
#'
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

#' Angle-based benefit scores for binary and count outcomes
#'
#' @name method_angle_glm
#' @aliases logistic_loss_angle poisson_loss_angle logistic_loss_group_angle poisson_loss_group_angle
#' @description
#' For three or more treatments use \code{logistic_loss_angle} or
#' \code{logistic_loss_group_angle} for a binary outcome and
#' \code{poisson_loss_angle} or \code{poisson_loss_group_angle} for a count.
#' We use the scalar linear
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
#' @section Ridge penalty:
#' With \code{logistic_loss_angle} and \code{poisson_loss_angle} the ridge
#' penalty applies to the treatment by covariate interactions. With
#' \code{augment.func = TRUE} we use \link{linear_augmentation}, set
#' \eqn{g=0} and extend the penalty to the treatment main effects.
#'
#' @section Group penalties:
#' With \code{logistic_loss_group_angle} and \code{poisson_loss_group_angle}
#' let \eqn{B} contain all coefficients and \eqn{B_j} the rows corresponding
#' to term \eqn{j}. We add the following penalty to the weighted mean loss,
#' where \eqn{W} is the sum of the observation weights.
#' \deqn{P(B) + \frac{\rho}{2W}\|B\|_F^2.}
#' The group lasso or group elastic net penalty \eqn{P(B)} is defined in
#' \link{method_angle_scalar}. It selects entire covariates, splines or
#' interactions jointly across treatment contrasts. The second term
#' applies to all groups, including those with zero penalty factors,
#' and to the treatment main effects. It ensures a finite solution even
#' when an adjusted response lies outside the support of the outcome.
#' The argument
#' \code{ridge} specifies \eqn{\rho} (default 1).
#'
#' The arguments \code{score.formula}, \code{group}, \code{standardize}
#' and the penalty sequence have the same interpretation as for
#' \code{\link{sq_loss_group_angle}}. Cross-validation minimizes the
#' weighted mean logistic or Poisson loss evaluated at the original outcomes.
#' With a common offset, the fitted offset enters the validation predictor.
#' With a linear correction, the correction enters only the training loss.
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
#' Yuan M and Lin Y (2006), for the group lasso penalty.
#' \doi{10.1111/j.1467-9868.2005.00532.x}.
#'
#' Meier L, van de Geer S and Buhlmann P (2008). The group lasso for
#' logistic regression. \doi{10.1111/j.1467-9868.2007.00627.x}.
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
