#' Estimation of benefit scores and evaluation of treatment rules
#'
#' @description
#' In a randomized trial or an observational study we can estimate which
#' treatment is preferable for patients with a given set of baseline
#' covariates. Patients with the same recommended treatment form a subgroup.
#' We can compare mean outcomes between treatments within each subgroup or
#' estimate the mean outcome under the rule in a specified population.
#'
#' @section Estimation and prediction:
#' \code{\link{score.options}} lists the losses, models and penalties
#' available for the number of treatments and method of adjustment.
#' See \link{personalized_methods} for the interpretation of each score.
#' \code{\link{fit.subgroup}} estimates the scores. For a fitted model
#' \code{fit} and a matrix of covariates \code{newx},
#' \describe{
#'   \item{\code{predict(fit, newx)}}{Estimated benefit scores.}
#'   \item{\code{treatment.effects(fit, newx = newx)}}{Treatment contrasts
#'   on the outcome scale when available. With squared error loss and two
#'   treatments the mean difference is twice the score under weighting and
#'   equals the score under A-learning.}
#'   \item{\code{predict(fit, newx, type = "trt.group")}}{Recommended
#'   treatments using the cutoff estimated or specified at fitting.}
#' }
#'
#' @section Treatment assignment and augmentation:
#' Use \code{\link{create.propensity.function}} for known assignment
#' probabilities or propensity score estimation. Alternatively,
#' \code{\link{create.balancing.function}} estimates weights to balance
#' covariate distributions. See \code{\link{covariate.balance}} and
#' \code{\link{plotBalance}} for assessment of balance and weight dispersion.
#' \code{\link{create.augmentation.function}} specifies the outcome
#' regression for augmentation. See \code{\link{fit.nuisance}} for
#' cross-fitted predictions and prediction for new patients.
#'
#' @section Subgroup effects and the value of a rule:
#' \code{\link{subgroup.effects}} compares the recommended treatment with
#' the alternatives within each subgroup. \code{\link{subgroup.compare}}
#' estimates differences across subgroups for a common treatment contrast.
#' For a fixed rule, \code{\link{policy.value}} estimates the mean outcome
#' under the rule or a difference in means between two rules.
#' \code{\link{policy.compare}} compares several rules with a common
#' reference. For independent evaluation, the observations used to select
#' and fit the rule are excluded from the evaluation sample.
#' For internal validation see \code{\link{crossfit.subgroup}} and
#' \code{\link{validate.subgroup}}.
#'
#' @section Vignettes:
#' \describe{
#'   \item{Estimation and evaluation in a randomized trial}{
#'     \code{vignette("usage_of_the_personalized_package", package = "personalized")}}
#'   \item{Estimands, loss functions and penalties}{
#'     \code{vignette("methods", package = "personalized")}}
#'   \item{Propensity scores, offsets and linear corrections}{
#'     \code{vignette("efficiency_augmentation_personalized", package = "personalized")}}
#'   \item{Target populations, balance constraints and diagnostics}{
#'     \code{vignette("balancing_weights", package = "personalized")}}
#'   \item{Angle-based scores, group penalties and additive models}{
#'     \code{vignette("multicategory_treatments_with_personalized", package = "personalized")}}
#'   \item{Boosted trees for continuous, binary and count outcomes}{
#'     \code{vignette("fitting_itrs_with_xgboost", package = "personalized")}}
#'   \item{Subgroup effects, rule values, confidence intervals and validation}{
#'     \code{vignette("treatment_rule_evaluation", package = "personalized")}}
#' }
#' @references
#' Chen S, Tian L, Cai T and Yu M (2017). A general statistical framework
#' for subgroup identification and comparative treatment scoring.
#' Biometrics, 73, 1199-1209. \doi{10.1111/biom.12676}.
#'
#' Huling JD and Yu M (2021). Subgroup identification using the
#' personalized package. Journal of Statistical Software, 98(5), 1-60.
#' \doi{10.18637/jss.v098.i05}.
#' @seealso \code{\link{predict.subgroup_fitted}}, \code{\link{treatment.effects}},
#' \code{\link{summarize.subgroups}}, \code{\link{plotCompare}}
"_PACKAGE"
