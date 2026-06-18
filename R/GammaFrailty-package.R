#' @title GammaFrailty: Gamma Frailty Regression Models with Multiple Baseline Distributions
#'
#' @description
#' The \pkg{GammaFrailty} package implements univariate gamma frailty regression
#' models for survival data.  Six baseline distributions are supported:
#'
#' \describe{
#'   \item{\strong{Arvind}}{One-parameter distribution (Pandey et al., 2024).}
#'   \item{\strong{Lindley}}{One-parameter mixture distribution (Lindley, 1958).}
#'   \item{\strong{Linear Failure Rate (LFR)}}{Two-parameter distribution
#'     (Bain, 1974).}
#'   \item{\strong{Power Xgamma (PXG)}}{Two-parameter distribution
#'     (Tyagi et al., 2022).}
#'   \item{\strong{Modified Topp-Leone (MTL)}}{One-parameter distribution
#'     (Singh et al., 2025).}
#'   \item{\strong{Power Failure Rate (PFR)}}{Two-parameter distribution
#'     (Mugdadi, 2005).}
#' }
#'
#' @section Censoring types:
#' The package handles
#' \itemize{
#'   \item Uncensored (complete) data (\code{status = 1})
#'   \item Right censoring (\code{status = 0})
#'   \item Left censoring (\code{status = 2})
#'   \item Interval censoring (\code{status = 3}, requires \code{time2})
#'   \item Progressive Type-I censoring (time-terminated)
#'   \item Progressive Type-II censoring (failure-terminated)
#' }
#'
#' @section Main functions:
#' \describe{
#'   \item{\code{\link{gamma_frailty}}}{Formula interface (like \code{lm}).}
#'   \item{\code{\link{fit_gamma_frailty}}}{Low-level MLE fitting.}
#'   \item{\code{\link{r_gamma_frailty}}}{Random data generation.}
#'   \item{\code{\link{predict_frailty}}}{Survival / hazard / median / risk
#'     predictions.}
#'   \item{\code{\link{residuals_frailty}}}{Cox-Snell, martingale, deviance,
#'     raw, standardized, studentized residuals.}
#'   \item{\code{\link{influence_frailty}}}{Leverage, Cook's D, DFFITS,
#'     DFBETAS.}
#'   \item{\code{\link{compare_models}}}{AIC / BIC / WAIC model comparison
#'     table.}
#'   \item{\code{\link{simulation_study}}}{Full Monte Carlo simulation study.}
#'   \item{\code{\link{plot_all}}}{Eight-panel diagnostic plot suite.}
#' }
#'
#' @section Individual baseline RNGs:
#' \code{\link{r_arvind}}, \code{\link{r_lindley}}, \code{\link{r_lfr}},
#' \code{\link{r_pxg}}, \code{\link{r_mtl}}, \code{\link{r_pfr}}.
#'
#' @references
#' 1. Lindley, D. V. (1958). Fiducial distributions and Bayes' theorem. Journal of the Royal Statistical Society. Series B (Methodological), 102-107.
#'
#' 2. Mugdadi, A. R. (2005). The least squares type estimation of the parameters in the power hazard function. Applied mathematics and computation, 169(2), 737-748.
#'
#' 3. Bain, L. J. (1974). Analysis for the linear failure-rate life-testing distribution. Technometrics, 16(4), 551-559.
#'
#' 4. Singh, B., Tyagi, S., Singh, R. P., & Tyagi, A. (2025). Modified Topp-Leone distribution: properties, classical and Bayesian estimation with application to COVID-19 and reliability data. Thailand Statistician, 23(1), 72-96.
#'
#' 5. Pandey, A., Singh, R. P., Tyagi, S., & Tyagi, A. (2024). Modelling climate, COVID-19, and reliability data: A new continuous lifetime model under different methods of estimation. Stat. Appl., 22(2).
#'
#' 6. Tyagi, S., Kumar, S., Pandey, A., Saha, M., & Bagariya, H. Power xgamma distribution: Properties and its applications to cancer data. Int J Stat Reliab Eng. 2022; 9(1): 51-60.
#'
#' @author
#' Shikhar Tyagi \email{shikhar1093tyagi@@gmail.com}
#'
#' Department of Mathematics and Statistics,
#' The University of the West Indies, St. Augustine, Trinidad and Tobago.
#'
#' @importFrom stats AIC coef confint logLik nobs vcov quantile setNames
#' @importFrom survival Surv
#' @importFrom utils head
#' @importFrom tools file_ext
#' @keywords internal
"_PACKAGE"
